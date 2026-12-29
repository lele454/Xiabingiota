#!/usr/bin/env python3
"""Function of Xiabingiota (CAIWAD01) genome by genome, against the sister phylum.

1. Annotates every protein of the 11 CAIWAD01 genomes and of the UBA4055
   genomes against the whole prokaryotic KOfam set.
2. Works out which KEGG modules are complete in each genome.
3. Separates the phylum's core (10 or 11 of the 11 genomes), what varies within
   it, and what sets it apart from the sister.
4. Lists degradation enzymes carrying an export signal, and multi-haem
   proteins.

Needs the network once, for the KEGG module definitions.

Inputs
  09_phylogeny/taxa.tsv, 03_proteins/*.faa, the KOfam profiles

Outputs
  15_functional_profile/modules.tsv, ko_presence.tsv,
  annotation_CAIWAD01.tsv, exported_degradation.tsv,
  multiheme_CAIWAD01.tsv, SUMMARY.txt

Usage
  python3 scripts/annotate_phylum.py --data-dir DIR

This is the slowest step in the pipeline. It caches each batch of 200 profiles,
so it is safe to interrupt and restart: it resumes where it stopped.
"""
import argparse
import csv
import glob
import hashlib
import json
import os
import re
import signal
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_DIR = str(_DATA) if _DATA else ""
PHYLUM, SISTER = "CAIWAD01", "UBA4055"
KEGG = "https://rest.kegg.jp"
THRESHOLD = 0.7          # fraction of the KOfam threshold accepted (a distant lineage)
NUCLEO, RARO = 10, 1  # core: 10 or more of the 11; absent: 1 or fewer
DEGRADATION = re.compile(
    r"peptidase|protease|proteinase|subtilisin|cellulase|glucanase|xylan|"
    r"amylase|chitin|mannan|pectin|pectate|galactosidase|glucosidase|"
    r"xylosidase|mannosidase|fucosidase|hexosaminidase|sialidase|sulfatase|"
    r"lipase|esterase|nuclease|alginate|agarase|carrageen|laminarin|lysozyme|"
    r"glycoside hydrolase|polysaccharide", re.I)
EXCLUDE = re.compile(r"signal peptidase|leader peptidase|chaperone|ribonuclease|"
                  r"penicillin|carboxypeptidase \(|regulat|anti-sigma|sortase|"
                  r"cell (wall|division)|murein|lipoprotein signal", re.I)


def find_exe(names, teste, pattern=""):
    folders = [d for d in os.environ.get("PATH", "").split(os.pathsep) if d]
    for r in ("~/micromamba", "~/miniconda3", "~/anaconda3", "~/miniforge3",
              "~/mambaforge", "~/.local/share/mamba"):
        r = os.path.expanduser(r)
        folders += sorted(glob.glob(f"{r}/envs/*/bin")) + [f"{r}/bin"]
    for n in names:
        for d in dict.fromkeys(folders):
            c = os.path.join(d, n)
            if not (os.path.isfile(c) and os.access(c, os.X_OK)):
                continue
            try:
                p = subprocess.run([c, teste], stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True, timeout=60)
            except (OSError, subprocess.TimeoutExpired):
                continue
            if p.returncode == 0 and re.search(pattern, p.stdout):
                return c
    return None


def find_kofam(dado):
    for c in [dado, "~/db/kofam", "~/db/kofamscan", "~/kofam",
              "~/databases/kofam"]:
        for d in ([os.path.expanduser(c), os.path.join(os.path.expanduser(c),
                                                       "db")] if c else []):
            if os.path.isdir(d + "/profiles") and os.path.exists(d + "/ko_list"):
                return d
    sys.exit("ERROR: KOfam not found. give it with --kofam DIR")


def read_seqs(path):
    """sequencias, in file order"""
    L = []
    with open(path) as f:
        for l in f:
            if l[0] == ">":
                L.append([])
            elif L:
                L[-1].append(l.strip())
    return ["".join(v).replace("*", "").upper() for v in L]


def signal_peptide_hint(s):
    """A simple signal-peptide hint: charge and a hydrophobic stretch up front."""
    m = re.search(r"[AVLIFMWGCST]{10,}", s[:45])
    return bool(m and re.search(r"[KR]", s[:m.start() + 3])
                and sum(c in "AVLIFMW" for c in m.group()) >= 6)


def annotate(seqs, lim, kofam, hs, folder, tmp, cpus):
    """Every hit above threshold: {protein: [(ratio, ko)]}. Each finished batch
    of 200 profiles is cached."""
    hal = os.path.join(kofam, "profiles", "prokaryote.hal")
    if os.path.exists(hal):
        with open(hal) as f:
            ks = [l.strip()[:-4] for l in f if l.strip().endswith(".hmm")]
    else:
        ks = [os.path.basename(c)[:-4] for c in
              sorted(glob.glob(glob.escape(kofam) + "/profiles/K*.hmm"))]
    ks = [k for k in ks if k in lim
          and os.path.exists(f"{kofam}/profiles/{k}.hmm")]
    faa = os.path.join(tmp, "all.faa")
    with open(faa, "w") as f:
        f.writelines(f">{n}\n{s}\n" for n, s in seqs.items() if s)
    stamp = hashlib.md5(json.dumps([ks, sorted(seqs.items())]).encode()).hexdigest()
    batches = os.path.join(folder, "kofam_batches")
    os.makedirs(batches, exist_ok=True)
    mc = os.path.join(batches, "input.md5")
    if not os.path.exists(mc) or open(mc).read() != stamp:
        for c in glob.glob(glob.escape(batches) + "/*.json"):
            os.remove(c)
        with open(mc, "w") as f:
            f.write(stamp)
    t0, done = time.time(), [0]

    def batch(x):
        i, L = x
        c = os.path.join(batches, f"{i:04d}.json")
        if os.path.exists(c):
            with open(c) as f:
                return len(L), json.load(f)
        tb = os.path.join(tmp, f"{i}.tbl")
        p = subprocess.Popen([hs, "--cpu", "1", "-E", "1e-5", "--tblout", tb,
                              "-o", os.devnull, "-", faa],
                             stdin=subprocess.PIPE, stderr=subprocess.PIPE)
        try:
            for k in L:
                with open(f"{kofam}/profiles/{k}.hmm", "rb") as f:
                    p.stdin.write(f.read())
            p.stdin.close()
        except BrokenPipeError:
            pass
        err = p.stderr.read()
        if p.wait():
            raise RuntimeError(f"hmmsearch: {err.decode()[-300:]}")
        out = []
        with open(tb) as f:
            for l in f:
                if l[0] != "#":
                    v = l.split()
                    b = float(v[8] if lim[v[2]][1] == "domain" else v[5])
                    z = b / lim[v[2]][0]
                    if z >= THRESHOLD:
                        out.append([v[0], round(z, 3), v[2]])
        os.remove(tb)
        with open(c + ".tmp", "w") as f:
            json.dump(out, f)
        os.replace(c + ".tmp", c)
        return len(L), out
    T = list(enumerate(ks[i:i + 200] for i in range(0, len(ks), 200)))
    H = defaultdict(list)
    ex = ThreadPoolExecutor(cpus)
    try:
        for n, out in ex.map(batch, T):
            done[0] += n
            for p, z, k in out:
                H[p].append((z, k))
            print(f"\r  {done[0]}/{len(ks)} profiles, "
                  f"{(time.time() - t0) / 60:.0f} min", end="", flush=True)
    except RuntimeError as x:
        sys.exit(f"\nERRO: {x}")
    finally:
        ex.shutdown(wait=False, cancel_futures=True)
    print()
    return {p: sorted(v, reverse=True) for p, v in H.items()}


def fetch(url, ate=None):
    """The text of a KEGG page; with `stop_at`, reading stops at that line."""
    err = None
    for i in range(5):
        try:
            q = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            L = []
            with urllib.request.urlopen(q, timeout=60) as o:
                for l in o:
                    L.append(l.decode("utf-8", "replace").rstrip("\n"))
                    if ate and L[-1].startswith(ate):
                        break
            return L
        except (urllib.error.URLError, OSError) as x:
            err = x
            time.sleep(5 * (i + 1))
    sys.exit(f"\nERROR: KEGG did not answer ({err}). Run it again later.")


def kegg_modules(path):
    """{module: [name, class, definition]}, cached on disk."""
    M = {}
    if os.path.exists(path):
        with open(path) as f:
            M = json.load(f)
        if M.get("completo"):
            return M["modules"]
        M = M["modules"]
    ids = [re.search(r"M\d{5}", l).group() for l in fetch(KEGG + "/list/module")
           if re.search(r"M\d{5}", l)]
    if len(ids) < 100:
        sys.exit("ERROR: the KEGG module list came back incomplete.")

    def write_tsv(end):
        with open(path + ".tmp", "w") as f:
            json.dump({"completo": end, "modules": M}, f)
        os.replace(path + ".tmp", path)
    for i, m in enumerate(ids, 1):
        if m in M:
            continue
        c, campo = defaultdict(list), ""
        for l in fetch(f"{KEGG}/get/{m}", "CLASS"):
            campo = l[:12].strip() or campo
            c[campo].append(l[12:].strip())
        M[m] = [" ".join(c["NAME"]), " ".join(c["CLASS"]),
                " ".join(c["DEFINITION"])]
        print(f"\r  {i}/{len(ids)} KEGG modules", end="", flush=True)
        if i % 20 == 0:
            write_tsv(False)
        time.sleep(0.4)
    print()
    write_tsv(True)
    return M


def split_outside_parens(s, seps):
    """Split on separators outside parentheses: [(separator before, piece)]."""
    out, n, prev, buf = [], 0, "", ""
    for ch in s:
        n += (ch == "(") - (ch == ")")
        if n == 0 and ch in seps:
            out.append((prev, buf))
            prev, buf = ch, ""
        else:
            buf += ch
    return out + [(prev, buf)]


def satisfied(s, K):
    """a expressao do KEGG e satisfeita pelos KOs em K?"""
    s = s.strip()
    p = split_outside_parens(s, ",")
    if len(p) > 1:
        return any(satisfied(x, K) for _, x in p)
    p = [x for _, x in split_outside_parens(s, " ") if x and x != "--"]
    if len(p) > 1:
        return all(satisfied(x, K) for x in p)
    # "+" is part of the complex; "-" is a dispensable part
    p = [(a, x) for a, x in split_outside_parens(s, "+-") if x]
    if len(p) > 1 or (p and p[0][0] == "-"):
        o = [satisfied(x, K) for a, x in p if a != "-"]
        return all(o) if o else True
    if s.startswith("(") and s.endswith(")"):
        return satisfied(s[1:-1], K)
    return s in K


def steps(d):
    return [x for _, x in split_outside_parens(d.strip(), " ")
            if x and x != "--" and not x.startswith("-")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=DATA_DIR)
    ap.add_argument("--kofam")
    ap.add_argument("--cpus", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    a = ap.parse_args()

    def stop(*_):
        # encerra tambem os hmmsearch em andamento
        signal.signal(signal.SIGTERM, signal.SIG_IGN)
        print("\nInterrompido. run it again to carry on.", flush=True)
        subprocess.run(["pkill", "-P", str(os.getpid())])
        tmpdir.cleanup()
        os._exit(1)
    tax = os.path.join(a.base, "09_phylogeny", "taxa.tsv")
    if not os.path.exists(tax):
        sys.exit(f"ERROR: could not find {tax} (is the data directory set?)")
    hs = find_exe(["hmmsearch"], "-h")
    if not hs:
        sys.exit("ERROR: could not find o hmmsearch (pacote hmmer).")
    kofam = find_kofam(a.kofam)
    out_dir = os.path.join(a.base, "15_functional_profile")
    os.makedirs(out_dir, exist_ok=True)

    esp, phylum = {}, {}
    for c, col in ((tax, "tip"), (os.path.join(
            a.base, "05_sister_comparison", "sister_traits.tsv"), "accession")):
        if os.path.exists(c):
            with open(c, encoding="utf-8") as f:
                for l in csv.DictReader(f, delimiter="\t"):
                    if l["phylum"] in (PHYLUM, SISTER) and l[col] not in phylum:
                        phylum[l[col]] = l["phylum"]
                        esp[l[col]] = l["species"]
    # the same species can come from both tables, with different genomes
    vista = set()
    for g in list(phylum):
        if (phylum[g], esp[g]) in vista:
            del phylum[g]
        else:
            vista.add((phylum[g], esp[g]))
    seq = {}
    for g in list(phylum):
        c = next((x for x in (os.path.join(a.base, "03_proteins", g + ".faa"),
                              os.path.join(a.base, "09_phylogeny", "proteins",
                                           g + ".faa")) if os.path.exists(x)), None)
        if not c:
            print(f"  WARNING: no proteins for {g} ({esp[g]})")
            del phylum[g]
            continue
        for i, s in enumerate(read_seqs(c)):
            seq[f"{g}__{i}"] = s
    A = sorted((g for g in phylum if phylum[g] == PHYLUM), key=lambda g: esp[g])
    B = sorted((g for g in phylum if phylum[g] == SISTER), key=lambda g: esp[g])
    print(f"{PHYLUM}: {len(A)} genomes | {SISTER}: {len(B)} | {len(seq)} proteins",
          flush=True)
    if len(A) != 11 or len(B) < 3:
        sys.exit("ERROR: expected 11 genomes in the phylum and at least 3 in the sister.")
    lim, definitions = {}, {}
    with open(os.path.join(kofam, "ko_list"), encoding="utf-8") as f:
        for l in csv.DictReader(f, delimiter="\t"):
            definitions[l["knum"]] = l["definition"]
            try:
                if float(l["threshold"]) > 0:
                    lim[l["knum"]] = (float(l["threshold"]), l["score_type"])
            except ValueError:
                pass

    tmpdir = tempfile.TemporaryDirectory(prefix="funcao_",
                                         dir=os.path.expanduser("~"))
    for s in (signal.SIGTERM, signal.SIGHUP, signal.SIGINT):
        signal.signal(s, stop)
    print("[1/4] Pathway definitions", flush=True)
    M = kegg_modules(os.path.join(out_dir, "kegg_modules.json"))
    print(f"[2/4] KOfam inteiro, {a.cpus} threads (from half an hour to several hours)",
          flush=True)
    H = annotate(seq, lim, kofam, hs, out_dir, tmpdir.name, a.cpus)

    print("[3/4] Pathways and core", flush=True)
    # each protein counts for its best KO and for every KO past the full threshold
    K = {g: set() for g in phylum}
    for p, v in H.items():
        K[p.split("__")[0]] |= {k for z, k in v if z >= 1} | {v[0][1]}
    conta = lambda G, k: sum(k in K[g] for g in G)
    all_items = set().union(*K.values())

    def table(name, header, L):
        with open(os.path.join(out_dir, name), "w", newline="",
                  encoding="utf-8") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(header)
            w.writerows(L)
    mods = {}
    for m, (name, klass, d) in M.items():
        p = steps(d)
        if not p or re.search(r"M\d{5}", d) or not klass.startswith("Pathway"):
            continue
        mods[m] = (name, klass.split("; ")[-1], len(p),
                   {g: sum(satisfied(x, K[g]) for x in p) for g in phylum})
    complete = lambda m, G: sum(mods[m][3][g] == mods[m][2] for g in G)
    # near-complete: one step short, out of four or more
    near_complete = lambda m, G: sum(mods[m][3][g] >= mods[m][2] - (mods[m][2] >= 4)
                             for g in G)
    table("modules.tsv", ["module", "name", "class", "steps",
                           f"complete_{PHYLUM}", f"complete_or_1_missing_{PHYLUM}",
                           f"complete_{SISTER}", f"complete_or_1_missing_{SISTER}"]
           + [esp[g] for g in A + B],
           [[m, n, c, t, complete(m, A), near_complete(m, A), complete(m, B), near_complete(m, B)]
            + [v[g] for g in A + B] for m, (n, c, t, v) in
            sorted(mods.items(), key=lambda z: (z[1][1], z[0]))
            if any(v.values())])
    fr = lambda k, G: conta(G, k) / len(G)
    L = sorted(all_items, key=lambda k: (fr(k, B) - fr(k, A), k))
    table("ko_presence.tsv", ["KO", "definition", PHYLUM, SISTER]
           + [esp[g] for g in A + B],
           [[k, definitions.get(k, ""), conta(A, k), conta(B, k)]
            + [int(k in K[g]) for g in A + B] for k in L])
    stamp = [k for k in L if conta(A, k) >= NUCLEO and fr(k, B) <= 0.1]
    perde = [k for k in reversed(L) if conta(A, k) <= RARO and fr(k, B) >= 0.9]

    print("[4/4] Exported enzymes and multi-haem proteins", flush=True)
    deg, heme = [], []
    rows, porg = [], defaultdict(Counter)
    for p, s in seq.items():
        g = p.split("__")[0]
        v = H.get(p)
        z, k = v[0] if v else ("", "")
        d = definitions.get(k, "")
        h, ex = len(re.findall(r"C..CH", s)), signal_peptide_hint(s)
        porg[g]["prot"] += 1
        porg[g]["ko"] += bool(v)
        porg[g]["exp"] += ex
        if phylum[g] == PHYLUM:
            rows.append([p, esp[g], len(s), k, z, d, h, "yes" if ex else "no"])
        if ex and DEGRADATION.search(d) and not EXCLUDE.search(d):
            porg[g]["deg"] += 1
            deg.append([g, phylum[g], esp[g], p, len(s), k, d])
        if h >= 4:
            porg[g]["mh"] += 1
            if phylum[g] == PHYLUM:
                heme.append([p, esp[g], len(s), h, "yes" if ex else "no", k, d])
        porg[g]["hmax"] = max(porg[g]["hmax"], h)
    table("annotation_CAIWAD01.tsv", ["protein", "species", "length", "KO",
                                       "score_ratio", "definition", "CXXCH",
                                       "export_signal"], rows)
    table("exported_degradation.tsv", ["genome", "phylum", "species", "protein",
                                        "length", "KO", "definition"], deg)
    table("multiheme_CAIWAD01.tsv", ["protein", "species", "length", "CXXCH",
                                      "export_signal", "KO", "definition"],
           sorted(heme, key=lambda x: -x[3]))

    med = lambda G, c: sorted(porg[g][c] for g in G)[len(G) // 2]
    T = ["=== SUMMARY ===", f"{PHYLUM} {len(A)} genomes | {SISTER} {len(B)}",
         f"Mediana per genome ({PHYLUM} / {SISTER}):"]
    for c, n in (("prot", "proteins"), ("ko", "with a function (KO)"),
                 ("exp", "with an export signal"),
                 ("deg", "exported degradation enzymes"),
                 ("mh", "proteins with 4+ haems"), ("hmax", "largest haem count")):
        T.append(f"  {n}: {med(A, c)} / {med(B, c)}")
    fam = Counter(k for g, f, *_, k, d in deg if f == PHYLUM)
    T.append("  most common exported: " + "; ".join(
        f"{definitions[k][:45]} ({n})" for k, n in fam.most_common(6)))

    short = lambda s: re.sub(r" *[,=] .*=>.*", "", s)[:58]
    # only pathways of two or more steps enter the summary
    vis = [m for m in mods if mods[m][2] >= 2]
    T.append(f"\nCore pathways (complete, or one step short, in {NUCLEO}+ "
             f"of the 11) | complete | {SISTER}")
    cl = defaultdict(list)
    for m in vis:
        if near_complete(m, A) >= NUCLEO:
            cl[mods[m][1]].append(m)
    for c in sorted(cl):
        T.append(f"  [{c}]")
        for m in cl[c]:
            T.append(f"    {m} {short(mods[m][0])} | {complete(m, A)}/11 | "
                     f"{near_complete(m, B)}/{len(B)}")
    T.append("\nPathways that vary within the phylum (2 to 9 of the 11):")
    for m in vis:
        if RARO < near_complete(m, A) < NUCLEO:
            T.append(f"    {m} {short(mods[m][0])} | {near_complete(m, A)}/11 | "
                     f"{near_complete(m, B)}/{len(B)}")
    T.append("\nAmino acids and vitamins with no pathway (0 or 1 of the 11, and fewer than half "
             "the steps):")
    for m in vis:
        n, c, t, v = mods[m]
        if (re.search(r"amino acid|Lysine|Arginine|Serine|Cysteine|Histidine|"
                      r"Polyamine|vitamin", c, re.I) and "iosynthesis" in n
                and near_complete(m, A) <= RARO
                and 0 < sorted(v[g] for g in A)[5] / t < 0.5):
            T.append(f"    {m} {short(n)} | mediana "
                     f"{sorted(v[g] for g in A)[5]} de {t} steps")
    T.append(f"\nCore genes rare in the sister: {len(stamp)}. Rare in the phylum and "
             f"common in the sister: {len(perde)}")
    for t, X in ((f"Proprios de {PHYLUM}", stamp), (f"Proprios de {SISTER}", perde)):
        T.append(f"  {t}, os 25 primeiros:")
        for k in X[:25]:
            T.append(f"    {k} {conta(A, k)}/11 {conta(B, k)}/{len(B)} "
                     f"{definitions.get(k, '')[:62]}")
    T = "\n".join(T)
    with open(os.path.join(out_dir, "SUMMARY.txt"), "w", encoding="utf-8") as f:
        f.write(T + "\n")
    print("\n" + T + f"\n\nSaida: {out_dir}\n"
          "=== TERMINADO: funcao_filo.py ===", flush=True)
    tmpdir.cleanup()


if __name__ == "__main__":
    main()
