#!/usr/bin/env python3
"""Does the phylum make its own haem, or take up haem ready made?

Every Xiabingiota (CAIWAD01) genome carries about 18 proteins with 4 or more
c-type haems, yet KEGG's classical haem synthesis routes come out nearly empty.
This script separates three explanations:

  1. it uses another synthesis route (coproporphyrin, or the siroheme-dependent
     alternative AhbABCD, common in anaerobes);
  2. it takes haem up from the environment (haem receptors and transporters);
  3. none of that shows up, and the gap is one of annotation.

It searches every gene of KEGG's porphyrin metabolism (map00860), plus haem
transport, haem oxygenase and cytochrome c maturation, at a lowered threshold
so that divergent genes are not missed.

Cutoffs, fixed before the run (11 genomes in the phylum):
  present: KOfam bitscore ratio at or above 1.0; weak: at or above 0.5
  a group counts as present in the phylum when at least one of its genes is
  present in 9 or more of the 11
  VERDICT
    any synthesis route complete                        -> MAKES ITS OWN HAEM
    no synthesis, with cytochrome c maturation and uptake -> TAKES UP HAEM
    maturation yes, uptake no                           -> UNDECIDED
    neither                                             -> ANNOTATION LIMIT

Needs the network once, for the KEGG gene list.

Output
  16_heme/heme_genes.tsv, read by figure_tetrapyrrole.py and figure_metabolism.py

Usage
  python3 scripts/heme_pathways.py --data-dir DIR

Safe to interrupt and restart: it resumes where it stopped.
"""
import argparse
import csv
import glob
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
from collections import defaultdict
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
KEGG_MAP = "map00860"          # metabolismo de porfirinas
STRONG, WEAK, MIN_GEN = 1.0, 0.5, 9
# groups by KO definition, in the order they are tested
GROUPS = [
 ("ALA synthesis",
  r"glutamyl-tRNA reductase|glutamate-1-semialdehyde|5-aminolevulinate synthase"),
 ("Porphobilinogen to uroporphyrinogen III",
  r"porphobilinogen synthase|hydroxymethylbilane synthase|"
  r"uroporphyrinogen-III synthase"),
 ("Siroheme branch",
  r"uroporphyrinogen-III C-methyltransferase|precorrin-2 dehydrogenase|"
  r"sirohydrochlorin ferrochelatase|siroheme synthase"),
 ("Alternative heme route (AhbABCD)",
  r"siroheme decarboxylase|didecarboxysiroheme|Fe-coproporphyrin"),
 ("Coproporphyrin route",
  r"coproporphyrin ferrochelatase|coproheme decarboxylase|"
  r"coproporphyrinogen III oxidase, oxygen-independent|"
  r"oxygen-dependent coproporphyrinogen"),
 ("Classical heme route",
  r"uroporphyrinogen decarboxylase|coproporphyrinogen|protoporphyrinogen oxidase|"
  r"ferrochelatase \[EC:4\.99\.1\.1\]|protoheme ferro-lyase"),
 ("Heme uptake and transport",
  r"heme transport|hemin|heme ABC transporter|heme receptor|heme-binding protein|"
  r"heme uptake|TonB-dependent heme|heme exporter|hemophore|heme/hemopexin"),
 ("Heme degradation", r"heme oxygenase|heme-degrading|heme-dependent"),
 ("Cytochrome c maturation",
  r"cytochrome c-type biogenesis|cytochrome c biogenesis|heme lyase|"
  r"cytochrome c assembly|holocytochrome|thiol:disulfide interchange protein DsbD")]
# synthesis routes that count towards the verdict, and the groups each one requires
ROUTES = {
 "Classical heme route": ["ALA synthesis",
                          "Porphobilinogen to uroporphyrinogen III",
                          "Classical heme route"],
 "Coproporphyrin route": ["ALA synthesis",
                          "Porphobilinogen to uroporphyrinogen III",
                          "Coproporphyrin route"],
 "Alternative heme route (AhbABCD)":
     ["ALA synthesis", "Porphobilinogen to uroporphyrinogen III",
      "Siroheme branch", "Alternative heme route (AhbABCD)"]}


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


def kos_in_map(path):
    """KOs do mapa de porfirinas do KEGG, guardados em disco"""
    if os.path.exists(path):
        with open(path) as f:
            d = json.load(f)
        if d.get("completo"):
            return set(d["kos"])
    L = fetch(f"{KEGG}/link/ko/{KEGG_MAP}")
    ks = sorted({m.group() for l in L for m in [re.search(r"K\d{5}", l)] if m})
    if len(ks) < 20:
        sys.exit(f"ERROR: o KEGG devolveu so {len(ks)} genes for {KEGG_MAP}.")
    with open(path + ".tmp", "w") as f:
        json.dump({"completo": True, "kos": ks}, f)
    os.replace(path + ".tmp", path)
    return set(ks)


def search_profiles(kos, lim, kofam, hs, faa, folder, tmp, cpus):
    """Best ratio of each protein in each KO: {(genome, ko): ratio}."""
    cache = os.path.join(folder, "hits_heme.json")
    key = sorted(kos)
    if os.path.exists(cache):
        with open(cache) as f:
            d = json.load(f)
        if d.get("kos") == key:
            print("  already done")
            return {tuple(k.split("|")): v for k, v in d["hits"].items()}
    M, done = defaultdict(float), [0]

    def one_profile(k):
        tb = os.path.join(tmp, k + ".tbl")
        p = subprocess.run([hs, "--cpu", "1", "-E", "1e-4", "--tblout", tb,
                            "-o", os.devnull, f"{kofam}/profiles/{k}.hmm", faa],
                           stderr=subprocess.PIPE, text=True)
        if p.returncode:
            raise RuntimeError(f"hmmsearch: {p.stderr[-300:]}")
        out = []
        with open(tb) as f:
            for l in f:
                if l[0] != "#":
                    v = l.split()
                    b = float(v[8] if lim[k][1] == "domain" else v[5])
                    out.append((v[0].split("__")[0], b / lim[k][0]))
        os.remove(tb)
        return k, out
    ex = ThreadPoolExecutor(cpus)
    try:
        for k, out in ex.map(one_profile, key):
            done[0] += 1
            for g, z in out:
                if z > M[g, k]:
                    M[g, k] = z
            print(f"\r  {done[0]}/{len(key)} profiles", end="", flush=True)
    except RuntimeError as x:
        sys.exit(f"\nERRO: {x}")
    finally:
        ex.shutdown(wait=False, cancel_futures=True)
    print()
    with open(cache + ".tmp", "w") as f:
        json.dump({"kos": key, "hits": {f"{g}|{k}": v for (g, k), v in M.items()}}, f)
    os.replace(cache + ".tmp", cache)
    return dict(M)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=DATA_DIR)
    ap.add_argument("--kofam")
    ap.add_argument("--cpus", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    a = ap.parse_args()
    tax = os.path.join(a.base, "09_phylogeny", "taxa.tsv")
    if not os.path.exists(tax):
        sys.exit(f"ERROR: could not find {tax} (is the data directory set?)")
    hs = find_exe(["hmmsearch"], "-h")
    if not hs:
        sys.exit("ERROR: could not find o hmmsearch (pacote hmmer).")
    kofam = find_kofam(a.kofam)
    out_dir = os.path.join(a.base, "16_heme")
    os.makedirs(out_dir, exist_ok=True)
    tmpdir = tempfile.TemporaryDirectory(prefix="heme_", dir=os.path.expanduser("~"))

    def stop(*_):
        signal.signal(signal.SIGTERM, signal.SIG_IGN)
        print("\nInterrompido. run it again to carry on.", flush=True)
        subprocess.run(["pkill", "-P", str(os.getpid())])
        tmpdir.cleanup()
        os._exit(1)
    for s in (signal.SIGTERM, signal.SIGHUP, signal.SIGINT):
        signal.signal(s, stop)

    esp, phylum = {}, {}
    for c, col in ((tax, "tip"), (os.path.join(a.base, "05_sister_comparison",
                                               "sister_traits.tsv"), "accession")):
        if os.path.exists(c):
            with open(c, encoding="utf-8") as f:
                for l in csv.DictReader(f, delimiter="\t"):
                    if l["phylum"] in (PHYLUM, SISTER) and l[col] not in phylum:
                        phylum[l[col]], esp[l[col]] = l["phylum"], l["species"]
    vista = set()
    for g in list(phylum):
        if (phylum[g], esp[g]) in vista:
            del phylum[g]
        else:
            vista.add((phylum[g], esp[g]))
    faa = os.path.join(tmpdir.name, "all.faa")
    size = {}
    with open(faa, "w") as o:
        for g in list(phylum):
            c = next((x for x in (os.path.join(a.base, "03_proteins", g + ".faa"),
                                  os.path.join(a.base, "09_phylogeny", "proteins",
                                               g + ".faa"))
                      if os.path.exists(x)), None)
            if not c:
                print(f"  WARNING: no proteins for {g} ({esp[g]})")
                del phylum[g]
                continue
            S = read_seqs(c)
            size[g] = sum(len(s) for s in S) * 3 / 1e6
            o.writelines(f">{g}__{i}\n{s}\n" for i, s in enumerate(S) if s)
    A = sorted((g for g in phylum if phylum[g] == PHYLUM), key=lambda g: esp[g])
    B = sorted((g for g in phylum if phylum[g] == SISTER), key=lambda g: esp[g])
    print(f"{PHYLUM}: {len(A)} genomes | {SISTER}: {len(B)}", flush=True)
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

    print("[1/3] Genes do KEGG", flush=True)
    kos = kos_in_map(os.path.join(out_dir, "kegg_porphyrin.json"))
    group = {}
    for k in sorted(set(lim) & (kos | set(definitions))):
        d = definitions.get(k, "")
        g = next((n for n, p in GROUPS if re.search(p, d, re.I)), None)
        if g or (k in kos and re.search(r"heme|porphyrin|porphobilinogen|"
                                        r"ferrochelatase|siroheme", d, re.I)):
            group[k] = g or "Other porphyrin gene"
    used = [k for k in group if os.path.exists(f"{kofam}/profiles/{k}.hmm")]
    print(f"  {len(used)} profiles to search, in {len(set(group.values()))} groups",
          flush=True)

    print(f"[2/3] Searching {len(phylum)} genomes (a few minutes)", flush=True)
    M = search_profiles(used, lim, kofam, hs, faa, out_dir, tmpdir.name, a.cpus)

    print("[3/3] Tables", flush=True)
    gs = A + B
    with open(os.path.join(out_dir, "heme_genes.tsv"), "w", newline="",
              encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["group", "KO", "definition", f"present_{PHYLUM}",
                    f"weak_{PHYLUM}", f"present_{SISTER}", f"weak_{SISTER}"]
                   + [esp[g] for g in gs])
        conta = lambda k, G, c: sum(M.get((g, k), 0) >= c for g in G)
        for k in sorted(used, key=lambda k: (group[k], k)):
            if not (conta(k, gs, WEAK)):
                continue
            w.writerow([group[k], k, definitions.get(k, ""), conta(k, A, STRONG),
                        conta(k, A, WEAK), conta(k, B, STRONG), conta(k, B, WEAK)]
                       + [round(M.get((g, k), 0), 2) for g in gs])
    # a group counts as present in a genome when at least one of its genes reaches STRONG
    tem = {(n, g): max([M.get((g, k), 0) for k in used if group[k] == n] or [0])
           for n, _ in GROUPS for g in gs}
    group_in = lambda n, G, c=STRONG: sum(tem[n, g] >= c for g in G)
    T = ["=== SUMMARY ===", f"{PHYLUM}: {len(A)} genomes | {SISTER}: {len(B)}",
         f"Proteome size (Mb of CDS): {PHYLUM} "
         f"{min(size[g] for g in A):.2f} a {max(size[g] for g in A):.2f} | {SISTER} "
         f"{min(size[g] for g in B):.2f} a {max(size[g] for g in B):.2f}", "",
         f"{'group':<42}{PHYLUM:>12}{SISTER:>10}   fracos"]
    for n, _ in GROUPS:
        T.append(f"{n:<42}{group_in(n, A):>8}/{len(A)}{group_in(n, B):>8}/{len(B)}   "
                 f"{group_in(n, A, WEAK)}/{len(A)}")
    T.append("")
    completas = []
    for v, req in ROUTES.items():
        ok = [n for n in req if group_in(n, A) >= MIN_GEN]
        if len(ok) == len(req):
            completas.append(v)
        T.append(f"via {v}: {len(ok)} de {len(req)} groups in {MIN_GEN}+ genomes"
                 + ("" if len(ok) == len(req) else
                    "; falta " + ", ".join(n for n in req if n not in ok)))
    mat = group_in("Cytochrome c maturation", A) >= MIN_GEN
    cap = group_in("Heme uptake and transport", A) >= MIN_GEN
    T += ["", f"cytochrome c maturation: {'yes' if mat else 'no'} | "
          f"haem uptake: {'yes' if cap else 'no'}"]
    v = ("makes its own haem (" + ", ".join(completas) + ")" if completas else
         "TAKES UP HAEM" if mat and cap else
         "UNDECIDED: it assembles cytochromes, but the haem's origin does not appear" if mat
         else "ANNOTATION LIMIT")
    T.append("VERDICT: " + v)
    T.append("\nGenes present in 9+ genomes of the phylum, by group:")
    for n, _ in GROUPS:
        L = [k for k in used if group[k] == n and sum(M.get((g, k), 0) >= STRONG
                                                     for g in A) >= MIN_GEN]
        if L:
            T.append(f"  [{n}]")
            for k in L:
                T.append(f"    {k} {sum(M.get((g, k), 0) >= STRONG for g in A)}/11 "
                         f"{sum(M.get((g, k), 0) >= STRONG for g in B)}/{len(B)} "
                         f"{definitions.get(k, '')[:62]}")
    T = "\n".join(T)
    with open(os.path.join(out_dir, "SUMMARY.txt"), "w", encoding="utf-8") as f:
        f.write(T + "\n")
    print("\n" + T + f"\n\nSaida: {out_dir}\n=== TERMINADO: heme_filo.py ===")
    tmpdir.cleanup()


if __name__ == "__main__":
    main()
