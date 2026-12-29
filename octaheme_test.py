#!/usr/bin/env python3
"""Are the 8-haem cytochromes of Xiabingiota reductases or oxidases?

The same test as the one run on JAJVIF01, pointed instead at the K10535
proteins of Xiabingiota (7 proteins in 6 genomes). The logic, the UniProt
references and the site positions are the same; what changes is the input set,
the minimum of each cutoff (scaled to the number of proteins) and the output
directory, which is 17_octaheme_xiabingiota so that the earlier test is not
overwritten.

Cutoffs, fixed before the tree was built:
  1. no tyrosine at the site in 80% or more of the proteins;
  2. the same fraction separated from the three oxidative enzymes by a branch
     with UFBoot at or above 95, on the same side as at least one known
     reductase.
  1 and 2 both pass                 -> LIKELY REDUCTASE
  1 fails, or 3 or more proteins group (UFBoot at or above 95) with an
     oxidative enzyme and no reductase in the group -> HYPOTHESIS FAILS
  anything else                      -> FUNCTION UNKNOWN

Usage
  python3 scripts/octaheme_test.py --data-dir DIR

Safe to interrupt and restart: it resumes where it stopped.
"""
import argparse
import csv
import glob
import math
import os
import re
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_DIR = str(_DATA) if _DATA else ""
UNI = "https://rest.uniprot.org/uniprotkb/"
MODEL, UFB = "LG+F+R5", 95
FRACTION = 0.80                      # minimum fraction of the proteins at each cutoff
TARGET_KOS = "K10535"
OXIDASES = {"Q50925": "HAO_Nitrosomonas", "Q1PX48": "HOX_Kuenenia",
       "Q1PW30": "HDH_Kuenenia"}
REDUCTASES = {"B9L5N5": "eHao_Nautilia", "A7GXI5": "eHao_C_curvus",
       "A0ACG9DTU1": "eHao_C_fetus", "Q1PVE0": "HAOr_Kuenenia",
       "A8AB33": "IhOCC_Ignicoccus"}
SITE = {"HAO_Nitrosomonas": 491, "HOX_Kuenenia": 451, "HDH_Kuenenia": 462,
         "HAOr_Kuenenia": 522, "IhOCC_Ignicoccus": 522, "eHao_Nautilia": 464,
         "eHao_C_curvus": 428}
MOTIF = re.compile(r"(?=[GAS].[DN][YW]..([A-Z]))")


def find(names, teste):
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
                p = subprocess.run([c, teste], stdout=subprocess.DEVNULL,
                                   stderr=subprocess.DEVNULL, timeout=60,
                                   stdin=subprocess.DEVNULL, env=environment(c))
            except (OSError, subprocess.TimeoutExpired):
                continue
            if p.returncode == 0:
                return c
    return None


def environment(prog):
    e = dict(os.environ)
    e["PATH"] = os.path.dirname(prog) + os.pathsep + e.get("PATH", "")
    return e


def download(url):
    for i in range(5):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read().decode(), r.headers.get("Link") or ""
        except (urllib.error.URLError, OSError) as e:
            err = e
            time.sleep(3 * (i + 1))
    sys.exit(f"ERROR ao baixar {url[:90]}: {err}")


def iter_fasta(txt):
    d = {}
    for b in txt.split(">")[1:]:
        h, *s = b.split("\n")
        d[h.strip()] = "".join(s).replace("*", "").replace(" ", "")
    return d


def read_file(path):
    with open(path) as f:
        return iter_fasta(f.read())


def read_seqs(path):
    """Registros in file order. does not use dicionario: cabecalhos repetidos
    colapsariam e deslocariam os indices."""
    out, h, buf = [], None, []
    with open(path, errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                if h is not None:
                    out.append((h, "".join(buf)))
                h, buf = ln[1:].strip(), []
            else:
                buf.append(ln.strip().replace("*", "").replace(" ", ""))
    if h is not None:
        out.append((h, "".join(buf)))
    return out


def write_fasta(path, d):
    with open(path + ".tmp", "w") as f:
        for k, s in d.items():
            f.write(f">{k}\n{s}\n")
    os.replace(path + ".tmp", path)


def hemes(s):
    return len(re.findall(r"(?=C..C[HK])", s))


def family_from_pfam(path):
    if os.path.exists(path):
        return read_file(path)
    out = {}
    url = UNI + "search?" + urllib.parse.urlencode(
        {"query": "xref:pfam-PF13447 AND length:[380 TO 750]",
         "format": "fasta", "size": 500})
    while url:
        t, link = download(url)
        for h, s in iter_fasta(t).items():
            m = re.search(r"OS=(.*?) OX=", h)
            org = re.sub(r"[^A-Za-z0-9]+", "_", m.group(1) if m else "x")
            out[h.split("|")[1] + "_" + org[:40].strip("_")] = s
        m = re.search(r'<([^>]+)>; rel="next"', link)
        url = m.group(1) if m else None
    write_fasta(path, out)
    return out


def kmers(s, k=3):
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def similarity(a, b):
    return len(a & b) / min(len(a), len(b))


def choose(fam, target, outside, cutoff):
    """The 3 most similar to each protein, plus one representative per group."""
    fam = {k: s for k, s in fam.items()
           if hemes(s) >= 7 and k.split("_")[0] not in outside}
    K = {k: kmers(s) for k, s in fam.items()}
    fica = []
    for s in target.values():
        q = kmers(s)
        fica += sorted(K, key=lambda k: (-similarity(q, K[k]), k))[:3]
    fica = list(dict.fromkeys(fica))
    for k in sorted(K, key=lambda k: (-len(fam[k]), k)):
        if all(similarity(K[k], K[j]) < cutoff for j in fica):
            fica.append(k)
    return {k: fam[k] for k in fica}


def site(name, s):
    if name in SITE:
        return s[SITE[name] - 1]
    end = [m.start() for m in re.finditer(r"(?=C..C[HK])", s)][-1]
    m = [x.group(1) for x in MOTIF.finditer(s, end + 5)]
    return m[-1] if m else "?"


def sitio_no_alinhamento(A):
    """The site residue, read in the alignment column where the references'
    published positions fall.

    The MOTIF regular expression, used earlier for the proteins with no known
    position, is wrong in 4 of the 7 comparable references (it gives '?' in
    three, and H in HOX_Kuenenia where the published position says Y), so it
    cannot measure cutoff 1. The published positions all fall in one alignment
    column, and that is where each protein's residue comes from. A gap becomes
    '?'.
    """
    cols = {}
    for k, pos in SITE.items():
        if k not in A:
            continue
        n = 0
        for i, c in enumerate(A[k]):
            if c not in "-.":
                n += 1
                if n == pos:
                    cols[k] = i
                    break
    if not cols:
        sys.exit("ERROR: no reference with a known position is in the "
                 "alinhamento.")
    comum = max(set(cols.values()), key=list(cols.values()).count)
    outside = {k: v + 1 for k, v in cols.items() if v != comum}
    if outside:
        sys.exit("ERROR: the references do not all fall in the same column.\n"
                 "      shared column: %d; outside it: %s" % (comum + 1, outside))
    aa = {k: (v[comum] if v[comum] not in "-." else "?") for k, v in A.items()}
    print("    site: column %d of the alignment, where the %d references fall "
          "with a published position" % (comum + 1, len(cols)))
    return comum, aa


def newick(t):
    branches, stack, i = [], [], 0
    t = t.strip().rstrip(";")
    while i < len(t):
        c = t[i]
        if c == "(":
            stack.append(set())
            i += 1
        elif c == ",":
            i += 1
        else:
            fecha = c == ")"
            if fecha:
                i += 1
            m = re.match(r"[^,():]*", t[i:])
            name = m.group(0)
            i += m.end()
            m = re.match(r":[^,()]*", t[i:])
            if m:
                i += m.end()
            if fecha:
                g = stack.pop()
                sup = float(name.split("/")[-1]) if name else None
                branches.append((frozenset(g), sup))
            else:
                g = {name}
            if stack:
                stack[-1] |= g
    return branches


# --------------------------------------------------------------------------
def alvos_da_tabela(base):
    """K10535 proteins in multiheme_*.tsv: id, species, length, haems."""
    cands = [p for p in sorted(glob.glob(os.path.join(
        base, "15_functional_profile", "multiheme_*.tsv")))
        if "neighbour" not in os.path.basename(p)]
    if not cands:
        sys.exit("ERROR: could not find 15_functional_profile/multiheme_*.tsv")
    ids = []
    for p in cands:
        with open(p) as f:
            for line in csv.DictReader(f, delimiter="\t"):
                if (line.get("KO") or "").strip() != TARGET_KOS:
                    continue
                def as_float(c):
                    v = (line.get(c) or "").strip()
                    return int(v) if v.isdigit() else None
                ids.append({"protein": line["protein"].strip(),
                            "species": (line.get("species") or "").strip(),
                            "length": as_float("length"),
                            "cxxch": as_float("CXXCH")})
    if not ids:
        sys.exit(f"ERROR: no protein with KO {TARGET_KOS} in those tables.")
    return ids


def lista_fastas(base):
    """Every protein FASTA in the tree, databases excluded."""
    pular = {"gunc_db", "genomad_db", "dbcan_db", "deepsig", "checkm_db",
             "gtdbtk_db", "kofam", "node_modules"}
    out = []
    for root, dirs, arqs in os.walk(base):
        dirs[:] = [d for d in dirs
                   if d not in pular and not d.startswith(".")]
        for a in arqs:
            if a.endswith((".faa", ".fa", ".fasta")):
                out.append(os.path.join(root, a))
    return sorted(out)


def parte_id(pid):
    """'GCA_963663545.1__2687' -> ('GCA_963663545.1', '2687')."""
    m = re.match(r"(GC[AF]_\d+(?:\.\d+)?)\D*?(\d+)$", pid)
    if m:
        return m.group(1), m.group(2)
    return "", ""


def bate(sq, target):
    """Does the sequence have the length and the CXXCH motifs the table claims?"""
    if target["length"] is not None and len(sq) != target["length"]:
        return False
    if target["cxxch"] is not None and hemes(sq) != target["cxxch"]:
        return False
    return target["length"] is not None or target["cxxch"] is not None


def casa_cabecalho(h, pid, acc, as_float):
    """Is this FASTA header that protein?"""
    tok = h.split()[0] if h.split() else h
    if pid and pid in h:
        return True
    if not as_float:
        return False
    campos = re.split(r"[_|.\s]+", tok)
    return bool(campos) and campos[-1] == as_float


def acha_sequencias(base, ids, dado):
    """Take each sequence by record index and check it against the table.

    The number at the end of the ID ('GCA_963663545.1__2687') is the 0-based
    index of the record in that genome's .faa, NOT the gene number on the
    contig: prodigal numbers per contig and the two coincide only for the
    first. Prodigal's sequences end in '*', which does not count towards the
    length.
    If the length or the CXXCH motif count does not match the table, the script
    searches the whole file for the one protein that does match; where there is
    not exactly one, it stops rather than return the wrong protein.
    """
    paths = [dado] if dado else lista_fastas(base)
    if not paths:
        sys.exit("ERROR: found no .faa/.fasta inside " + base)

    out_dir, conferidas = {}, 0
    for target in ids:
        pid = target["protein"]
        acc, as_float = parte_id(pid)
        idx = int(as_float) if as_float.isdigit() else -1
        formas = {acc + ".faa", acc.replace(".", "_") + ".faa"} - {".faa"}
        arqs = ([p for p in paths if os.path.basename(p) in formas]
                or [p for p in paths if acc and acc in os.path.basename(p)])
        if not arqs:
            print(f"      {pid}: no .faa carrying the accession {acc} in the name")
            continue
        p = arqs[0]
        try:
            regs = read_seqs(p)
        except OSError as e:
            print(f"      {pid}: could not open {p} ({e})")
            continue

        esc, como = None, ""
        if 0 <= idx < len(regs):
            h, sq = regs[idx]
            if bate(sq, target):
                esc, como = (h, sq), "indice"
        if esc is None:
            iguais = [(h, sq) for h, sq in regs if bate(sq, target)]
            if len(iguais) == 1:
                esc, como = iguais[0], "the only match"
            elif len(iguais) > 1:
                print(f"      {pid}: {len(iguais)} proteins of the file match "
                      f"with length {target['length']} e {target['cxxch']} "
                      f"hemes; cannot escolher")
                continue
            else:
                print(f"      {pid}: no protein of {os.path.basename(p)} "
                      f"has {target['length']} aa e {target['cxxch']} motivos "
                      f"CXXCH")
                continue

        h, sq = esc
        tok = h.split()[0] if h.split() else h
        contig = tok.rsplit("_", 1)[0]
        stamp = acc.replace(".", "_") if acc else re.sub(r"\W+", "_", pid)
        out_dir[f"XIAB_{stamp}_{as_float}"] = sq
        conferidas += 1
        print(f"      {pid}  {target['species']}  {len(sq)} aa  {hemes(sq)} "
              f"hemes  [{tok}, contig {contig}, {como}]")

    if not out_dir:
        sys.exit("ERROR: could not resolve any of the proteins.\n"
                 "      Run octaheme_diagnostic.py and show the output.")
    print(f"    sequencias: {conferidas} de {len(ids)}, all of them checked "
          f"against the length and haem count in the table")
    missing = [a["protein"] for a in ids
              if f"XIAB_{parte_id(a['protein'])[0].replace('.', '_')}"
                 f"_{parte_id(a['protein'])[1]}" not in out_dir]
    if missing:
        print("      NOT resolved: " + ", ".join(missing))
    return out_dir


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=DATA_DIR)
    ap.add_argument("--proteins", help="FASTA of the sequences, if the script "
                                        "cannot find it itself")
    ap.add_argument("--cpus", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--cutoff", type=float, default=0.30)
    a = ap.parse_args()
    if not os.path.isdir(a.base):
        sys.exit(f"ERROR: could not find {a.base}\nIs the data directory set? "
                 + (str(_DATA) if _DATA else ""))
    mafft = find(["mafft"], "--version")
    iq = find(["iqtree3", "iqtree2", "iqtree"], "--version")
    if not mafft or not iq:
        sys.exit(f"ERROR: mafft: {mafft} | iqtree: {iq}\nInstale: micromamba "
                 "create -y -n octa_ok -c conda-forge -c bioconda mafft iqtree")
    out_dir = os.path.join(a.base, "17_octaheme_xiabingiota")
    os.makedirs(out_dir, exist_ok=True)
    path = lambda n: os.path.join(out_dir, n)

    print("1/4 sequencias", flush=True)
    ids = alvos_da_tabela(a.base)
    print(f"    {len(ids)} proteins with a KO {TARGET_KOS} in the table")
    target = acha_sequencias(a.base, ids, a.proteins)
    N = len(target)
    MIN_OK = max(2, math.ceil(FRACTION * N))
    print(f"    minimum of the cutoffs: {MIN_OK} de {N}")
    oito = sum(1 for s in target.values() if 7 <= hemes(s) <= 9)
    if oito < N / 2.0:
        print(f"    WARNING: so {oito} de {N} has 7 to 9 CXXCH motifs. Either the FASTA "
              "is not the right one,\n           or the K10535 annotation caught something else. "
              "Check this before trusting the result.")

    if os.path.exists(path("references.faa")):
        ref = read_file(path("references.faa"))
    else:
        ref = {}
        for ac, n in {**OXIDASES, **REDUCTASES}.items():
            d = iter_fasta(download(UNI + ac + ".fasta")[0])
            if len(d) != 1:
                sys.exit(f"ERROR: UniProt did not return {ac}")
            ref[n] = next(iter(d.values()))
        write_fasta(path("references.faa"), ref)
    fam_arq = path("PF13447.faa")
    antigo = os.path.join(a.base, "11_octaheme_test", "PF13447.faa")
    if not os.path.exists(fam_arq) and os.path.exists(antigo):
        write_fasta(fam_arq, read_file(antigo))          # reaproveita o download anterior
        print("    family PF13447 reused from 11_octaheme_test")
    fam = family_from_pfam(fam_arq)
    neighbour = choose(fam, target, set(OXIDASES) | set(REDUCTASES), a.cutoff)
    print(f"    {N} de Xiabingiota, {len(ref)} referencias, {len(neighbour)} da "
          f"family (of {len(fam)})", flush=True)
    ent = {**target, **ref, **neighbour}
    if not (os.path.exists(path("input.faa")) and read_file(path("input.faa")) == ent):
        for v in glob.glob(path("aligned.faa")) + glob.glob(path("tree.*")):
            os.remove(v)
        write_fasta(path("input.faa"), ent)

    print("2/4 alinhamento (a few minutes)", flush=True)
    if not os.path.exists(path("aligned.faa")):
        with open(path("aligned.tmp"), "w") as f:
            p = subprocess.run([mafft, "--localpair", "--maxiterate", "100",
                                "--thread", str(a.cpus), "--quiet", "input.faa"],
                               stdout=f, stderr=subprocess.PIPE, text=True,
                               cwd=out_dir, env=environment(mafft))
        if p.returncode:
            sys.exit("ERROR in mafft: " + p.stderr[-400:])
        os.replace(path("aligned.tmp"), path("aligned.faa"))
    A = read_file(path("aligned.faa"))
    if set(A) != set(ent):
        sys.exit("ERROR: incomplete alignment; delete aligned.faa and run it again")

    print("3/4 tirosina", flush=True)
    COL, aa = sitio_no_alinhamento(A)
    controle = (all(aa.get(n) == "Y" for n in OXIDASES.values())
                and all(aa.get(n) in ("W", "F") for n in REDUCTASES.values()))
    if not controle:
        print("    ERROR: column %d does not reproduce the published residues: %s"
              % (COL + 1, {n: aa.get(n) for n in
                           list(OXIDASES.values()) + list(REDUCTASES.values())}))
    without = [k for k in target if aa[k] not in "Y?"]

    print("4/4 tree (a few minutes)", flush=True)
    L = len(next(iter(A.values())))
    cols = [i for i in range(L)
            if sum(s[i] != "-" for s in A.values()) >= 0.5 * len(A)]
    if not os.path.exists(path("tree.iqtree")):
        write_fasta(path("trimmed.faa"),
               {k: "".join(s[i] for i in cols) for k, s in A.items()})
        p = subprocess.run([iq, "-s", "trimmed.faa", "-m", MODEL, "-B", "1000",
                            "-alrt", "1000", "-T", str(a.cpus), "--prefix",
                            "tree", "--seed", "1", "--quiet"], cwd=out_dir,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           text=True, env=environment(iq))
        if p.returncode:
            sys.exit("ERROR in iqtree: " + p.stdout[-600:])
    with open(path("tree.treefile")) as f:
        branches = newick(f.read())
    all_items = frozenset(ent)
    sides = [x for g, s in branches if s is not None and s >= UFB
             for x in (g, all_items - g) if 1 < len(x) < len(all_items) - 1]
    oxi, red = set(OXIDASES.values()), set(REDUCTASES.values())
    group, junto_oxi = {}, []
    for k in target:
        c = [g for g in sides if k in g and not g & oxi and g & red]
        group[k] = min(c, key=len) if c else None
        c = [g for g in sides if k in g and g & oxi and not g & red]
        if c:
            junto_oxi.append(k)
    sep = [k for k in target if group[k]]
    meu = set(target)
    linh, resta = [], set(target)
    for g in sorted({g for g in sides if len(g & meu) > len(g) / 2},
                    key=len, reverse=True):
        if g & resta:
            linh.append(g & resta)
            resta -= g
    linh += [{k} for k in sorted(resta)]

    with open(path("octaheme_result.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["protein", "residue_at_Tyr491", "supported_split_from_oxidative",
                    "reductases_in_smallest_group", "group_size", "lineage"])
        for k in target:
            g = group[k]
            w.writerow([k, aa[k], "yes" if g else "no",
                        ",".join(sorted(g & red)) if g else "",
                        len(g) if g else "",
                        1 + next(i for i, x in enumerate(linh) if k in x)])

    c1, c2 = len(without) >= MIN_OK, len(sep) >= MIN_OK
    if not controle:
        v = "NO VERDICT: the tyrosine controls failed"
    elif not c1 or len(junto_oxi) >= 3:
        v = "HYPOTHESIS FAILS"
    elif c2:
        v = "LIKELY REDUCTASE"
    else:
        v = "FUNCTION UNKNOWN"
    R = ["===== SUMMARY (Xiabingiota) =====",
         f"tree: {len(ent)} proteins, {len(cols)} posicoes, {MODEL}",
         f"site read in column {COL + 1} do alinhamento (posicoes "
         f"published positions of the references); the regular expression was discarded "
         f"by missing 4 of the 7 references",
         f"controles da tirosina: {'ok' if controle else 'failed'}  "
         + " ".join(f"{n}={aa[n]}" for n in [*OXIDASES.values(), *REDUCTASES.values()]),
         "", f"{'protein':<28}{'aa':<4}{'separada':<10}reductases in the smallest group"]
    for k in target:
        g = group[k]
        R.append(f"{k:<28}{aa[k]:<4}{'yes' if g else 'no':<10}"
                 + (f"{', '.join(sorted(g & red))} ({len(g)} in the group)" if g else "-"))
    R += ["", f"cutoff 1, no tyrosine: {len(without)}/{N} (minimo {MIN_OK}) "
          + ("passed" if c1 else "failed"),
          f"cutoff 2, separated from the oxidative enzymes: {len(sep)}/{N} (minimo {MIN_OK}) "
          + ("passed" if c2 else "failed"),
          f"grouped with oxidative enzymes: {len(junto_oxi)}",
          f"Xiabingiota lineages in the tree: {len(linh)}, tamanhos "
          + " ".join(str(len(x)) for x in sorted(linh, key=len, reverse=True)),
          f"VERDICT: {v}", "================================"]
    txt = "\n".join(R)
    with open(path("SUMMARY.txt"), "w") as f:
        f.write(txt + "\n")
    print("\n" + txt + f"\n\nArquivos em {out_dir}")
    print("=== TERMINADO: testa_octaheme_xiabingiota.py ===")


if __name__ == "__main__":
    main()
