#!/usr/bin/env python3
"""How many multi-haem cytochrome families are there, and which belong to the
whole phylum?

Family A is in 6 of the 11 genomes. The clustering turned up a group of 11
proteins carrying 18 haems each. If that is one per genome, it is phylum core,
more conserved than family A and with twice the haems - and nobody has looked
at it.

This script runs the census: it clusters the Xiabingiota cytochromes into
families, counts in how many genomes each one appears, and looks for each
family in the sister phylum. What comes out is the list of core against
accessory families, with family A in the middle for comparison.

CHAINING. Single linkage joins A-B and B-C even when A and C do not resemble
each other, and the result is a "group" that is not a family. The group of 25
with 9 to 40 haems and 237 to 1035 residues looks exactly like that. So the
script measures each group's DENSITY: the fraction of member pairs that
actually find each other. A real family is close to a clique (density near 1).
A chained group comes out sparse, and the script flags it.

It writes one FASTA per core family, ready for the structural search.

Usage
  python3 scripts/family_census.py --data-dir DIR
  python3 scripts/family_census.py --data-dir DIR --min 4
  python3 scripts/family_census.py --data-dir DIR --evalue 1e-30
"""
import csv, glob, gzip, itertools, os, re, shutil, subprocess, sys, tempfile
from collections import defaultdict

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

args = sys.argv[1:]


def opcao(name, pattern, conv=str):
    if name in args:
        return conv(args[args.index(name) + 1])
    return pattern


MIN_HAEMS = opcao("--min", 8, int)
EVAL = opcao("--e", "1e-50")
MIN_DENSITY = 0.80
AA_RATIO = 1.8      # size spread tolerated
HAEM_RATIO = 1.6   # spread of haem counts tolerated
posic = [a for a in args if not a.startswith("--")
         and a not in (str(MIN_HAEMS), str(EVAL))]

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []
DATA_DIR = next((b for b in DATA_DIR_CANDIDATES if os.path.isdir(b)), None)
if DATA_DIR is None:
    sys.exit("ERROR: data directory not found. Set XIABINGIOTA_DATA or pass --data-dir")
print("Base:", DATA_DIR)
print("Minimum haems: %d     phmmer cutoff: %s" % (MIN_HAEMS, EVAL))

CXXCH = re.compile(r"(?=(C..CH))")
CXXCK = re.compile(r"(?=(C..CK))")

if not shutil.which("phmmer"):
    sys.exit("ERROR: phmmer is not on PATH. Activate the HMMER environment.")


def le_fasta_arquivo(path):
    open_maybe_gzip = gzip.open if path.endswith(".gz") else open
    out_dir, header, buf = [], None, []
    with open_maybe_gzip(path, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                if header is not None:
                    out_dir.append((header, "".join(buf)))
                header, buf = ln[1:].strip().split()[0], []
            elif header is not None:
                buf.append(ln.strip())
    if header is not None:
        out_dir.append((header, "".join(buf)))
    return out_dir


def proteomas(phylum):
    s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
    if not os.path.exists(s1):
        sys.exit("ERROR: could not find supplementary/Table_S1_genomes.tsv")
    target = {}
    with open(s1, errors="replace") as f:
        for line in csv.DictReader(f, delimiter="\t"):
            a = (line.get("Accession") or "").strip()
            if a and (line.get("Phylum") or "").strip() == phylum:
                target[a] = (line.get("Genome") or "").strip() or a
    prots, found = [], 0
    for acc, g in target.items():
        path = None
        for p in ("**/%s*.faa" % acc, "**/%s*.faa.gz" % acc):
            h = glob.glob(os.path.join(DATA_DIR, p), recursive=True)
            if h:
                path = sorted(h, key=len)[0]
                break
        if not path:
            continue
        found += 1
        for header, seq in le_fasta_arquivo(path):
            s = seq.replace("*", "").upper()
            if s:
                prots.append((g, header, s))
    print("%-16s %2d genomes of %2d, %6d proteins"
          % (phylum, found, len(target), len(prots)))
    return prots, found


def write_tsv(path, trios):
    with open(path, "w") as f:
        for _, c, s in trios:
            f.write(">%s\n%s\n" % (c, s))


def pares_phmmer(fa_q, fa_alvo, tmp, label):
    """Return {(query, target)} with a hit below the cutoff."""
    tbl = os.path.join(tmp, label + ".tbl")
    r = subprocess.run(["phmmer", "--tblout", tbl, "-E", str(EVAL), "--noali",
                        "--cpu", "2", fa_q, fa_alvo],
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    if r.returncode != 0 or not os.path.exists(tbl):
        print("   WARNING: phmmer failed em %s: %s"
              % (label, r.stderr.decode("utf-8", "replace")[:120]))
        return set()
    pairs = set()
    with open(tbl, errors="replace") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            campos = ln.split()
            if len(campos) >= 3:
                pairs.add((campos[2], campos[0]))   # query, target
    return pairs


# -------------------------------------------------------------------- input
xia, n_xia = proteomas("Xiabingiota")
delo, n_delo = proteomas("Delongbacteria")
if not xia:
    sys.exit("ERROR: none proteoma de Xiabingiota.")

cit = [(g, c, s) for g, c, s in xia if len(CXXCH.findall(s)) >= MIN_HAEMS]
print("\nXiabingiota cytochromes with %d haems or more: %d"
      % (MIN_HAEMS, len(cit)))
if not cit:
    sys.exit("ERROR: no cytochrome above the cutoff.")

tmp = tempfile.mkdtemp(prefix="censo_")
fa_cit = os.path.join(tmp, "cit.faa")
write_tsv(fa_cit, cit)

# -------------------------------------------------------------- agrupamento
print("Clustering (phmmer all against all)...")
pairs = pares_phmmer(fa_cit, fa_cit, tmp, "auto")
parent = {c: c for g, c, s in cit}


def root(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x


neighbour = defaultdict(set)
for a, b in pairs:
    if a in parent and b in parent:
        parent[root(a)] = root(b)
        if a != b:
            neighbour[a].add(b)
            neighbour[b].add(a)

groups = defaultdict(list)
por_nome = {}
for g, c, s in cit:
    groups[root(c)].append((g, c, s))
    por_nome[c] = (g, s)

# ------------------------------------------------------- measures of the group
familias = []
for r, membros in groups.items():
    names = [c for g, c, s in membros]
    n = len(names)
    if n > 1:
        liga = sum(1 for a, b in itertools.combinations(names, 2)
                   if b in neighbour[a])
        dens = liga / float(n * (n - 1) / 2)
    else:
        dens = 1.0
    hemes = [len(CXXCH.findall(s)) for g, c, s in membros]
    tams = [len(s) for g, c, s in membros]
    gen = sorted(set(g for g, c, s in membros))
    familias.append({
        "membros": membros, "n": n, "densidade": round(dens, 2),
        "genomes": len(gen), "lista_genomas": gen,
        "hemes_min": min(hemes), "hemes_max": max(hemes),
        "hemes_mediana": sorted(hemes)[len(hemes) // 2],
        "aa_min": min(tams), "aa_max": max(tams),
        "por_genoma": round(n / float(len(gen)), 2),
        "cxxck": sum(len(CXXCK.findall(s)) for g, c, s in membros),
        "r_aa": round(max(tams) / float(min(tams)), 2),
        "r_hemes": round(max(hemes) / float(min(hemes)), 2)})
for fam in familias:
    motivos = []
    if fam["n"] > 2 and fam["densidade"] < MIN_DENSITY:
        motivos.append("density %.2f" % fam["densidade"])
    if fam["r_aa"] > AA_RATIO:
        motivos.append("lengths %.1fx" % fam["r_aa"])
    if fam["r_hemes"] > HAEM_RATIO:
        motivos.append("haems %.1fx" % fam["r_hemes"])
    fam["encadeado"] = bool(motivos) and fam["n"] > 2
    fam["reason"] = ", ".join(motivos)
if True:
    pass
familias.sort(key=lambda d: (-d["genomes"], -d["n"]))

# --------------------------------------------- search in the sister phylum
sister = {}
if delo:
    fa_delo = os.path.join(tmp, "delo.faa")
    write_tsv(fa_delo, delo)
    print("Looking for each family in Delongbacteria...")
    pares_i = pares_phmmer(fa_cit, fa_delo, tmp, "sister")
    alvo_genoma = {}
    for g, c, s in delo:
        alvo_genoma[c] = g
    achou = defaultdict(set)
    for q, a in pares_i:
        if q in por_nome and a in alvo_genoma:
            achou[q].add(alvo_genoma[a])
    for fam in familias:
        gs = set()
        for g, c, s in fam["membros"]:
            gs |= achou.get(c, set())
        sister[id(fam)] = gs

# ------------------------------------------------------------------ output
print("\n" + "=" * 112)
print("FAMILY CENSUS  (%d Xiabingiota genomes, %d Delongbacteria)"
      % (n_xia, n_delo))
print("%-4s %5s %6s %7s %8s %12s %12s %6s %7s"
      % ("fam", "prot", "genom", "dens", "per gene", "haems", "aa", "CXXCK",
         "sister"))
for i, fam in enumerate(familias, 1):
    if fam["n"] < 2 and fam["genomes"] < 2:
        continue
    h = ("%d" % fam["hemes_min"] if fam["hemes_min"] == fam["hemes_max"]
         else "%d a %d" % (fam["hemes_min"], fam["hemes_max"]))
    a = ("%d" % fam["aa_min"] if fam["aa_min"] == fam["aa_max"]
         else "%d-%d" % (fam["aa_min"], fam["aa_max"]))
    stamp = ("  <- suspect (%s)" % fam["reason"]) if fam["encadeado"] else ""
    ni = len(sister.get(id(fam), ()))
    print("%-4d %5d %6d %7.2f %8.2f %12s %12s %6d %7s%s"
          % (i, fam["n"], fam["genomes"], fam["densidade"], fam["por_genoma"],
             h, a, fam["cxxck"], "%d/%d" % (ni, n_delo) if delo else "-",
             stamp))

core = [f for f in familias
          if f["genomes"] == n_xia and not f["encadeado"]]
print("\n" + "=" * 112)
print("CORE FAMILIES: present in all %d genomes, with no suspicion" % n_xia)
if not core:
    print("none. No multi-haem cytochrome family is universal in the phylum.")
else:
    for i, fam in enumerate(familias, 1):
        if fam not in core:
            continue
        ni = len(sister.get(id(fam), ()))
        print("\n  Family %d: %d proteins in %d genomes (%.2f per genome)"
              % (i, fam["n"], fam["genomes"], fam["por_genoma"]))
        print("     haems %d to %d, %d to %d aa, density %.2f"
              % (fam["hemes_min"], fam["hemes_max"], fam["aa_min"],
                 fam["aa_max"], fam["densidade"]))
        print("     CXXCK no total: %d" % fam["cxxck"])
        if delo:
            print("     in Delongbacteria: %d of the %d genomes" % (ni, n_delo))
            if ni == 0:
                print("     -> exclusiva de Xiabingiota")

d = os.path.join(DATA_DIR, "16_heme")
os.makedirs(d, exist_ok=True)
t = os.path.join(d, "censo_familias.tsv")
with open(t, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["family", "n_proteins", "n_genomes", "density", "chained",
                "per_genome", "haems_min", "haems_max", "haems_median",
                "aa_min", "aa_max", "CXXCK_total", "sister_genomes",
                "flag_reason", "genomes"])
    for i, fam in enumerate(familias, 1):
        w.writerow([i, fam["n"], fam["genomes"], fam["densidade"],
                    "yes" if fam["encadeado"] else "no", fam["por_genoma"],
                    fam["hemes_min"], fam["hemes_max"], fam["hemes_mediana"],
                    fam["aa_min"], fam["aa_max"], fam["cxxck"],
                    len(sister.get(id(fam), ())), fam["reason"],
                    ";".join(fam["lista_genomas"])])
print("\nTabela: %s" % t)

tp = os.path.join(d, "censo_proteinas.tsv")
with open(tp, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["family", "genome", "protein", "aa", "CXXCH", "CXXCK"])
    for i, fam in enumerate(familias, 1):
        for g, c, s in sorted(fam["membros"]):
            w.writerow([i, g, c, len(s), len(CXXCH.findall(s)),
                        len(CXXCK.findall(s))])
print("Per protein: %s" % tp)

fd = os.path.join(d, "familias_fasta")
os.makedirs(fd, exist_ok=True)
n_fa = 0
for i, fam in enumerate(familias, 1):
    if fam["genomes"] >= 5 and not fam["encadeado"]:
        write_tsv(os.path.join(fd, "familia_%02d.faa" % i), fam["membros"])
        n_fa += 1
print("FASTA of the %d families in 5 genomes or more: %s" % (n_fa, fd))
print("\n" + "=" * 112)
print("FINISHED.")
