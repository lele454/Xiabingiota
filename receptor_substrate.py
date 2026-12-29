#!/usr/bin/env python3
"""Two controls the TonB result needs before it becomes a conclusion.

PART 1 - Is the absence in Delongbacteria real, or is it missing genome?
Zero in 11 of 11 may be biology or may be a worse assembly. The script compares
completeness, contamination, size and protein count between the phyla. If the
sister is far more incomplete, the zero is worth nothing.

PART 2 - Are the receptors for haem or for polymer?
K02014 is the whole TBDR family. In Bacteroidetes it annotates SusC, which
imports polysaccharide and peptide, not haem. A median of 9 per genome in a
phylum that carries 77 exported enzyme families smells of a Sus-type system
rather than haem uptake. What tells the two apart is the gene's neighbourhood:

  SusD/RagB alongside + a hydrolase in the same locus -> a PUL, imports polymer
  a periplasmic binding protein + an ABC cassette     -> metal, haem or B12
  neither                                            -> undecided

9 of 11 genomes carry the iron-complex ABC transporter, which pulls towards the
second reading, but an ABC transporter and a neighbourhood are different
things: this script looks at the locus.

Usage
  python3 scripts/receptor_substrate.py --data-dir DIR
"""
import csv, glob, os, re, sys
from collections import defaultdict

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []
DATA_DIR = next((b for b in DATA_DIR_CANDIDATES if os.path.isdir(b)), None)
if DATA_DIR is None:
    sys.exit("ERROR: data directory not found. Set XIABINGIOTA_DATA or pass --data-dir")
print("Base:", DATA_DIR)

WINDOW = 5          # genes on each side
RECEPTOR = "K02014"

# --- what to look for in the neighbourhood ----------------------------
SUSD = (r"\bSusD\b|\bRagB\b|SusE|SusF|starch-binding|"
        r"outer membrane lipoprotein.*(?:carbohydrate|starch|glycan)")
SUSD_KO = {"K21572"}
ABC = {"K02013", "K02015", "K02016",      # complexo de ferro
       "K02193", "K06858",                # BtuF e afins
       "K02011", "K02012",                # ferrico
       "K09815", "K09816", "K09817"}      # zinco/manganes ABC
ABC_TXT = (r"periplasmic.*binding|substrate-binding protein|"
           r"ABC.*(?:permease|ATP-binding).*(?:iron|heme|haem|cobalamin|"
           r"vitamin B12|zinc|manganese)")
HAEM = r"\bhemin\b|\bheme\b|\bhaem\b|hemophore|HmuT|HmuU|HmuV|ChuT|ChuU|ChuV|HasR"
HYDROLASE = r"EC:3\.2\.1|EC:3\.4|glycoside hydrolase|peptidase|protease|sulfatase"
TONB = {"K03832", "K03561", "K03562", "K03559"}


def carrega_anotacao():
    """acesso -> {indice: (ko, definicao)}"""
    out = defaultdict(dict)
    for p in sorted(glob.glob(os.path.join(
            DATA_DIR, "15_functional_profile", "annotation_*.tsv"))):
        with open(p, errors="replace") as f:
            header = [c.strip().lower() for c in f.readline().rstrip("\n").split("\t")]
            def col(*n):
                for x in n:
                    if x in header:
                        return header.index(x)
                return None
            ip, ik = col("protein", "id"), col("ko")
            idf = col("definition", "ko definition")
            if ip is None:
                continue
            for ln in f:
                c = ln.rstrip("\n").split("\t")
                if len(c) <= ip or not c[ip].strip():
                    continue
                m = re.match(r"(GC[AF]_\d+\.\d+)__(\d+)$", c[ip].strip())
                if not m:
                    continue
                out[m.group(1)][int(m.group(2))] = (
                    c[ik].strip() if ik is not None and len(c) > ik else "",
                    c[idf].strip() if idf is not None and len(c) > idf else "")
    return out


def indice_para_contig(acc):
    """le o .faa e devolve [contig do indice 0, do 1, ...]"""
    targets = []
    for pattern in ("**/%s*.faa" % acc, "**/%s*.faa.gz" % acc):
        targets += glob.glob(os.path.join(DATA_DIR, pattern), recursive=True)
    if not targets:
        return None
    path = sorted(targets, key=len)[0]
    open_maybe_gzip = __import__("gzip").open if path.endswith(".gz") else open
    contigs = []
    with open_maybe_gzip(path, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                name = ln[1:].split()[0]
                contigs.append(name.rsplit("_", 1)[0])
    return contigs


def median(v):
    v = sorted(v)
    if not v:
        return float("nan")
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2


# ======================= PART 1 ========================================
s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
if not os.path.exists(s1):
    sys.exit("ERROR: could not find Table_S1_genomes.tsv")
phylum, name, meta = {}, {}, {}
with open(s1) as f:
    r = csv.DictReader(f, delimiter="\t")
    campos = r.fieldnames or []
    for line in r:
        a = (line.get("Accession") or "").strip()
        if not a:
            continue
        phylum[a] = (line.get("Phylum") or "").strip()
        name[a] = (line.get("Genome") or "").strip()
        meta[a] = line

def as_float(line, *names):
    for n in names:
        for c in campos:
            if c.strip().lower() == n:
                v = (line.get(c) or "").replace(",", "").replace("%", "").strip()
                try:
                    return float(v)
                except ValueError:
                    pass
    return None

print("\n" + "=" * 78)
print("PART 1: IS THE ABSENCE IN THE SISTER REAL?")
METRICS = [("completeness", ("completeness", "completeness (%)")),
            ("contamination", ("contamination", "contamination (%)")),
            ("size (Mb)", ("genome size (mb)", "size (mb)", "genome size")),
            ("n proteins", ("proteins", "cds", "n proteins", "protein count"))]
print("%-16s %14s %16s" % ("", "Xiabingiota", "Delongbacteria"))
missing = []
for rot, keys in METRICS:
    rows = {}
    for f_ in ("Xiabingiota", "Delongbacteria"):
        v = [as_float(meta[a], *keys) for a in phylum if phylum[a] == f_]
        v = [x for x in v if x is not None]
        rows[f_] = median(v) if v else None
    if rows["Xiabingiota"] is None:
        missing.append(rot)
        continue
    x, d = rows["Xiabingiota"], rows["Delongbacteria"]
    print("%-16s %14.1f %16.1f" % (rot, x, d if d is not None else float("nan")))
if missing:
    print("(no column in Table_S1 for: %s)" % ", ".join(missing))

# a direct count of annotated proteins, which does not depend on Table_S1
anot = carrega_anotacao()
for f_ in ("Xiabingiota", "Delongbacteria"):
    v = [len(anot.get(a, {})) for a in phylum if phylum[a] == f_]
    print("proteins in the annotation, median %-15s %6d" % (f_, median(v)))

print("\nReading: if completeness and protein count are alike,")
print("the sister's zero is biological. If the sister is far smaller, the zero may")
print("be missing genome alone, and the dichotomy does not hold.")

# ======================= PART 2 ========================================
print("\n" + "=" * 78)
print("PART 2: WHICH SUBSTRATE? THE RECEPTOR'S NEIGHBOURHOOD DECIDES")

classes = defaultdict(int)
by_genome = []
sem_faa = []
detail = []

for acc in sorted(phylum, key=lambda x: name[x]):
    if phylum[acc] != "Xiabingiota":
        continue
    d = anot.get(acc, {})
    recs = sorted(i for i, (ko, _) in d.items() if ko == RECEPTOR)
    if not recs:
        continue
    contigs = indice_para_contig(acc)
    if contigs is None:
        sem_faa.append(name[acc])
        continue
    cont = {"PUL": 0, "metal": 0, "ambos": 0, "indefinido": 0}
    for i in recs:
        if i >= len(contigs):
            continue
        meu = contigs[i]
        neighbour = [j for j in range(i - WINDOW, i + WINDOW + 1)
               if j != i and 0 <= j < len(contigs) and contigs[j] == meu]
        tem_susd = tem_abc = tem_hemo = tem_hidrol = False
        labels = []
        for j in neighbour:
            ko, df = d.get(j, ("", ""))
            if ko in SUSD_KO or (df and re.search(SUSD, df, re.I)):
                tem_susd = True; labels.append("SusD")
            if ko in ABC or (df and re.search(ABC_TXT, df, re.I)):
                tem_abc = True; labels.append("ABC")
            if df and re.search(HAEM, df, re.I):
                tem_hemo = True; labels.append("HAEM")
            if df and re.search(HYDROLASE, df, re.I):
                tem_hidrol = True; labels.append("hidrolase")
        pul = tem_susd or (tem_hidrol and not tem_abc)
        met = tem_abc or tem_hemo
        c = ("ambos" if pul and met else "PUL" if pul
             else "metal" if met else "indefinido")
        cont[c] += 1
        classes[c] += 1
        if tem_hemo:
            detail.append("%s__%d: HAEM explicit in the locus" % (acc, i))
    by_genome.append((name[acc], len(recs), cont))

print("\n%-26s %5s %6s %7s %7s %11s"
      % ("genome", "recep", "PUL", "metal", "ambos", "indefinido"))
for g, n_, c in by_genome:
    print("%-26s %5d %6d %7d %7d %11d"
          % (g[:26], n_, c["PUL"], c["metal"], c["ambos"], c["indefinido"]))

tot = sum(classes.values())
print("\nTotal de receptores examinados: %d" % tot)
for c in ("PUL", "metal", "ambos", "indefinido"):
    if tot:
        print("   %-11s %4d  (%4.1f%%)" % (c, classes[c], 100.0 * classes[c] / tot))
if detail:
    print("\nLoci with an explicit haem annotation:")
    for x in detail[:20]:
        print("  ", x)
else:
    print("\nNo receptor locus carries an explicit haem annotation.")
if sem_faa:
    print("\nWARNING: no .faa, skipped: %s" % ", ".join(sem_faa))

print("\nMETHOD CAVEAT: the window is %d genes by index in the .faa, within the"
      % WINDOW)
print("the same contig. A neighbouring index does not guarantee a neighbouring gene if the annotation")
print("did not preserve prodigal's order. A high 'undetermined' means the")
print("the annotation is poor in the locus, not that the receptor is orphaned: 74% of")
print("of the haem budget already sits in KO-less proteins.")
print("=== TERMINADO: receptores_substrato.py ===")
