#!/usr/bin/env python3
"""Which of the paper's claims rest on symmetric data?

Two phyla were once compared using a file that held only one of them. This
script says, for every table and every figure data file, how many genomes of
each phylum it covers. A file with 22 supports a contrast; a file with 11
supports a description of Xiabingiota and nothing more.

Usage
  python3 scripts/symmetry_audit.py --data-dir DIR
"""
import csv, glob, gzip, os, re, sys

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

s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
if not os.path.exists(s1):
    sys.exit("ERROR: could not find Table_S1_genomes.tsv")
phylum, name = {}, {}
with open(s1) as f:
    for line in csv.DictReader(f, delimiter="\t"):
        a = (line.get("Accession") or "").strip()
        if a:
            phylum[a] = (line.get("Phylum") or "").strip()
            name[a] = (line.get("Genome") or "").strip()

def keys(a):
    ks = {a, name.get(a, "")}
    m = re.match(r"GC[AF]_(\d+)\.\d+", a)
    if m:
        d = m.group(1).lstrip("0")
        ks |= {"GCA-" + d, "GCA_" + d, "GCF-" + d}
    return {k for k in ks if k}

stamps = {}
for a in phylum:
    for k in keys(a):
        stamps.setdefault(k, a)

N = {f_: sum(1 for a in phylum if phylum[a] == f_)
     for f_ in ("Xiabingiota", "Delongbacteria")}
print("Table_S1: %d Xiabingiota + %d Delongbacteria"
      % (N["Xiabingiota"], N["Delongbacteria"]))

def open_maybe_gzip(p):
    return gzip.open(p, "rt", errors="replace") if p.endswith(".gz") \
        else open(p, errors="replace")

paths = sorted(set(
    glob.glob(os.path.join(DATA_DIR, "supplementary", "*.tsv"))
    + glob.glob(os.path.join(DATA_DIR, "figures", "*.tsv"))
    + glob.glob(os.path.join(DATA_DIR, "15_functional_profile", "*.tsv"))
    + glob.glob(os.path.join(DATA_DIR, "16_heme", "*.tsv"))))

rows = []
for p in paths:
    try:
        with open_maybe_gzip(p) as f:
            text = f.read(4_000_000)
    except OSError:
        continue
    achou = {stamps[k] for k in stamps if k in text}
    x = sum(1 for a in achou if phylum[a] == "Xiabingiota")
    d = sum(1 for a in achou if phylum[a] == "Delongbacteria")
    rows.append((os.path.relpath(p, DATA_DIR), x, d))

print("\n" + "=" * 84)
print("%-52s %5s %7s  %s" % ("file", "Xiab", "Delong", "sustenta"))
for rel, x, d in rows:
    if x == 0 and d == 0:
        veredicto = "no genome cited"
    elif d == 0:
        veredicto = "SO DESCRICAO de Xiabingiota"
    elif d < N["Delongbacteria"] or x < N["Xiabingiota"]:
        veredicto = "contraste PARTIAL - confira"
    else:
        veredicto = "contraste completo"
    print("%-52s %5d %7d  %s" % (rel[:52], x, d, veredicto))

print("\n" + "=" * 84)
print("HOW TO USE THIS TABLE")
print("Before writing any sentence with 'unlike Delongbacteria',")
print("'exclusive to the phylum' or 'absent from the sister group', find here the file of")
print("where the number came from. If the Delong column is 0, the sentence cannot be")
print("written: the data never looked at the sister. That does not invalidate the number")
print("as a description of Xiabingiota - it only invalidates the contrast.")
print("\nThe per-genome numbers (copy counts, haems, families) came from the")
print("annotation_*.tsv, which holds 11 genomes. To become a contrast, the sister")
print("has to go through the same KOfam. It is a single run, and it fixes at")
print("every copy-number comparison in the paper at once.")
print("=== TERMINADO: auditoria_simetria.py ===")
