#!/usr/bin/env python3
"""Compare the TonB machinery between the two phyla, reading ko_presence.tsv.

An earlier version failed to read the file because it assumed genomes in the
rows and KOs in the columns. ko_presence.tsv is the other way round: KOs in the
rows, genomes in the columns. The layout is now detected from the header rather
than assumed, and printed so that it can be checked.

Usage
  python3 scripts/sister_ko_lookup.py --data-dir DIR
"""
import csv, glob, gzip, os, re, sys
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

TARGET = {"K03832": "TonB", "K03561": "ExbB", "K03562": "ExbD",
        "K03559": "ExbD/TolR", "K02014": "receptor TBDR",
        "K02013": "ABC ferro perm", "K02016": "ABC ferro lig"}
THRESHOLD = 1.0
PREFERRED = ["15_functional_profile/ko_presence.tsv",
              "16_heme/heme_genes.tsv"]

# --- quem e quem -------------------------------------------------------
s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
if not os.path.exists(s1):
    sys.exit("ERROR: could not find Table_S1_genomes.tsv")
phylum, name, mb = {}, {}, {}
with open(s1) as f:
    r = csv.DictReader(f, delimiter="\t")
    campos = r.fieldnames or []
    for line in r:
        a = (line.get("Accession") or "").strip()
        if not a:
            continue
        phylum[a] = (line.get("Phylum") or "").strip()
        name[a] = (line.get("Genome") or "").strip()
        for c in campos:
            cl = c.strip().lower()
            if "size" in cl or cl.endswith("(mb)"):
                try:
                    mb[a] = float((line.get(c) or "").replace(",", "").strip())
                    break
                except ValueError:
                    pass

def keys(a):
    ks = {a, name.get(a, "")}
    m = re.match(r"GC[AF]_(\d+)\.\d+", a)
    if m:
        d = m.group(1).lstrip("0")
        ks |= {"GCA-" + d, "GCA_" + d, "GCF-" + d, d}
    return {k for k in ks if k}

mapping = {}
for a in phylum:
    for k in keys(a):
        mapping.setdefault(k, a)

def open_maybe_gzip(p):
    return gzip.open(p, "rt", errors="replace") if p.endswith(".gz") \
        else open(p, errors="replace")

# --- choose the file ---------------------------------------------------
alvo_arq = None
for rel in PREFERRED:
    p = os.path.join(DATA_DIR, rel)
    if os.path.exists(p):
        alvo_arq = p
        break
if alvo_arq is None:
    cands = [p for p in glob.glob(os.path.join(DATA_DIR, "**", "*.tsv"), recursive=True)
             if "ko" in os.path.basename(p).lower()]
    if not cands:
        sys.exit("ERROR: found neither ko_presence.tsv nor an equivalent.")
    alvo_arq = cands[0]
print("File:", os.path.relpath(alvo_arq, DATA_DIR))

with open_maybe_gzip(alvo_arq) as f:
    header = [c.strip() for c in f.readline().rstrip("\n").split("\t")]
print("Header (%d columns): %s%s"
      % (len(header), " | ".join(header[:6]), " | ..." if len(header) > 6 else ""))

col_genoma = {i: mapping[c] for i, c in enumerate(header) if c in mapping}
col_ko = {i: c for i, c in enumerate(header) if re.fullmatch(r"K\d{5}", c)}

if len(col_genoma) >= 2:
    layout = "transposto"
elif len(col_ko) >= 2:
    layout = "largo"
else:
    layout = "long"
print("Layout detected: %s (%d genome columns, %d KO columns)"
      % (layout, len(col_genoma), len(col_ko)))

# --- le ----------------------------------------------------------------
values = defaultdict(dict)
with open_maybe_gzip(alvo_arq) as f:
    f.readline()
    if layout == "transposto":
        ik = next((i for i, c in enumerate(header)
                   if c.lower() in ("ko", "kegg", "ko_id", "id")), 0)
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if len(c) <= ik:
                continue
            ko = c[ik].strip()
            if ko not in TARGET:
                continue
            for i, acc in col_genoma.items():
                if len(c) > i and c[i].strip():
                    try:
                        values[acc][ko] = float(c[i])
                    except ValueError:
                        pass
    elif layout == "largo":
        ic = next((i for i, c in enumerate(header)
                   if c.lower() in ("accession", "genome", "acesso", "id")), 0)
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            acc = mapping.get(c[ic].strip()) if len(c) > ic else None
            if acc is None:
                continue
            for i, ko in col_ko.items():
                if ko in TARGET and len(c) > i and c[i].strip():
                    try:
                        values[acc][ko] = float(c[i])
                    except ValueError:
                        pass
    else:
        ic = next((i for i, c in enumerate(header)
                   if c.lower() in ("accession", "genome", "acesso")), 0)
        ik = next((i for i, c in enumerate(header) if c.lower() in ("ko", "kegg")), 1)
        iv = next((i for i, c in enumerate(header)
                   if c.lower() in ("value", "ratio", "ratio", "count", "n")), None)
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if len(c) <= max(ic, ik):
                continue
            acc, ko = mapping.get(c[ic].strip()), c[ik].strip()
            if acc is None or ko not in TARGET:
                continue
            v = c[iv].strip() if iv is not None and len(c) > iv else "1"
            try:
                values[acc][ko] = float(v)
            except ValueError:
                values[acc][ko] = 1.0

cob = {f_: sum(1 for a in phylum if phylum[a] == f_ and values.get(a))
       for f_ in ("Xiabingiota", "Delongbacteria")}
print("Genomes read: Xiabingiota %d, Delongbacteria %d"
      % (cob["Xiabingiota"], cob["Delongbacteria"]))
if cob["Delongbacteria"] == 0 or cob["Xiabingiota"] == 0:
    print("\nOne of the phyla is still missing. Send over the first three rows:")
    print("   head -3 '%s'" % alvo_arq)
    print("=== TERMINADO: acha_ko_irmao.py ===")
    sys.exit(0)

# --- table -------------------------------------------------------------
order = ["K03832", "K03561", "K03562", "K03559", "K02014", "K02013", "K02016"]
print("\n" + "=" * 92)
print("TonB MACHINERY, BOTH PHYLA, BITSCORE OVER THRESHOLD")
print("%-26s %-15s %5s %5s %5s %6s %6s %6s %6s %5s"
      % ("genome", "phylum", "TonB", "ExbB", "ExbD", "Exb/Tol", "recep",
         "ABCp", "ABCl", "Mb"))
for acc in sorted(phylum, key=lambda x: (phylum[x] != "Xiabingiota", name[x])):
    v = values.get(acc)
    if not v:
        print("%-26s %-15s   -- no data --" % (name[acc][:26], phylum[acc][:15]))
        continue
    print("%-26s %-15s %5.2f %5.2f %5.2f %6.2f %6.2f %6.2f %6.2f %5.2f"
          % (name[acc][:26], phylum[acc][:15],
             *[v.get(k, 0.0) for k in order], mb.get(acc, float("nan"))))

print("\nPresent = ratio >= %.1f" % THRESHOLD)
for f_ in ("Xiabingiota", "Delongbacteria"):
    accs = [a for a in phylum if phylum[a] == f_ and values.get(a)]
    size = [mb[a] for a in accs if a in mb]
    print("\n  %s (%d genomes, median %.2f Mb):"
          % (f_, len(accs), sorted(size)[len(size) // 2] if size else float("nan")))
    for ko in order:
        pres = sum(1 for a in accs if values[a].get(ko, 0) >= THRESHOLD)
        best = max((values[a].get(ko, 0) for a in accs), default=0)
        print("     %-14s present in %2d of %2d   (best ratio %.2f)"
              % (TARGET[ko], pres, len(accs), best))

print("\n" + "=" * 92)
print("HOW TO READ")
print("This file holds bitscore ratios, that is PRESENCE, not copy")
print("number. The median of 9 receptors per genome came from counting")
print("proteins in annotation_*.tsv, which exists for Xiabingiota only: to")
print("comparing copy number requires the sister to have the same annotation.")
print("If the sister gives zero here, at 97%% completeness, the absence is real.")
print("If the ratio comes out between 0.5 and 1.0, it is a distant homologue at the threshold, and the")
print("the difference becomes one of degree, not of presence - write it that way.")
print("Size goes into the table because 3.6 against 2.5 Mb already predicts fewer of")
print("everything in the sister: presence/absence does not suffer from that, counting does.")
print("=== TERMINADO: acha_ko_irmao.py ===")
