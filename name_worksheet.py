#!/usr/bin/env python3
"""A worksheet for each genome, so that an epithet can be chosen from a real
trait.

An epithet that describes the organism is worth more than a mythological figure
picked at random. This script gathers, genome by genome across Xiabingiota: the
environment of origin, the genome size, the multi-haem cytochromes, the haem
budget, the largest cytochrome, and which terminal acceptor each one carries
(NrfA against the octahaem). From that an epithet can be written that the
diagnosis supports.

Usage
  python3 scripts/name_worksheet.py --data-dir DIR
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

CXXCH = re.compile(r"(?=(C..CH))")
MIN_HAEMS = 4
NRFA, OCTA = "K03385", "K10535"

# --- Table_S1: environment and size ------------------------------------
s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
if not os.path.exists(s1):
    sys.exit("ERROR: could not find Table_S1_genomes.tsv")
target, name, mb, amb = [], {}, {}, {}
with open(s1) as f:
    r = csv.DictReader(f, delimiter="\t")
    campos = r.fieldnames or []
    col_amb = next((c for c in campos
                    if re.search(r"environ|habitat|ambiente|source|isolation|biome",
                                 c, re.I)), None)
    for line in r:
        a = (line.get("Accession") or "").strip()
        if not a or (line.get("Phylum") or "").strip() != "Xiabingiota":
            continue
        target.append(a)
        name[a] = (line.get("Genome") or "").strip()
        amb[a] = (line.get(col_amb) or "").strip() if col_amb else ""
        for c in campos:
            cl = c.strip().lower()
            if "size" in cl or cl.endswith("(mb)"):
                try:
                    mb[a] = float((line.get(c) or "").replace(",", "").strip())
                    break
                except ValueError:
                    pass
print("environment column: %s" % (col_amb or "NOT FOUND - run environment_search.py"))

# --- cytochromes, straight from the .faa -------------------------------
def acha_faa(acc):
    for p in ("**/%s*.faa" % acc, "**/%s*.faa.gz" % acc):
        h = glob.glob(os.path.join(DATA_DIR, p), recursive=True)
        if h:
            return sorted(h, key=len)[0]
    return None

def cit(path):
    open_maybe_gzip = gzip.open if path.endswith(".gz") else open
    hemes, pid, buf = [], None, []
    def fecha():
        if pid is None:
            return
        n = len(CXXCH.findall("".join(buf).replace("*", "")))
        if n >= MIN_HAEMS:
            hemes.append(n)
    with open_maybe_gzip(path, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                fecha(); pid, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    fecha()
    return len(hemes), sum(hemes), (max(hemes) if hemes else 0)

# --- terminal acceptor, from ko_presence -------------------------------
aceptor = {}
kp = os.path.join(DATA_DIR, "15_functional_profile", "ko_presence.tsv")
if os.path.exists(kp):
    with open(kp, errors="replace") as f:
        header = [c.strip() for c in f.readline().rstrip("\n").split("\t")]
        mapping = {}
        for a in target:
            for i, c in enumerate(header):
                if c == a or c == name[a]:
                    mapping[i] = a
        ik = next((i for i, c in enumerate(header)
                   if c.lower() in ("ko", "kegg", "ko_id")), 0)
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if len(c) <= ik:
                continue
            ko = c[ik].strip()
            if ko not in (NRFA, OCTA):
                continue
            for i, a in mapping.items():
                if len(c) > i:
                    try:
                        if float(c[i]) >= 1.0:
                            aceptor.setdefault(a, set()).add(ko)
                    except ValueError:
                        pass
else:
    print("WARNING: no ko_presence.tsv; the acceptor column comes out empty.")

print("\n" + "=" * 104)
print("FICHA DE each genome DE XIABINGIOTA")
print("%-26s %5s %6s %6s %6s %-12s %s"
      % ("genome", "Mb", "citocr", "haems", "largest", "acceptor", "environment"))
for a in sorted(target, key=lambda x: name[x]):
    p = acha_faa(a)
    n = h = m = 0
    if p:
        n, h, m = cit(p)
    ks = aceptor.get(a, set())
    rot = ("NrfA+octa" if len(ks) == 2 else
           "NrfA" if NRFA in ks else "octaheme" if OCTA in ks else "-")
    print("%-26s %5.2f %6d %6d %6d %-12s %s"
          % (name[a][:26], mb.get(a, float("nan")), n, h, m, rot, amb.get(a, "")[:40]))

print("\n" + "=" * 104)
print("HOW TO USE")
print("An epithet should come from something the paper's diagnosis supports: the environment")
print("(sediment, hydrothermal vent, aquifer), the terminal acceptor, or the")
print("the extreme of the haem budget. Avoid an epithet that repeats the genus and")
print("avoid -bacter and -microbium, as agreed.")
print("=== TERMINADO: ficha_para_nomes.py ===")
