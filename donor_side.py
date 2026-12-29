#!/usr/bin/env python3
"""Where does the electron come from? The donor side of the chain.

The bis-His wire conducts in a window of roughly -400 to -100 mV. To feed it
needs a donor BELOW that window. This script profiles the donor dehydrogenases
across the 22 genomes and puts each couple's standard potential beside them, so
that the whole chain is laid out rather than the acceptor alone.

The clue was already in the neighbourhood analysis: formate dehydrogenase gamma
subunit (K00127) in 10 of 11 genomes and 10 loci, the most conserved gene beside
the cytochromes. The gamma subunit is the cytochrome of the membrane-bound Fdh,
so finding it with the alpha subunit points to a respiratory Fdh rather than a
cytoplasmic one.

Standard potentials at pH 7 are tabulated textbook values, used only to order
the candidates. They are not a measurement of this work.

Usage
  python3 scripts/donor_side.py --data-dir DIR
"""
import csv, os, re, sys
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

# group, KO, label, standard potential of the donor couple (mV, pH 7) or None
DONORS = [
    ("formato", "K00123", "Fdh alfa (fdhF/fdoG)", -432),
    ("formato", "K00124", "Fdh beta", -432),
    ("formato", "K00126", "Fdh subunidade", -432),
    ("formato", "K00127", "Fdh gamma (cytochrome)", -432),
    ("formato", "K08348", "Fdh-N alfa", -432),
    ("formato", "K08349", "Fdh-N beta", -432),
    ("formato", "K08350", "Fdh-N gama", -432),
    ("H2", "K06281", "[NiFe] hidrogenase grande", -414),
    ("H2", "K06282", "[NiFe] hidrogenase pequena", -414),
    ("H2", "K05922", "uptake hydrogenase", -414),
    ("H2", "K00436", "hidrogenase bidirecional HoxH", -414),
    ("H2", "K00532", "[FeFe] hidrogenase", -414),
    ("H2", "K00533", "[FeFe] hidrogenase grande", -414),
    ("NADH", "K00330", "Nuo A", -320),
    ("NADH", "K00335", "Nuo F", -320),
    ("NADH", "K00338", "Nuo I", -320),
    ("piruvato", "K00169", "PFOR alfa", -500),
    ("piruvato", "K00170", "PFOR beta", -500),
    ("piruvato", "K00171", "PFOR delta", -500),
    ("piruvato", "K00172", "PFOR gama", -500),
    ("CO", "K03518", "CODH pequena", -520),
    ("CO", "K03519", "CODH media", -520),
    ("CO", "K03520", "CODH grande", -520),
    ("sulfeto", "K17218", "sulfeto:quinona oxidorredutase", -270),
    ("enxofre", "K17222", "SoxA", -200),
    ("enxofre", "K17223", "SoxX", -200),
    ("enxofre", "K17224", "SoxB", -200),
    ("succinato", "K00239", "Sdh A", 30),
    ("succinato", "K00240", "Sdh B", 30),
    ("lactato", "K00101", "lactato desidrogenase (quinona)", -190),
    ("glicerol-3P", "K00111", "G3P desidrogenase", -190),
    ("quinona", "K02257", "heme O sintase", None),
    ("quinona", "K15876", "NrfH (quinol desidrogenase)", None),
]
MENAQUINONE = "M00116"      # menaquinone: with no quinol pool the route changes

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
        ks |= {"GCA-" + d, "GCA_" + d}
    return {k for k in ks if k}


mapping = {}
for a in phylum:
    for k in keys(a):
        mapping.setdefault(k, a)

# --- ko_presence.tsv, layout transposto --------------------------------
kp = os.path.join(DATA_DIR, "15_functional_profile", "ko_presence.tsv")
if not os.path.exists(kp):
    sys.exit("ERROR: could not find ko_presence.tsv")
pres = defaultdict(dict)
with open(kp, errors="replace") as f:
    header = [c.strip() for c in f.readline().rstrip("\n").split("\t")]
    col = {i: mapping[c] for i, c in enumerate(header) if c in mapping}
    ik = next((i for i, c in enumerate(header)
               if c.lower() in ("ko", "kegg", "ko_id")), 0)
    targets = {k for _g, k, _r, _p in DONORS}
    for ln in f:
        c = ln.rstrip("\n").split("\t")
        if len(c) <= ik:
            continue
        ko = c[ik].strip()
        if ko not in targets:
            continue
        for i, acc in col.items():
            if len(c) > i and c[i].strip():
                try:
                    pres[acc][ko] = float(c[i])
                except ValueError:
                    pass
print("genomes read from ko_presence: %d" % len(pres))
if not pres:
    sys.exit("ERROR: no genome matched. Check the ko_presence.tsv header.")

XIABINGIOTA = [a for a in phylum if phylum[a] == "Xiabingiota" and pres.get(a)]
FROM_ = [a for a in phylum if phylum[a] == "Delongbacteria" and pres.get(a)]

print("\n" + "=" * 104)
print("DONOR SIDE: WHAT CAN FEED THE WIRE")
print("%-14s %-32s %-9s %12s %14s %8s"
      % ("group", "enzyme", "KO", "Xiabingiota", "Delongbacteria", "E0' mV"))
by_group = defaultdict(lambda: [0, 0])
for group, ko, rot, pot in DONORS:
    nx = sum(1 for a in XIABINGIOTA if pres[a].get(ko, 0) >= 1.0)
    nd = sum(1 for a in FROM_ if pres[a].get(ko, 0) >= 1.0)
    if nx or nd:
        by_group[group][0] = max(by_group[group][0], nx)
        by_group[group][1] = max(by_group[group][1], nd)
    print("%-14s %-32s %-9s %7d de %2d %9d de %2d %8s"
          % (group, rot[:32], ko, nx, len(XIABINGIOTA), nd, len(FROM_),
             ("%+d" % pot) if pot is not None else "-"))

print("\n" + "=" * 104)
print("SUMMARY BY DONOR (best subunit of each group)")
print("%-14s %12s %14s %8s  %s"
      % ("group", "Xiabingiota", "Delongbacteria", "E0' mV", "alimenta o fio?"))
for group in sorted(by_group, key=lambda g: -by_group[g][0]):
    nx, nd = by_group[group]
    pot = next((p for g, _k, _r, p in DONORS if g == group), None)
    if pot is None:
        cabe = "no couple potential"
    elif pot < -100:
        cabe = "YES, it lies below the window"
    else:
        cabe = "no, it lies above -100 mV"
    print("%-14s %7d de %2d %9d de %2d %8s  %s"
          % (group, nx, len(XIABINGIOTA), nd, len(FROM_),
             ("%+d" % pot) if pot is not None else "-", cabe))

# --- menaquinona --------------------------------------------------------
mod = os.path.join(DATA_DIR, "15_functional_profile", "modules.tsv")
if os.path.exists(mod):
    with open(mod, errors="replace") as f:
        cabm = [c.strip() for c in f.readline().rstrip("\n").split("\t")]
        colm = {i: mapping[c] for i, c in enumerate(cabm) if c in mapping}
        im = next((i for i, c in enumerate(cabm)
                   if c.lower() in ("module", "module", "id")), 0)
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if len(c) > im and c[im].strip() == MENAQUINONE:
                vx = [float(c[i]) for i, a in colm.items()
                      if a in XIABINGIOTA and len(c) > i and c[i].strip()
                      and re.match(r"^-?[\d.]+$", c[i].strip())]
                vd = [float(c[i]) for i, a in colm.items()
                      if a in FROM_ and len(c) > i and c[i].strip()
                      and re.match(r"^-?[\d.]+$", c[i].strip())]
                if vx:
                    print("\n  menaquinone (%s), median completeness:" % MENAQUINONE)
                    print("     Xiabingiota %.2f   Delongbacteria %.2f"
                          % (sorted(vx)[len(vx) // 2],
                             sorted(vd)[len(vd) // 2] if vd else float("nan")))
                break

print("\n" + "=" * 104)
print("HOW TO READ")
print("The chain only closes with a donor BELOW the wire's window (-400 to -100 mV) and")
print("an acceptor ABOVE it. Formate (-432), H2 (-414) and pyruvate (-500) fit;")
print("succinate (+30) would not feed that wire, only a higher-potential route.")
print("\nFdh gamma is the cytochrome of the membrane-bound Fdh: gamma alongside alpha points to an Fdh")
print("a respiratory Fdh, tied to the quinol pool, rather than a cytoplasmic one. If gamma")
print("appears without the alpha subunit, the annotation is incomplete and the call does not stand.")
print("\nIf the sister group has the same donors, what sets Xiabingiota apart")
print("is not where it takes electrons from but where it sends them - which fits")
print("everything seen so far.")
print("\nCAUTION: the potentials are tabulated redox-couple values at pH 7, used")
print("here only to order the candidates. They are not a measurement of this work, and")
print("real conditions in the environment shift all of them.")
print("=== TERMINADO: lado_doador.py ===")
