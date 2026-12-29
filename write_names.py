#!/usr/bin/env python3
"""Write the nomes.tsv file that the figures and tables already know how to read.

figure_metabolism.py, figure_multiheme.py and supplementary_tables.py all call
load_names(DATA_DIR), which looks for nomes.tsv at the top of the data
directory and in supplementary/. With the file in place the alphanumeric labels
become binomials on their own, in italics wherever the script already does that.
figure_tree.py labels phyla rather than tips, so it does not use this file.

To change a name, edit the NAMES dictionary below and run it again.

Usage
  python3 scripts/write_names.py --data-dir DIR
"""
import csv, os, sys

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

# GTDB label  ->  (binomial, why that epithet)
NAMES = {
    "JAUIFJ01 sp030429345":   ("Xiabingia floccicola",
                               "type species of the phylum; biofloc rearing seawater"),
    "CAIWAD01 sp030685015":   ("Idupisca apkallu",
                               "groundwater"),
    "CAIWAD01 sp020726405":   ("Idupisca speluncae",
                               "biofilme de caverna sulfidica"),
    "CAIWAD01 sp041675285":   ("Idupisca lixivii",
                               "chorume de aterro"),
    "CAIWAD01 sp903910645":   ("Idupisca lacustris",
                               "agua de lago"),
    "JACKCN01 sp020634015":   ("Lernihydra limosa",
                               "activated sludge; the only one with both NrfA and the octahaem"),
    "CAYFPS01 sp964345075":   ("Briarea opulenta",
                               "185 haems, the largest budget among the octahaem genomes"),
    "CAZMSD01 sp964568855":   ("Watatsumia marina",
                               "marine metagenome"),
    "G963663545 sp963663545": ("Urshanabia metopi",
                               "hospedeiro Metopus sp. F25B; Ursanabi, o "
                               "the ferryman who crosses the Waters of Death"),
    "BS150m-G50 sp964501185": ("Tiamatia contracta",
                               "smallest genome of the phylum, 2.87 Mb"),
    "BS150m-G50 sp964517435": ("Tiamatia apsu",
                               "arbitrario; so 'marine metagenome' no registro"),
}

# --- check against Table_S1 before writing -----------------------------
s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
if not os.path.exists(s1):
    sys.exit("ERROR: could not find Table_S1_genomes.tsv")
labels, phylum = [], {}
with open(s1) as f:
    for line in csv.DictReader(f, delimiter="\t"):
        g = (line.get("Genome") or "").strip()
        if g:
            labels.append(g)
            phylum[g] = (line.get("Phylum") or "").strip()

do_filo = [g for g in labels if phylum[g] == "Xiabingiota"]
sobra = [g for g in NAMES if g not in labels]
missing = [g for g in do_filo if g not in NAMES]

if sobra:
    print("\nERROR: these labels do not exist in Table_S1 (a typo?):")
    for g in sobra:
        print("   %s" % g)
    sys.exit(1)
if missing:
    print("\nWARNING: not yet named (these come out with the GTDB label):")
    for g in missing:
        print("   %s" % g)

# a repeated epithet within one genus would be an illegitimate name
vistos = {}
for g, (bino, _) in NAMES.items():
    if bino in vistos:
        sys.exit("ERROR: name repeated in %s and %s: %s" % (vistos[bino], g, bino))
    vistos[bino] = g
print("\n%d names, none repeated." % len(NAMES))

# --- grava -------------------------------------------------------------
destino = os.path.join(DATA_DIR, "nomes.tsv")
with open(destino, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["gtdb_label", "name", "basis"])
    for g in do_filo:                      # na ordem da Table_S1
        if g in NAMES:
            w.writerow([g, NAMES[g][0], NAMES[g][1]])
print("gravado: %s" % destino)

print("\n" + "=" * 78)
print("WHAT NOW APPEARS WITH A NAME")
print("  figure_metabolism.py         labels of the phylum's 11 rows")
print("  figure_multiheme.py          panel labels, in italics")
print("  supplementary_tables.py      the 'Proposed name' column of Table S1")
print("  figure_tree.py               nothing: it labels phyla, not tips")
print("\nThe 11 Delongbacteria rows keep the GTDB label, which is the")
print("right: the sister group is not being named in this paper.")
print("\nOrder of regeneration, because one feeds the next:")
print("  1. write_names.py            (this one)")
print("  2. environment_search.py     environment of origin in Table S1")
print("  3. supplementary_tables.py   all the tables")
print("  4. figura1_metabolismo.py")
print("  5. figura4_multiheme.py")
print("  6. figura5_distribuicao.py")
print("=== TERMINADO: escreve_nomes.py ===")
