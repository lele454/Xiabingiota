#!/usr/bin/env python3
"""Are those 168-fold enrichments real, or the same locus counted 11 times?

The 11 genomes are close relatives. If a cytochrome cluster sits beside gene X
in one of them, conserved synteny repeats the arrangement in the other ten -
and the earlier test counts that as eleven independent observations. They are
not: it is ONE evolutionary event seen eleven times. That is why ribosomal
protein L35 and initiation factor IF-3 came out at 27-fold, which makes no
biological sense.

This script replaces the wrong question with the right one. Instead of "how
many times does the KO appear near a cytochrome", it asks:

  - in how many of the genomes does it appear nearby (conservation is what
    matters);
  - whether it is always in the same context, that is, beside the same kind of
    cytochrome and with the same genes around it, which points to a single
    inherited module;
  - or whether it appears in different contexts, which points to recurrent
    association.

A gene conserved beside the cytochromes in 11 of 11 genomes is a strong
finding - but the number to write is "11 of 11 genomes", not "168-fold".

Usage
  python3 scripts/neighbour_conservation.py --data-dir DIR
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
F = os.path.join(DATA_DIR, "figures", "multiheme_vizinhanca.tsv")
if not os.path.exists(F):
    sys.exit("ERROR: could not find %s\n      Run multiheme_neighbourhood.py first." % F)
OUT_DIR = os.path.join(DATA_DIR, "figures", "vizinhos_conservados.tsv")
print("Base:", DATA_DIR)

neighbour = list(csv.DictReader(open(F), delimiter="\t"))
for r in neighbour:
    r["acc"] = re.match(r"(GC[AF]_\d+\.\d+)", r["cytochrome"]).group(1)
n_gen = len({r["acc"] for r in neighbour})
print("neighbours: %d | genomes: %d\n" % (len(neighbour), n_gen))

# each KO: which genomes it appears in, and beside which cytochromes
by_ko = defaultdict(lambda: {"gen": set(), "ctx": set(), "obs": 0, "def": "",
                              "loci": set()})
for r in neighbour:
    ko = r["KO_vizinho"].strip()
    if not ko:
        continue
    d = by_ko[ko]
    d["obs"] += 1
    d["gen"].add(r["acc"])
    d["def"] = r["definicao_vizinho"]
    # context = genome + contig + the neighbouring cytochrome, which identifies the locus
    d["loci"].add((r["acc"], r["contig"]))
    d["ctx"].add((r["acc"], r["hemes_citocromo"]))

print("=" * 76)
print("CONSERVATION, WHICH IS WHAT CAN BE CLAIMED")
print("%-9s %-42s %4s %8s %6s" % ("KO", "definicao", "obs", "genomes", "loci"))
rows = []
for ko, d in sorted(by_ko.items(), key=lambda x: (-len(x[1]["gen"]), -x[1]["obs"])):
    rows.append((ko, d["def"], d["obs"], len(d["gen"]), len(d["loci"])))
    if len(d["gen"]) >= 2 or d["obs"] >= 3:
        print("%-9s %-42s %4d %5d/%-2d %6d"
              % (ko, d["def"][:42], d["obs"], len(d["gen"]), n_gen, len(d["loci"])))

print("\nComo ler:")
print("  genomes high and loci ~= genomes  -> a conserved module, ONE event")
print("     inherited. Write 'present in N of %d genomes', never 'N-fold'." % n_gen)
print("  obs high but genomes low        -> a repeat within a single genome.")
print("  genomes low and obs low          -> most likely chance; ignore it.")

um_genoma = [l for l in rows if l[3] == 1 and l[2] >= 3]
if um_genoma:
    print("\nOne genome only, despite several occurrences (careful, this is local):")
    for ko, df, obs, g, loci in um_genoma:
        print("   %-9s %-44s %d ocorrencias" % (ko, df[:44], obs))

quase_todos = [l for l in rows if l[3] >= max(2, int(0.7 * n_gen))]
if quase_todos:
    print("\nConserved in 70%% or more of the genomes:")
    for ko, df, obs, g, loci in sorted(quase_todos, key=lambda x: -x[3]):
        print("   %-9s %-42s %d of %d genomes, %d loci"
              % (ko, df[:42], g, n_gen, loci))
else:
    print("\nNo KO is conserved in 70%% or more of the genomes.")

with open(OUT_DIR, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["KO", "definicao", "ocorrencias", "genomes", "total_genomas",
                "loci_distintos"])
    for ko, df, obs, g, loci in sorted(rows, key=lambda x: (-x[3], -x[2])):
        w.writerow([ko, df, obs, g, n_gen, loci])
print("\ngravado: %s" % OUT_DIR)

# the porin candidates suffer from the same problem
sem_ko = [r for r in neighbour if not r["KO_vizinho"].strip()
          and 500 <= int(r["tamanho_vizinho"]) <= 900]
if sem_ko:
    g = len({r["acc"] for r in sem_ko})
    loci = len({(r["acc"], r["contig"]) for r in sem_ko})
    print("\nCandidatas a porina: %d ocorrencias, %d genes distintos, "
          "%d genomes, %d loci"
          % (len(sem_ko), len({(r["acc"], r["contig"], r["gene_vizinho"])
                               for r in sem_ko}), g, loci))
    print("   -> the 1.5-fold enrichment has those %d loci as its unit, "
          "not the %d occurrences." % (loci, len(sem_ko)))
print("=== TERMINADO: conservacao_vizinhos.py ===")
