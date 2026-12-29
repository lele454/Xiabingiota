#!/usr/bin/env python3
"""Do the 35 porin candidates look like beta barrels, and which neighbours are
really enriched?

The previous step found an excess of large unannotated proteins beside the
cytochrome genes (1.4 to 1.5 fold, p = 0.003, surviving the paired control).
But "large and without a KO" is not a porin. This script runs the two
calculations that were missing:

  1. BETA-BARREL SIGNATURE. Outer-membrane porins of Gram-negative bacteria
     almost always end in an aromatic residue (the beta signal, usually Phe)
     and show the alternating hydrophobicity of an amphipathic beta strand.
     The script measures both in the candidates and compares them against TWO
     reference sets from the same genomes: the porins that are already
     annotated (BamA, LptD) as a positive control, and the whole proteome as
     background. No structure is predicted here; what is measured is whether
     the candidates resemble one set or the other.

  2. ENRICHMENT OF EACH NEIGHBOUR. A table of neighbouring KOs says nothing
     without each KO's frequency in the genome. Here every KO comes out with
     its observed count, its expected count and the ratio, which separates
     genuine association from mere abundance.

Inputs
  15_functional_profile/annotation_CAIWAD01.tsv, 03_proteins/*.faa

Outputs
  supplementary/barrel_signature.tsv, supplementary/neighbour_enrichment.tsv

Usage
  python3 scripts/barrel_and_neighbours.py --data-dir DIR
"""
import csv, glob, os, re, sys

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
F_VIZ = os.path.join(DATA_DIR, "figures", "multiheme_vizinhanca.tsv")
if not os.path.exists(F_VIZ):
    sys.exit("ERROR: could not find %s\n      Run multiheme_neighbourhood.py first."
             % F_VIZ)
OUT_DIR = os.path.join(DATA_DIR, "figures", "candidatas_porina.tsv")

# Kyte-Doolittle
KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
      "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
      "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}
OMP_POSITIONS = (r"\bbama\b|\blptd\b|outer membrane protein assembly|"
           r"insertion porin|lps[- ]assembly|lps assembly|"
           r"organic solvent tolerance|outer membrane protein insertion")


def ler_faa(path):
    out, h, buf = [], None, []
    with open(path, errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                if h is not None:
                    out.append((h, "".join(buf)))
                h, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip().replace("*", "").replace(" ", ""))
    if h is not None:
        out.append((h, "".join(buf)))
    return out


def beta_signal(s):
    """0 to 3: ends in an aromatic, plus how many of -3/-5/-7 are hydrophobic."""
    if len(s) < 12:
        return 0
    n = 1 if s[-1] in "FWY" else 0
    for k in (3, 5, 7):
        if KD.get(s[-k], -9) > 0:
            n += 1
    return n


def anfipatico(s, jan=10):
    """Fraction of windows with alternating hydrophobicity, as in a barrel beta
    strand: one face to the lipid, the other to the pore."""
    if len(s) < jan + 2:
        return 0.0
    good = tot = 0
    for i in range(0, len(s) - jan, 3):
        w = s[i:i + jan]
        pairs = sum(KD.get(c, 0) for c in w[0::2]) / (jan / 2.0)
        impares = sum(KD.get(c, 0) for c in w[1::2]) / (jan / 2.0)
        tot += 1
        if abs(pairs - impares) > 2.0:
            good += 1
    return good / float(max(1, tot))


def anotacao():
    out = {}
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
                if len(c) > ip and c[ip].strip():
                    out[c[ip].strip()] = (
                        c[ik].strip() if ik is not None and len(c) > ik else "",
                        c[idf].strip() if idf is not None and len(c) > idf else "")
    return out


def proteomas():
    out = {}
    for root, dirs, arqs in os.walk(DATA_DIR):
        dirs[:] = [d for d in dirs if not d.startswith(".")
                   and d not in ("gunc_db", "genomad_db", "dbcan_db")]
        for a in arqs:
            m = re.match(r"(GC[AF]_\d+\.\d+)\.faa$", a)
            if m and ("03_proteins" in root or m.group(1) not in out):
                out[m.group(1)] = os.path.join(root, a)
    return out


neighbour = list(csv.DictReader(open(F_VIZ), delimiter="\t"))
anot, protein = anotacao(), proteomas()
genomes = sorted({re.match(r"(GC[AF]_\d+\.\d+)", r["cytochrome"]).group(1)
                  for r in neighbour})
print("genomes: %d | neighbours in the table: %d" % (len(genomes), len(neighbour)))

# ----------------------------------------------- the candidates, deduplicated
candidates = {}
for r in neighbour:
    acc = re.match(r"(GC[AF]_\d+\.\d+)", r["cytochrome"]).group(1)
    if r["KO_vizinho"].strip():
        continue
    L = int(r["tamanho_vizinho"])
    if 500 <= L <= 900:
        candidates[(acc, r["contig"], int(r["gene_vizinho"]))] = r["cytochrome"]
print("candidatas distintas: %d" % len(candidates))

seqs, controle, deep = {}, [], []
for acc in genomes:
    faa = protein.get(acc)
    if not faa:
        continue
    for i, (h, s) in enumerate(ler_faa(faa)):
        contig, _, gene = h.rpartition("_")
        g = int(gene) if gene.isdigit() else -1
        ko, df = anot.get("%s__%d" % (acc, i), ("", ""))
        if (acc, contig, g) in candidates:
            seqs[(acc, contig, g)] = (h, s)
        if df and re.search(OMP_POSITIONS, df, re.I):
            controle.append((acc, h, s, df))
        if 500 <= len(s) <= 900:
            deep.append(s)

def resume(items, name):
    if not items:
        print("   %-28s (none)" % name)
        return None
    bs = [beta_signal(s) for s in items]
    am = [anfipatico(s) for s in items]
    arom = sum(1 for s in items if s and s[-1] in "FWY") / float(len(items))
    print("   %-28s n=%-4d  aromatico no fim: %4.0f%%  beta-signal medio: %.2f"
          "  anfipatico: %.2f"
          % (name, len(items), 100 * arom, sum(bs) / len(bs), sum(am) / len(am)))
    return (arom, sum(bs) / len(bs), sum(am) / len(am))

print("\n" + "=" * 74)
print("1. AS CANDIDATAS PARECEM BARRIL BETA?")
c = resume([s for _, s in seqs.values()], "candidatas a porina")
p = resume([s for _, _, s, _ in controle], "porinas conhecidas (BamA/LptD)")
f = resume(deep, "background: all 500-900 aa")
if c and p and f:
    print("\n   reading: if the candidates sit near the positive control and")
    print("   far from the background, there is a barrel; if they sit at it, there is none.")
    for i, name in ((0, "aromatico no fim"), (1, "beta-signal"), (2, "anfipatico")):
        d_pos, d_fun = abs(c[i] - p[i]), abs(c[i] - f[i])
        print("   %-18s candidatas %5.2f | porinas %5.2f | fundo %5.2f  -> %s"
              % (name, c[i], p[i], f[i],
                 "closer to the porins" if d_pos < d_fun else "closer to the background"))

with open(OUT_DIR, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["acesso", "contig", "gene", "cabecalho", "size",
                "beta_signal", "anfipatico", "termina_em", "citocromo_vizinho"])
    for (acc, contig, g), (h, s) in sorted(seqs.items()):
        w.writerow([acc, contig, g, h, len(s), beta_signal(s),
                    "%.2f" % anfipatico(s), s[-1] if s else "",
                    candidates[(acc, contig, g)]])
print("\ngravado: %s" % OUT_DIR)

# --------------------------------------- 2. enrichment of each neighbour
print("\n" + "=" * 74)
print("2. EACH NEIGHBOURING KO, AGAINST ITS OWN FREQUENCY IN THE GENOME")
tot_prot = 0
freq = {}
for acc in genomes:
    faa = protein.get(acc)
    if not faa:
        continue
    for i, _ in enumerate(ler_faa(faa)):
        tot_prot += 1
        ko = anot.get("%s__%d" % (acc, i), ("", ""))[0]
        if ko:
            freq[ko] = freq.get(ko, 0) + 1
obs = {}
for r in neighbour:
    ko = r["KO_vizinho"].strip()
    if ko:
        obs[ko] = obs.get(ko, 0) + 1
n_slots = len(neighbour)
print("neighbourhood positions: %d | proteins in the genomes: %d\n" % (n_slots, tot_prot))
print("%-9s %-46s %4s %8s %7s" % ("KO", "definicao", "obs", "esperado", "ratio"))
defs = {}
for r in neighbour:
    if r["KO_vizinho"].strip():
        defs[r["KO_vizinho"].strip()] = r["definicao_vizinho"]
rows = []
for ko, n in obs.items():
    esp = n_slots * freq.get(ko, 0) / float(max(1, tot_prot))
    rows.append((n / esp if esp > 0 else float("inf"), n, esp, ko))
for ratio, n, esp, ko in sorted(rows, reverse=True)[:18]:
    if n < 3:
        continue
    print("%-9s %-46s %4d %8.1f %6.1fx" % (ko, defs.get(ko, "")[:46], n, esp, ratio))
print("\n(a high ratio with obs>=3 is what is worth looking at; a ratio near 1 is just"
      " um gene comum)")
print("=== TERMINADO: barril_e_vizinhos.py ===")
