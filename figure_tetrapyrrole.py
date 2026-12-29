#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""The tetrapyrrole gap in Xiabingiota.

Draws the C5 route from glutamyl-tRNA to haem B, step by step, with each enzyme
marked by how many of the phylum's 11 genomes and how many of the sister
phylum's 11 carry it; beside it, the branches leaving uroporphyrinogen III
(siroheme, cobalamin, the alternative AhbABCD route) and a panel of what the
phylum DOES with haem: cytochrome c maturation, haem O synthase, uptake and
degradation.

Present = KOfam bitscore over profile threshold at or above 1.0, read from
16_heme/heme_genes.tsv. Siroheme and cobalamin come from the KEGG modules in
15_functional_profile/modules.tsv.

Figure text in English, PDF output, Type 42 fonts, no title and no overlaid
text - the caption goes in the body of the manuscript.

Usage
  python3 scripts/figure_tetrapyrrole.py --data-dir DIR
"""

import os, sys, glob

from common import data_dir

_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()


DATA_DIR = str(_DATA) if _DATA else ""

FIG_DIR = os.path.join(DATA_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)
OUT_DIR = os.path.join(FIG_DIR, "Figure_3.pdf")
TABLE_PATH = os.path.join(FIG_DIR, "Figure_3_data.tsv")


def find_first(*c):
    for p in c:
        h = sorted(glob.glob(p if os.path.isabs(p) else os.path.join(DATA_DIR, p)))
        if h:
            return h[0]
    return None


F_HEME = find_first("16_heme/heme_genes.tsv")
F_MOD = find_first("15_functional_profile/modules.tsv")
if not F_HEME:
    sys.exit("ERROR: could not find 16_heme/heme_genes.tsv. Run heme_pathways.py first.")
print("heme_genes.tsv:", F_HEME)
print("modules.tsv:   ", F_MOD if F_MOD else "*** could not find (sirohemo e cobalamina ficam vazios)")

try:
    import pandas as pd
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrow, Rectangle, FancyBboxPatch
except ImportError as e:
    sys.exit("ERROR: a package is missing (%s). Install it with:\n"
             "  pip3 install --user pandas matplotlib" % e.name)

PHYLUM_GENOMES = ["BS150m-G50 sp964501185", "BS150m-G50 sp964517435", "CAIWAD01 sp020726405",
       "CAIWAD01 sp030685015", "CAIWAD01 sp041675285", "CAIWAD01 sp903910645",
       "CAYFPS01 sp964345075", "CAZMSD01 sp964568855", "G963663545 sp963663545",
       "JACKCN01 sp020634015", "JAUIFJ01 sp030429345"]
SISTER_GENOMES = ["GCA-2742935 sp002742935", "JAFGUZ01 sp016938275", "SLFX01 sp007124045",
       "UBA12480 sp003477045", "UBA12480 sp029559475", "UBA12480 sp937873545",
       "UBA4055 sp002382735", "UBA4055 sp003252515", "UBA4055 sp036721445",
       "UBA4055 sp964648295", "WTAK01 sp016937995"]
N = len(PHYLUM_GENOMES)
STRONG = 1.0

heme = pd.read_csv(F_HEME, sep="\t")
falt = [c for c in PHYLUM_GENOMES + SISTER_GENOMES if c not in heme.columns]
if falt:
    sys.exit("ERROR: heme_genes.tsv lacks the columns: %s" % falt[:3])
heme[PHYLUM_GENOMES + SISTER_GENOMES] = heme[PHYLUM_GENOMES + SISTER_GENOMES].apply(pd.to_numeric, errors="coerce").fillna(0.0)

mod_i = None
if F_MOD:
    m = pd.read_csv(F_MOD, sep="\t")
    if all(c in m.columns for c in PHYLUM_GENOMES + SISTER_GENOMES):
        mod_i = m.set_index("module")


def count_ko(kos):
    """(n in the phylum, n in the sister) with a ratio >= STRONG in any of the given KOs."""
    sub = heme[heme.KO.isin(kos)]
    if sub.empty:
        return 0, 0, False
    p = sum(1 for g in PHYLUM_GENOMES if (sub[g] >= STRONG).any())
    s = sum(1 for g in SISTER_GENOMES if (sub[g] >= STRONG).any())
    return p, s, True


def count_group(name):
    sub = heme[heme.group.astype(str).str.lower().str.startswith(name.lower())]
    if sub.empty:
        # heme_pathways.py writes only genes with some hit, however weak; a group
        # absent from the table means no hit in any genome, that is, 0
        return 0, 0, True
    p = sum(1 for g in PHYLUM_GENOMES if (sub[g] >= STRONG).any())
    s = sum(1 for g in SISTER_GENOMES if (sub[g] >= STRONG).any())
    return p, s, True


def count_module(mcod):
    if mod_i is None or mcod not in mod_i.index:
        return None, None, False
    r = mod_i.loc[mcod]
    st = float(r["steps"])
    p = sum(1 for g in PHYLUM_GENOMES if float(r[g]) >= st)
    s = sum(1 for g in SISTER_GENOMES if float(r[g]) >= st)
    return p, s, True


# --------------------------------------------------------------------------
# The main chain: (metabolite, enzyme on the incoming arrow, KOs)
# --------------------------------------------------------------------------
CHAIN = [
    ("Glutamyl-tRNA", None, None),
    ("Glutamate-1-semialdehyde", "hemA", ["K02492"]),
    ("5-Aminolevulinate", "hemL", ["K01845"]),
    ("Porphobilinogen", "hemB", ["K01698"]),
    ("Hydroxymethylbilane", "hemC", ["K01749"]),
    ("Uroporphyrinogen III", "hemD", ["K01719"]),
    ("Coproporphyrinogen III", "hemE", ["K01599"]),
    ("Protoporphyrinogen IX", "hemN / hemF", ["K02495", "K00231"]),
    ("Protoporphyrin IX", "hemG / hemY", ["K00230", "K08973"]),
    ("Haem B", "hemH", ["K01772"]),
]
BRANCHES = [("Siroheme", "module M00846", ("mod", "M00846")),
         ("Cobalamin", "module M00122", ("mod", "M00122")),
         ("Haem B (AhbABCD)", "ahbABCD", ("grp", "Alternative heme"))]
USAGE = [("Cytochrome c maturation", ["K06196", "K02199", "K07399"]),
       ("Haem O synthase", ["K02257"]),
       ("Haem uptake and transport", ("grp", "Heme uptake")),
       ("Haem degradation", ["K07215"])]

rows = []
for met, enz, kos in CHAIN:
    if enz is None:
        continue
    p, s, ok = count_ko(kos)
    rows.append(("C5 route", enz, "+".join(kos), p, s, ok))
p0, s0, ok0 = count_ko(["K00643"])
rows.append(("Shemin route", "ALA synthase", "K00643", p0, s0, ok0))
for rot, _, (kind, cod) in BRANCHES:
    p, s, ok = count_module(cod) if kind == "mod" else count_group(cod)
    rows.append(("Branch", rot, cod, p, s, ok))
for rot, kk in USAGE:
    if isinstance(kk, tuple):
        p, s, ok = count_group(kk[1])
    else:
        p, s, ok = count_ko(kk)
    rows.append(("Utilization", rot, str(kk), p, s, ok))

print("\n=== COUNTS (genomes with a ratio >= %.1f) ===" % STRONG)
print("%-13s %-26s %-18s %6s %6s" % ("bloco", "step", "KO/module", "phylum", "sister"))
for b, nm, k, p, s, ok in rows:
    print("%-13s %-26s %-18s %6s %6s%s"
          % (b, nm[:26], k[:18], "-" if p is None else p, "-" if s is None else s,
             "" if ok else "   (no data)"))
pd.DataFrame(rows, columns=["block", "step", "ko_or_module",
                              "Xiabingiota_n", "Delongbacteria_n", "tested"]
             ).to_csv(TABLE_PATH, sep="\t", index=False)

# --------------------------------------------------------------------------
# Desenho
# --------------------------------------------------------------------------
matplotlib.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 7, "axes.linewidth": 0.5,
    "savefig.bbox": "standard", "savefig.dpi": 400})   # pagina exata de 183 mm

WIDTH_MM, HEIGHT_MM = 183.0, 128.0
fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 183)
ax.set_ylim(0, 128)
ax.axis("off")

cmap = plt.get_cmap("YlGnBu")
GREY = "#9A9A9A"


def cor(n):
    if n is None:
        return "#F2F2F2"
    if n == 0:
        return "white"
    return cmap(0.22 + 0.78 * (n / float(N)))


def cell(x, y, w, h, n, ax=ax):
    """Half a box, with the count inside."""
    ax.add_patch(Rectangle((x, y), w, h, facecolor=cor(n),
                           edgecolor="#555555", lw=0.4, zorder=3))
    txt = "-" if n is None else str(n)
    claro = (n is not None and n > N * 0.55)
    ax.text(x + w / 2.0, y + h / 2.0, txt, ha="center", va="center",
            fontsize=5.8, color="white" if claro else "#222222", zorder=4)


def caixa_enzima(xc, yc, label, p, s, width=27.0, alt=6.4):
    """The enzyme's name plus two cells (phylum | sister)."""
    ax.text(xc - width / 2.0 - 1.4, yc, label, ha="right", va="center",
            fontsize=6.2, style="italic")
    cell(xc - width / 2.0, yc - alt / 2.0, width / 2.0, alt, p)
    cell(xc, yc - alt / 2.0, width / 2.0, alt, s)


# --- the main chain, top to bottom ---
X_MET = 56.0          # metabolitos, alinhados a direita
X_ENZ = 92.0          # centre of the enzyme boxes
Y0, PASSO = 118.0, 10.6

ys = [Y0 - i * PASSO for i in range(len(CHAIN))]
for i, (met, enz, kos) in enumerate(CHAIN):
    y = ys[i]
    strong = met in ("Haem B",)
    ax.text(X_MET, y, met, ha="right", va="center", fontsize=6.6,
            fontweight="bold" if strong else "normal")
    if i + 1 < len(CHAIN):
        ax.annotate("", xy=(X_MET + 4.0, ys[i + 1] + 2.4),
                    xytext=(X_MET + 4.0, y - 2.4),
                    arrowprops=dict(arrowstyle="-|>", lw=0.7, color="#444444",
                                    mutation_scale=7))
    if enz is not None:
        p, s, _ = count_ko(kos)
        caixa_enzima(X_ENZ, y, enz, p, s)

# the Shemin route entering at ALA
y_ala = ys[2]
y_shem = y_ala + PASSO * 0.50
ax.text(6.0, y_shem, "Glycine + succinyl-CoA", ha="left", va="center",
        fontsize=6.2, color="#666666")
ax.annotate("", xy=(X_MET - 2.0, y_ala + 1.6), xytext=(40.0, y_shem),
            arrowprops=dict(arrowstyle="-|>", lw=0.7, color="#999999",
                            mutation_scale=7, connectionstyle="arc3,rad=-0.25"))
caixa_enzima(142.0, y_shem, "ALA synthase", p0, s0, width=20.0)

# --- right-hand column: branches and use ---
XR, XC = 120.0, 163.0            # texto e primeira celula
y_uro = ys[5]

ax.plot([XR, 176.0], [91.0, 91.0], color="#444444", lw=1.0, solid_capstyle="butt")
ax.text(XR, 92.5, "Branches from uroporphyrinogen III", ha="left", va="bottom",
        fontsize=6.3, fontweight="bold", color="#444444")
for j, (rot, gene, (kind, cod)) in enumerate(BRANCHES):
    yb = 83.5 - j * 8.0
    p, s, _ = (count_module(cod) if kind == "mod" else count_group(cod))
    ax.text(XR, yb, rot, ha="left", va="center", fontsize=6.2, color="#444444")
    cell(XC, yb - 2.8, 6.0, 5.6, p)
    cell(XC + 6.0, yb - 2.8, 6.0, 5.6, s)

yp = 51.0
ax.plot([XR, 176.0], [yp + 7.5, yp + 7.5], color="#762A83", lw=1.1,
        solid_capstyle="butt")
ax.text(XR, yp + 9.0, "What the phylum does with haem", ha="left", va="bottom",
        fontsize=6.3, fontweight="bold", color="#762A83")
for j, (rot, kk) in enumerate(USAGE):
    yb = yp - j * 8.0
    p, s, _ = (count_group(kk[1]) if isinstance(kk, tuple) else count_ko(kk))
    ax.text(XR, yb, rot, ha="left", va="center", fontsize=6.2)
    cell(XC, yb - 2.8, 6.0, 5.6, p)
    cell(XC + 6.0, yb - 2.8, 6.0, 5.6, s)

# --- key ---
xk, yk = 6.0, 9.0
ax.text(xk, yk + 5.6, "Genomes with the gene (of %d per phylum)" % N,
        ha="left", va="bottom", fontsize=5.8)
for t, q in enumerate((0, 3, 6, 9, 11)):
    cell(xk + t * 7.4, yk, 7.0, 5.4, q)
ax.text(xk + 5 * 7.4 + 2.0, yk + 2.7, "left: Xiabingiota   right: Delongbacteria",
        ha="left", va="center", fontsize=5.6, color="#555555")

# Shows: Figure 3: schematic of the C5 tetrapyrrole route from glutamyl-tRNA to
#        haem B, with each enzyme marked by how many of the 11 Xiabingiota and
#        11 Delongbacteria genomes carry it, plus the branches off
#        uroporphyrinogen III and a panel of haem utilization. See the printed
#        table for the counts.
# Methods:
# 1. A gene counts as present in a genome when its KOfam bitscore reaches that
#    profile's own threshold (ratio >= 1.0), read from 16_heme/heme_genes.tsv.
# 2. A step served by more than one gene (hemN/hemF, hemG/hemY, cytochrome c
#    maturation, haem uptake) counts as present when any of its genes does.
# 3. Siroheme and cobalamin are KEGG modules from modules.tsv and count as
#    present only when every step of the module is there.
# 4. Haem uptake pools the 14 transporter genes KEGG lists for haem.
# 5. Each box is split: left half the 11 Xiabingiota genomes, right half the 11
#    Delongbacteria genomes; the number inside is the count, 0 shown white.
fig.savefig(OUT_DIR)
plt.close(fig)

print("\nFigura: %s" % OUT_DIR)
print("Table: %s" % TABLE_PATH)
core = [l for l in rows if l[1] in ("hemB", "hemC", "hemD")]
if core and all(l[3] == 0 for l in core):
    print("Tetrapyrrole core (hemB, hemC, hemD): 0 of the phylum's %d genomes." % N)
print("=== TERMINADO: figura3_tetrapirrol.py ===")
