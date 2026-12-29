#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""The multi-haem cytochrome repertoire of Xiabingiota.

  (a) every protein with 4 or more CXXCH motifs, one per point, by genome
  (b) the conserved multi-haem cluster, aligned across the genomes
  (c) the two architectures of nitrite reduction: NrfHA, and the octahaem
      slotted between NrfB and NrfH in the one genome that carries both systems

Gene adjacency comes from prodigal's numbering, which is sequential along the
genome and sits in the protein's own name (GCA_020634015.1__1492). Consecutive
numbers are neighbouring genes unless they cross a contig boundary; what rules
out coincidence is the haem signature repeating in the same order across
several genomes.

Figure text in English, PDF output, Type 42 fonts, no title and no overlaid
text.

Usage
  python3 scripts/figure_multiheme.py --data-dir DIR
"""

import os, sys, re, glob

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []
DATA_DIR = next((b for b in DATA_DIR_CANDIDATES
             if os.path.isdir(os.path.join(b, "15_functional_profile"))), None)
if DATA_DIR is None:
    DATA_DIR = next((b for b in DATA_DIR_CANDIDATES if os.path.isdir(b)), None)
if DATA_DIR is None:
    sys.exit("ERROR: data directory not found.\n      Looked in:\n        "
             + "\n        ".join(DATA_DIR_CANDIDATES) +
             "\n      Or pass the data directory as an argument.")
print("Base:", DATA_DIR)

FIG_DIR = os.path.join(DATA_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)
SUPP_DIR = os.path.join(DATA_DIR, "supplementary")
os.makedirs(SUPP_DIR, exist_ok=True)
OUT_DIR = os.path.join(FIG_DIR, "Figure_3.pdf")
TABLE_PATH = os.path.join(SUPP_DIR, "Figure_3_clusters.tsv")

F_MH = sorted(glob.glob(os.path.join(DATA_DIR, "15_functional_profile/multiheme_*.tsv")))
# only the files that ARE the protein table. A blacklist of names does not
# will do: any new multiheme_*.tsv in the directory (contigs, clusters, whatever)
# would enter here and duplicate the proteins. So the rule goes by content.
def _e_tabela_de_proteinas(path):
    try:
        with open(path) as f:
            header = [c.strip().lower() for c in f.readline().split("\t")]
    except OSError:
        return False
    tem = lambda *n: any(c in header for c in n)
    return (tem("protein", "id") and tem("cxxch", "hemes", "haems")
            and not tem("contig") and not tem("neighbour"))


F_MH = [p for p in F_MH if _e_tabela_de_proteinas(p)]
if not F_MH:
    sys.exit("ERROR: could not find 15_functional_profile/multiheme_*.tsv")
print("multiheme:", ", ".join(os.path.basename(p) for p in F_MH))

try:
    import pandas as pd
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    from matplotlib.lines import Line2D
except ImportError as e:
    sys.exit("ERROR: falta um pacote (%s). pip3 install --user pandas matplotlib" % e.name)

PHYLUM_GENOMES = ["BS150m-G50 sp964501185", "BS150m-G50 sp964517435", "CAIWAD01 sp020726405",
       "CAIWAD01 sp030685015", "CAIWAD01 sp041675285", "CAIWAD01 sp903910645",
       "CAYFPS01 sp964345075", "CAZMSD01 sp964568855", "G963663545 sp963663545",
       "JACKCN01 sp020634015", "JAUIFJ01 sp030429345"]

# Species names for the row labels: nomes.tsv in the data directory, two
# columns (GTDB label, proposed name). Without it, the GTDB label is used.
def load_names(base):
    for p in (os.path.join(base, "nomes.tsv"),
              os.path.join(base, "supplementary", "nomes.tsv")):
        if os.path.exists(p):
            d = pd.read_csv(p, sep="\t")
            if d.shape[1] >= 2:
                m = {str(a).strip(): str(b).strip()
                     for a, b in d.iloc[:, :2].itertuples(index=False)
                     if str(b).strip() and str(b).strip().lower() != "nan"}
                print("nomes.tsv: %d species named" % len(m))
                return m
    print("nomes.tsv: not found; using the GTDB labels")
    return {}


mh = pd.concat([pd.read_csv(p, sep="\t") for p in F_MH], ignore_index=True)
# a safety net: if the same protein comes twice, the counts double and
# synteny invents neighbours. Better to warn loudly than to draw it wrong.
if "protein" in mh.columns:
    n0 = len(mh)
    mh = mh.drop_duplicates(subset=["protein"])
    if len(mh) < n0:
        print("WARNING: %d proteins repeated across %s; kept %d distinct ones."
              % (n0 - len(mh), ", ".join(os.path.basename(x) for x in F_MH),
                 len(mh)))
mh = mh[mh.species.isin(PHYLUM_GENOMES)].copy()
mh["num"] = mh.protein.str.extract(r"__(\d+)$").astype(float)
mh = mh.dropna(subset=["num"])
mh["num"] = mh["num"].astype(int)
mh["KO"] = mh.KO.where(mh.KO.notna(), "")
NAMES = load_names(DATA_DIR)


def rot(g):
    return NAMES.get(g, g)


def italiza(ticks, genomes):
    """Italicise only the labels that are species names."""
    for t, g in zip(ticks, genomes):
        t.set_style("italic" if g in NAMES else "normal")


print("Proteins: %d in %d genomes" % (len(mh), mh.species.nunique()))
if mh["num"].isna().any() or len(mh) == 0:
    sys.exit("ERROR: could not read the gene number from the protein names.")

# --------------------------------------------------------------------------
# Colours by KO
# --------------------------------------------------------------------------
COLOUR = {"K03385": "#B2182B",   # NrfA
       "K15876": "#E08214",   # NrfH
       "K04013": "#762A83",   # NrfB
       "K10535": "#1B7837",   # octaheme
       "K00127": "#2166AC",   # formato desidrogenase gama
       "": "#A6A6A6"}
NAME = {"K03385": "NrfA", "K15876": "NrfH", "K04013": "NrfB",
        "K10535": "octahaem cytochrome", "K00127": "formate dehydrogenase $\\gamma$",
        "": "no KEGG orthologue"}


def cor(ko):
    return COLOUR.get(ko, "#A6A6A6")


# --------------------------------------------------------------------------
# Clusters: runs of consecutive numbers with a slack of 3
# --------------------------------------------------------------------------
def agrupa(sub, folga=3, minimum=3):
    sub = sub.sort_values("num")
    block, out = [], []
    for _, r in sub.iterrows():
        if block and r.as_float - block[-1]["num"] > folga:
            if len(block) >= minimum:
                out.append(pd.DataFrame(block))
            block = []
        block.append(r)
    if len(block) >= minimum:
        out.append(pd.DataFrame(block))
    return out


clusters = {g: agrupa(sub) for g, sub in mh.groupby("species")}

# the conserved cluster: it holds an NrfB (or a 15+ haem protein) and the Fdh gamma
conserv = {}
for g, cl in clusters.items():
    for c in cl:
        tem_nrfb = (c.KO == "K04013").any() or (c.CXXCH >= 15).any()
        tem_fdh = (c.KO == "K00127").any()
        if tem_nrfb and tem_fdh:
            conserv[g] = c
            break
print("Conserved cluster found in %d of %d genomes" % (len(conserv), len(PHYLUM_GENOMES)))

rows = []
for g, c in conserv.items():
    for _, r in c.iterrows():
        rows.append({"species": g, "gene_number": r.as_float, "protein": r.protein,
                       "CXXCH": r.CXXCH, "length_aa": r.length, "KO": r.KO,
                       "definition": r.definition if isinstance(r.definition, str) else ""})
if rows:
    pd.DataFrame(rows).to_csv(TABLE_PATH, sep="\t", index=False)

# --------------------------------------------------------------------------
# Desenho
# --------------------------------------------------------------------------
matplotlib.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 7, "axes.linewidth": 0.5, "xtick.direction": "out",
    "ytick.direction": "out", "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2.0, "ytick.major.size": 2.0,
    "xtick.labelsize": 6, "ytick.labelsize": 6,
    "savefig.bbox": "standard", "savefig.dpi": 400})

WIDTH_MM, HEIGHT_MM = 183.0, 196.0
fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4))
gs = fig.add_gridspec(3, 1, height_ratios=[1.00, 1.22, 0.62],
                      left=0.225, right=0.985, top=0.975, bottom=0.055, hspace=0.42)

# --- (a) haems per protein, per genome ---
axa = fig.add_subplot(gs[0, 0])
rng = np.random.RandomState(0)
for i, g in enumerate(PHYLUM_GENOMES):
    sub = mh[mh.species == g]
    if sub.empty:
        continue
    y = i + rng.uniform(-0.22, 0.22, len(sub))
    for (_, r), yy in zip(sub.iterrows(), y):
        complete = str(r.export_signal).strip().lower() == "yes"
        axa.plot(r.CXXCH, yy, "o", ms=3.4, mew=0.5,
                 mfc=cor(r.KO) if complete else "none", mec=cor(r.KO), zorder=3)
axa.set_yticks(range(len(PHYLUM_GENOMES)))
axa.set_yticklabels(["%s  (%d)" % (rot(g), (mh.species == g).sum()) for g in PHYLUM_GENOMES],
                    fontsize=6)
italiza(axa.get_yticklabels(), PHYLUM_GENOMES)
axa.tick_params(axis="y", length=0)
axa.set_ylim(len(PHYLUM_GENOMES) - 0.5, -0.5)
axa.set_xlim(2, 43)
axa.set_xlabel("CXXCH haem-binding motifs per protein", fontsize=7)
for s in ("top", "right"):
    axa.spines[s].set_visible(False)
axa.text(-0.165, 1.02, "a)", transform=axa.transAxes, fontsize=9,
         fontweight="bold", va="bottom")

key = [Line2D([], [], marker="o", ls="", ms=3.4, mfc=COLOUR[k], mec=COLOUR[k],
                label=NAME[k]) for k in ("K03385", "K15876", "K04013", "K10535",
                                         "K00127", "")]
key += [Line2D([], [], marker="o", ls="", ms=3.4, mfc="none", mec="#555555",
                 label="no signal peptide")]
axa.legend(handles=key, loc="upper center", bbox_to_anchor=(0.5, -0.155),
           frameon=False, fontsize=5.8, ncol=4, handletextpad=0.3,
           columnspacing=1.2, labelspacing=0.3)

# --- (b) agrupamento conservado, alinhado ---
axb = fig.add_subplot(gs[1, 0])
ordem_b = [g for g in PHYLUM_GENOMES if g in conserv]
SCALE = 1.0 / 1400.0          # aa -> unidades de gene


def desenha_bloco(ax, c, y, anc_num, inverter, rotulo_hemes=True):
    for _, r in c.iterrows():
        d = (r.as_float - anc_num) * (-1 if inverter else 1)
        w = max(r.length * SCALE, 0.22)
        ax.add_patch(Rectangle((d - w / 2.0, y - 0.30), w, 0.60,
                               facecolor=cor(r.KO), edgecolor="#333333",
                               lw=0.4, zorder=3))
        if rotulo_hemes:
            ax.text(d, y, str(int(r.CXXCH)), ha="center", va="center",
                    fontsize=5.2, color="white" if r.CXXCH >= 9 else "#222222",
                    zorder=4)


for i, g in enumerate(ordem_b):
    c = conserv[g]
    anc = c[c.KO == "K04013"]
    if anc.empty:
        anc = c[c.CXXCH == c.CXXCH.max()]
    anc_num = int(anc.iloc[0]["num"])
    fdh = c[c.KO == "K00127"]
    inverter = bool(not fdh.empty and int(fdh.iloc[0]["num"]) < anc_num)
    lo = min((r.as_float - anc_num) * (-1 if inverter else 1) for _, r in c.iterrows())
    hi = max((r.as_float - anc_num) * (-1 if inverter else 1) for _, r in c.iterrows())
    axb.plot([lo - 0.5, hi + 0.5], [i, i], color="#BBBBBB", lw=0.6, zorder=1)
    desenha_bloco(axb, c, i, anc_num, inverter)
    if inverter:
        axb.text(lo - 0.8, i, "reversed", fontsize=5.0, color="#888888",
                 va="center", ha="right")
axb.set_yticks(range(len(ordem_b)))
axb.set_yticklabels([rot(g) for g in ordem_b], fontsize=6)
italiza(axb.get_yticklabels(), ordem_b)
axb.tick_params(axis="y", length=0)
axb.set_ylim(len(ordem_b) - 0.5, -0.5)
axb.set_xlim(-6.2, 9.8)
axb.set_xlabel("gene position relative to the NrfB-like cytochrome", fontsize=7)
axb.set_xticks(range(-6, 10, 2))
for s in ("top", "right", "left"):
    axb.spines[s].set_visible(False)
axb.text(-0.165, 1.02, "b)", transform=axb.transAxes, fontsize=9,
         fontweight="bold", va="bottom")

# --- (c) as duas arquiteturas de nitrito ---
axc = fig.add_subplot(gs[2, 0])
nrf = []
for g, sub in mh.groupby("species"):
    a = sub[sub.KO == "K03385"]
    o = sub[sub.KO == "K10535"]
    if not a.empty:
        neighbour = sub[(abs(sub.as_float - int(a.iloc[0]["num"])) <= 2)]
        nrf.append((g, "NrfHA", neighbour, int(a.iloc[0]["num"])))
    elif not o.empty:
        n = int(o.iloc[0]["num"])
        neighbour = sub[(abs(sub.as_float - n) <= 2)]
        nrf.append((g, "octahaem", neighbour, n))
# the genome with both enters once only, through the slotted octahaem
dois = [g for g, sub in mh.groupby("species")
        if (sub.KO == "K03385").any() and (sub.KO == "K10535").any()]
for g in dois:
    sub = mh[mh.species == g]
    n = int(sub[sub.KO == "K10535"].iloc[0]["num"])
    nrf = [x for x in nrf if x[0] != g]
    nrf.append((g, "NrfB-octahaem-NrfH", sub[abs(sub.as_float - n) <= 2], n))
nrf.sort(key=lambda x: (x[1], x[0]))

for i, (g, kind, neighbour, anc) in enumerate(nrf):
    axc.plot([-2.6, 2.6], [i, i], color="#BBBBBB", lw=0.6, zorder=1)
    desenha_bloco(axc, neighbour, i, anc, False)
    axc.text(3.0, i, rot(g), fontsize=5.5, va="center",
             style="italic" if g in NAMES else "normal")
    axc.text(8.4, i, kind, fontsize=5.5, va="center")
axc.set_yticks([])
axc.set_ylim(len(nrf) - 0.5, -0.5)
axc.set_xlim(-3.0, 13.0)
axc.set_xticks(range(-2, 3))
axc.set_xlabel("gene position relative to the terminal reductase", fontsize=7)
for s in ("top", "right", "left"):
    axc.spines[s].set_visible(False)
axc.text(-0.165, 1.02, "c)", transform=axc.transAxes, fontsize=9,
         fontweight="bold", va="bottom")

# Shows: Figure 4: haem content and gene arrangement of the multihaem cytochromes
#        of Xiabingiota. (a) one point per protein, CXXCH motifs across, genomes
#        down, filled where a signal peptide was predicted. (b) the conserved
#        cluster aligned on the NrfB-like cytochrome. (c) NrfHA against the
#        octahaem arrangement. See the printed summary for the counts.
# Methods:
# 1. Proteins are those of multiheme_*.tsv: predicted proteins carrying four or
#    more CXXCH haem-binding motifs, with the signal peptide and KEGG orthologue
#    assigned by the functional profile.
# 2. Gene neighbourhood comes from the prodigal gene number held in each protein
#    name, which runs in order along the genome. Genes whose numbers differ by at
#    most three are treated as one cluster; numbers that cross a contig boundary
#    would be joined wrongly, which the repeated haem-count signature argues
#    against.
# 3. In b each row is anchored on the NrfB-like cytochrome, or on the protein
#    with the most haems where no NrfB was annotated, and rows are mirrored so
#    that the formate dehydrogenase gamma subunit always lies on the same side.
# 4. Box width is the protein length; the number inside is the count of CXXCH
#    motifs. Colour gives the KEGG orthologue.
fig.savefig(OUT_DIR)
plt.close(fig)

# --------------------------------------------------------------------------
print("\n=== SUMMARY ===")
print("Proteins per genome (4+ haems), and the largest count:")
for g in PHYLUM_GENOMES:
    sub = mh[mh.species == g]
    if sub.empty:
        print("  %-24s no data" % g)
        continue
    kos = sorted(set(k for k in sub.KO if k))
    print("  %-24s n=%2d  largest=%2d  KOs: %s"
          % (g, len(sub), sub.CXXCH.max(), ", ".join(kos) if kos else "-"))
print("\nCluster conserved in %d genomes; panel b shows %d rows."
      % (len(conserv), len(ordem_b)))
print("Arquiteturas de reducao de nitrito no painel c:")
for g, kind, neighbour, _ in nrf:
    print("  %-24s %s" % (g, kind))
print("\nFigura: %s" % OUT_DIR)
if rows:
    print("Cluster table: %s" % TABLE_PATH)
print("=== TERMINADO: figura4_multiheme.py ===")
