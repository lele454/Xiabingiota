#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Global distribution of Xiabingiota across Sandpiper's public metagenomes.

  (a) where it was detected: latitude and longitude of each metagenome,
      coloured by relative abundance
  (b) relative abundance by environment type, with the number of studies and of
      metagenomes behind each

The environment does NOT come from a Sandpiper column: it is classified here
from the study title, by the keywords in the ENVIRONMENTS table below, which
you can edit. The script prints how many were left unclassified and writes each
sample's classification to Figure_5_samples.tsv, for checking.

Figure text in English, PDF output, Type 42 fonts.

This figure is not in the paper. It is the only script that needs cartopy.

Usage
  python3 scripts/figure_geography.py --data-dir DIR
"""

import os, sys, glob, re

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
    sys.exit("ERROR: data directory not found.\n      Looked in:\n        "
             + "\n        ".join(DATA_DIR_CANDIDATES))
print("Base:", DATA_DIR)

FIG_DIR = os.path.join(DATA_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)
SUPP_DIR = os.path.join(DATA_DIR, "supplementary")
os.makedirs(SUPP_DIR, exist_ok=True)
OUT_DIR = os.path.join(FIG_DIR, "Figure_5.pdf")
SAMPLES = os.path.join(SUPP_DIR, "Figure_5_samples.tsv")


def find_first(*c):
    for p in c:
        h = sorted(glob.glob(p if os.path.isabs(p) else os.path.join(DATA_DIR, p)))
        if h:
            return h[0]
    return None


F_SAND = find_first("07_niche/sandpiper_*.csv", "*/sandpiper_*.csv", "sandpiper_*.csv",
              os.path.expanduser("~/Downloads/sandpiper_*.csv"))
if F_SAND is None:
    sys.exit("ERROR: could not find o csv do Sandpiper (07_niche/sandpiper_*.csv).")
print("Sandpiper:", F_SAND)

try:
    import pandas as pd
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
except ImportError as e:
    sys.exit("ERROR: falta um pacote (%s). pip3 install --user pandas matplotlib" % e.name)

COVERAGE = 1.0        # same cutoff as Table S6

# --------------------------------------------------------------------------
# Environment classification from the study title. Order matters: the first
# the first category to match wins, so the specific comes before the general.
# --------------------------------------------------------------------------
ENVIRONMENTS = [
    ("Engineered", r"wastewater|waste water|sewage|sludge|bioreactor|digest|"
                   r"treatment plant|wwtp|landfill|leachate|aquaculture|biofloc|"
                   r"activated|anammox|compost|biofilter|drinking water|mbbr|"
                   r"\bA/O\b|moving bed|biofilm reactor|anoxic reactor|"
                   r"nitrous oxide emission|\bPD and PDA\b|degrading microbiome|"
                   r"bacterial consortium|retting"),
    ("Groundwater or subsurface", r"groundwater|ground water|aquifer|subsurface|"
                                  r"borehole|well water|cave|karst|anchialine|"
                                  r"deep biosphere|mine |mining|coal seam|"
                                  r"coal bed|\bcoal\b"),
    ("Sediment", r"sediment|mud |muds |benthic|core sample"),
    ("Marine or estuarine", r"marine|ocean|seawater|sea water|estuar|coastal|"
                            r"\btara\b|fjord|hydrothermal|saline lagoon|"
                            r"brackish|chesapeake|black sea|red sea|\bbay\b|"
                            r"\bgulf\b|deep-sea|deep sea|seafloor|sea floor|"
                            r"plastisphere|\banme\b|jaco scar"),
    ("Freshwater", r"freshwater|fresh water|\blake|\briver|\bstream|\bpond|"
                   r"reservoir|creek|wetland pond|lagoon|growdb|watershed|"
                   r"surface water|cyanobacterial bloom|algal bloom"),
    ("Soil or wetland", r"\bsoil|peat|permafrost|rhizosphere|wetland|paddy|"
                        r"tundra|forest floor"),
    # only the host declared in Sandpiper's column creates this class; these
    # the words are there in case the column is missing from a future csv
    ("Host-associated", r"\bgut\b|rumen|faec|fecal|\bskin\b|\boral\b|"
                        r"intestin|symbion|\bhost-associated\b"),
]
OTHER = "Other or unclear"

# --------------------------------------------------------------------------
sp = pd.read_csv(F_SAND)
print("Rows in the csv: %d | columns: %d" % sp.shape)
falt = [c for c in ("coverage", "relative_abundance", "latitude", "longitude",
                    "study_title", "low_complexity") if c not in sp.columns]
if falt:
    sys.exit("ERROR: the csv lacks the columns %s.\n      Header: %s"
             % (falt, list(sp.columns)))

n0 = len(sp)
download = sp.low_complexity.astype(str).str.lower().isin(("true", "1", "yes"))
sp = sp[~download]
print("Corridas de baixa complexidade removidas: %d" % int(download.sum()))
sp["coverage"] = pd.to_numeric(sp.coverage, errors="coerce")
sp = sp[sp.coverage >= COVERAGE]
print("With coverage >= %.0f: %d metagenomes of %d" % (COVERAGE, len(sp), n0))
if len(sp) == 0:
    sys.exit("ERROR: no row survived the cutoffs.")

sp["relative_abundance"] = pd.to_numeric(sp.relative_abundance, errors="coerce")
for c in ("latitude", "longitude"):
    sp[c] = pd.to_numeric(sp[c], errors="coerce")


def classifica(t):
    t = str(t).lower()
    for name, pattern in ENVIRONMENTS:
        if re.search(pattern, t):
            return name
    return OTHER


# Where the environment comes from, in order of preference:
#   1. ambiente_por_amostra.tsv, which sandpiper_environments.py writes from
#      from taxon_name, the SRA's curated label. That is data, not a guess.
#   2. the ENVIRONMENTS keywords over the study title, which is what
#      was there before and gets about two thirds of the samples right.
F_AMB = os.path.join(FIG_DIR, "ambiente_por_amostra.tsv")
source = "keywords in the study title"
sp["environment"] = sp.study_title.map(classifica)
if os.path.exists(F_AMB) and "sample" in sp.columns:
    try:
        cur = pd.read_csv(F_AMB, sep="\t")
        if {"sample", "environment"} <= set(cur.columns):
            m = dict(zip(cur["sample"], cur["environment"]))
            novo_amb = sp["sample"].map(m)
            n = int(novo_amb.notna().sum())
            if n >= 0.8 * len(sp):
                difs = int((novo_amb.notna()
                            & (novo_amb != sp.environment)).sum())
                sp["environment"] = novo_amb.fillna(sp.environment)
                source = "taxon_name (the SRA curated label)"
                print("\nAmbiente: %s, de %s" % (source, os.path.basename(F_AMB)))
                print("   %d of %d samples matched; %d changed class in "
                      "relative to the keywords" % (n, len(sp), difs))
            else:
                print("\nWARNING: %s covers only %d of %d samples; keeping the "
                      "keywords." % (os.path.basename(F_AMB), n, len(sp)))
    except Exception as e:
        print("\nWARNING: could not use %s (%s); falling back on the keywords."
              % (os.path.basename(F_AMB), e))
else:
    print("\nAmbiente: %s." % source)
    print("   To use the SRA curated label, first run "
          "ambientes_sandpiper.py.")

# Host association comes from the data, not the title: from taxon_name when it
# is a species binomial, or comes from the eukaryotic_host_association column.
if "eukaryotic_host_association" in sp.columns:
    val = (sp.eukaryotic_host_association.astype("string").fillna("")
           .str.strip().str.lower())
    e_hosp = val.str.contains("host", na=False)
    declarado = val != ""
    sp.loc[e_hosp, "environment"] = "Host-associated"
    if source.startswith("palavras"):
        sp.loc[declarado & ~e_hosp & (sp.environment == "Host-associated"),
               "environment"] = OTHER
    print("   eukaryotic_host_association column: %s"
          % dict(val.value_counts()))

# a class with one or two samples is not a figure row
MINIMUM = 3
pequenas = [n for n, c in sp.environment.value_counts().items() if c < MINIMUM]
if pequenas:
    print("   classes with fewer than %d samples, pooled into '%s': %s"
          % (MINIMUM, OTHER, ", ".join("%s (%d)" % (n, int((sp.environment == n).sum()))
                                      for n in pequenas)))
    sp.loc[sp.environment.isin(pequenas), "environment"] = OTHER

sp.to_csv(SAMPLES, sep="\t", index=False)

print("\n=== ENVIRONMENTS (%s) ===" % source)
print("%-28s %8s %8s %10s %10s" % ("environment", "samples", "estudos",
                                   "mediana %", "maximo %"))
summary = []
ordem_cl = (sp.environment.value_counts().index.tolist())
for name in [n for n in ordem_cl if n != OTHER] + [OTHER]:
    s = sp[sp.environment == name]
    if s.empty:
        continue
    summary.append((name, len(s), s.study_title.nunique(),
                   s.relative_abundance.median(), s.relative_abundance.max()))
    print("%-28s %8d %8d %10.3f %10.3f"
          % (name, len(s), s.study_title.nunique(),
             s.relative_abundance.median(), s.relative_abundance.max()))
nc = sp[sp.environment == OTHER]
if not nc.empty:
    print("\nWith no environment class (%d samples, %d studies); 12 examples:"
          % (len(nc), nc.study_title.nunique()))
    if source.startswith("taxon_name") and "taxon_name" in nc.columns:
        for t, n in nc.taxon_name.value_counts().head(12).items():
            print("   %-34s %3d samples" % (str(t)[:34], n))
        print("   -> the SRA label of those samples says nothing about environment;")
        print("      se algum merecer classe, acrescente em CLASSES na "
              "ambientes_sandpiper.py")
        print("      study titles, for you to judge:")
        for t in nc.study_title.drop_duplicates().head(6):
            print("        %s" % str(t)[:86])
    else:
        for t in nc.study_title.drop_duplicates().head(12):
            print("   %s" % str(t)[:92])
        print("   -> add keywords to ENVIRONMENTS and run it again")

com_coord = sp.dropna(subset=["latitude", "longitude"])
print("\nCom coordenadas: %d de %d" % (len(com_coord), len(sp)))
if len(com_coord):
    print("Latitude de %.1f a %.1f" % (com_coord.latitude.min(),
                                       com_coord.latitude.max()))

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

fig = plt.figure(figsize=(183 / 25.4, 150 / 25.4))
gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 0.92], left=0.245, right=0.93,
                      top=0.975, bottom=0.085, hspace=0.30)

# --- (a) mapa ---
axa = fig.add_subplot(gs[0, 0])
costa = False
try:                                   # continent outlines, where available
    import cartopy.crs as ccrs         # noqa
    costa = True
except ImportError:
    pass
if costa:
    axa.remove()
    axa = fig.add_subplot(gs[0, 0], projection=ccrs.PlateCarree())
    axa.coastlines(linewidth=0.3, color="#999999")
    axa.set_global()
    tr = dict(transform=ccrs.PlateCarree())
else:
    tr = {}
    axa.set_xlim(-180, 180)
    axa.set_ylim(-90, 90)
    for y in (-60, -30, 0, 30, 60):
        axa.axhline(y, color="#E8E8E8", lw=0.4, zorder=0)
    for x in (-120, -60, 0, 60, 120):
        axa.axvline(x, color="#E8E8E8", lw=0.4, zorder=0)
    axa.set_xlabel("longitude", fontsize=7)
    axa.set_ylabel("latitude", fontsize=7)
    axa.set_xticks(range(-180, 181, 60))
    axa.set_yticks(range(-90, 91, 30))
    for s in ("top", "right"):
        axa.spines[s].set_visible(False)

if len(com_coord):
    v = com_coord.relative_abundance.clip(lower=1e-3)
    sc = axa.scatter(com_coord.longitude, com_coord.latitude,
                     c=np.log10(v), s=9, cmap="YlGnBu", vmin=-3, vmax=1,
                     edgecolors="#404040", linewidths=0.2, zorder=3, **tr)
    cb = fig.colorbar(sc, ax=axa, fraction=0.022, pad=0.012)
    cb.set_label("relative abundance (%)", fontsize=6)
    cb.set_ticks([-3, -2, -1, 0, 1])
    cb.set_ticklabels(["0.001", "0.01", "0.1", "1", "10"])
    cb.ax.tick_params(labelsize=5.5)
axa.text(-0.245, 1.02, "a)", transform=axa.transAxes, fontsize=9,
         fontweight="bold", va="bottom")

# --- (b) abundance by environment ---
axb = fig.add_subplot(gs[1, 0])
summary.sort(key=lambda r: r[1], reverse=True)
names = [r[0] for r in summary]
rng = np.random.RandomState(1)
for i, (name, n_am, n_es, med, mx) in enumerate(summary):
    s = sp[sp.environment == name].relative_abundance.dropna().clip(lower=1e-3)
    y = i + rng.uniform(-0.22, 0.22, len(s))
    axb.plot(s, y, "o", ms=2.2, mfc="#4E79A7", mec="none", alpha=0.45, zorder=2)
    axb.plot([med, med], [i - 0.33, i + 0.33], color="#B2182B", lw=1.4, zorder=4)
axb.set_xscale("log")
axb.set_xlim(8e-4, 30)
axb.set_yticks(range(len(names)))
axb.set_yticklabels(["%s\n%d metagenomes, %d %s"
                     % (r[0], r[1], r[2], "study" if r[2] == 1 else "studies")
                     for r in summary], fontsize=6, linespacing=1.3)
axb.tick_params(axis="y", length=0)
axb.set_ylim(len(names) - 0.5, -0.5)
axb.set_xlabel("relative abundance (%), one point per metagenome", fontsize=7)
for s_ in ("top", "right"):
    axb.spines[s_].set_visible(False)
axb.text(-0.245, 1.02, "b)", transform=axb.transAxes, fontsize=9,
         fontweight="bold", va="bottom")
axb.legend(handles=[Line2D([], [], color="#B2182B", lw=1.4, label="median")],
           loc="upper right", frameon=False, fontsize=5.5)

# Shows: Figure 5: where Xiabingiota was detected in public metagenomes.
#        (a) latitude and longitude of each metagenome, colour by relative
#        abundance. (b) relative abundance by environment, one point per
#        metagenome, red bar the median. See the printed summary for counts.
# Methods:
# 1. Metagenomes are the Sandpiper profiles for this phylum, keeping those with
#    coverage of at least 1 and dropping runs flagged as low complexity.
# 2. Environment is not a Sandpiper field: it is assigned here from the study
#    title by the keyword table in the script, first match winning, and every
#    sample's assignment is written to Figure_5_samples.tsv.
# 3. Relative abundance is plotted on a log scale and floored at 0.001% so that
#    zero-abundance detections remain visible.
# 4. Coastlines are drawn only where cartopy is installed; otherwise the panel
#    is a plain latitude-longitude plot with a graticule.
fig.savefig(OUT_DIR)
plt.close(fig)

print("\nFigura: %s" % OUT_DIR)
print("Samples classified: %s" % SAMPLES)
if not costa:
    print("\nSem contorno de continentes: cartopy is not instalado.")
    print("For the real map:  pip3 install --user cartopy")
print("=== TERMINADO: figura5_distribuicao.py ===")
