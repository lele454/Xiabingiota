#!/usr/bin/env python3
"""Environment from the SRA's curated label, and what can be tested with it.

The geography figure classifies the environment by guessing from words in the
study title. Sandpiper's taxon_name column already carries the sample's curated
label, with 41 categories and no blanks. This script:

  1. reclassifies by taxon_name, through a table that can be edited below;
  2. shows where the old classification and the new one disagree;
  3. separates the host-associated samples, which the label identifies by
     species name (foraminifera, in this case);
  4. tests whether abundance differs between environments, and the specific
     contrast between high cell turnover and open water;
  5. writes figures/ambiente_por_amostra.tsv, so that the figure can use it.

ON THE TEST: RELATIVE abundance is not abundance. A more diverse community
dilutes everyone, so comparing across environments confounds abundance with
diversity. The script measures that bias rather than ignoring it, using
gtdb_known_species_fraction_percent as a coarse indicator of the community, and
says whether the difference between environments survives the control.

Usage
  python3 scripts/sandpiper_environments.py --data-dir DIR
"""
import os, sys, re
import pandas as pd, numpy as np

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
FIG_DIR = os.path.join(DATA_DIR, "figures"); os.makedirs(FIG_DIR, exist_ok=True)
OUT_DIR = os.path.join(FIG_DIR, "ambiente_por_amostra.tsv")

# --------------------------------------------------------------------------
# taxon_name (the SRA label) -> class. EDIT HERE. The key is searched as
# subchain, in the order of this list: the first match wins.
CLASSES = [
    ("activated sludge",  "Engineered"),
    ("wastewater",        "Engineered"),
    ("bioreactor",        "Engineered"),
    ("sludge",            "Engineered"),
    ("landfill",          "Engineered"),
    ("aquaculture",       "Engineered"),
    ("biofloc",           "Engineered"),
    ("drinking water",    "Engineered"),
    ("retting",           "Engineered"),
    ("plastisphere",      "Engineered"),
    ("marine sediment",   "Sediment"),
    ("freshwater sediment", "Sediment"),
    ("sediment",          "Sediment"),
    ("cold seep",         "Marine or estuarine"),
    ("hydrothermal vent", "Marine or estuarine"),
    ("estuary",           "Marine or estuarine"),
    ("seawater",          "Marine or estuarine"),
    ("marine",            "Marine or estuarine"),
    ("brine",             "Marine or estuarine"),
    ("groundwater",       "Groundwater or subsurface"),
    ("subsurface",        "Groundwater or subsurface"),
    ("cave",              "Groundwater or subsurface"),
    ("coal",              "Groundwater or subsurface"),
    ("cold spring",       "Groundwater or subsurface"),
    ("hot spring",        "Hot spring"),
    ("lake",              "Freshwater"),
    ("freshwater",        "Freshwater"),
    ("riverine",          "Freshwater"),
    ("aquatic",           "Freshwater"),
    ("wetland",           "Soil or wetland"),
    ("rhizosphere",       "Soil or wetland"),
    ("soil",              "Soil or wetland"),
    ("microbial mat",     "Biofilm or mat"),
    ("biofilm",           "Biofilm or mat"),
]
GENERIC = {"metagenome"}      # a label with no environment information
OTHER = "Other or unclear"
HOST_ASSOCIATED = "Host-associated"
# a label that is a binomial ("Bolivina spissa") is a host, not an environment
BINOMIAL = re.compile(r"^[A-Z][a-z]+ [a-z]+$")


def classifica(t):
    t = str(t).strip()
    if BINOMIAL.match(t):
        return HOST_ASSOCIATED
    b = t.lower()
    if b in GENERIC:
        return OTHER
    for key, name in CLASSES:
        if key in b:
            return name
    return OTHER


def find_first(*c):
    for p in c:
        h = sorted(__import__("glob").glob(os.path.join(DATA_DIR, p)))
        if h:
            return h[0]
    return None


F = (find_first("supplementary/Table_S6_sandpiper.tsv") or
     find_first("07_niche/*sandpiper*.csv", "*/*sandpiper*.csv"))
if not F:
    sys.exit("ERROR: could not find nem a Table_S6 nem o csv do Sandpiper.")
print("Lendo:", F)
sp = pd.read_csv(F, sep="\t" if F.endswith(".tsv") else ",")
for c in ("taxon_name", "relative_abundance"):
    if c not in sp.columns:
        sys.exit("ERROR: the file has no %s column.\n      Columns: %s"
                 % (c, list(sp.columns)))
if "coverage" in sp.columns and F.endswith(".csv"):
    sp = sp[pd.to_numeric(sp.coverage, errors="coerce") >= 1]
    if "low_complexity" in sp.columns:
        sp = sp[~sp.low_complexity.astype(str).str.lower()
                .isin(("true", "1", "yes"))]
sp["ra"] = pd.to_numeric(sp.relative_abundance, errors="coerce")
sp = sp.dropna(subset=["ra"])
print("samples: %d" % len(sp))

sp["environment"] = sp.taxon_name.map(classifica)
nao = sorted(set(sp.loc[sp.environment == OTHER, "taxon_name"]))
print("\n=== CLASSES BY THE CURATED LABEL ===")
r = (sp.groupby("environment")["ra"]
       .agg(samples="count", median="median", maximum="max")
       .sort_values("samples", ascending=False))
if "study_title" in sp.columns:
    est = sp.groupby("environment")["study_title"].nunique()
    r.insert(1, "estudos", est)
print(r.round(3).to_string())
if nao:
    print("\nlabels with no class (%d samples): %s"
          % (int((sp.environment == OTHER).sum()), ", ".join(nao[:12])))
    print("   -> acrescente em CLASSES se algum merecer classe propria")

h = sp[sp.environment == HOST_ASSOCIATED]
print("\n=== HOST-ASSOCIATED SAMPLES ===")
if len(h) == 0:
    print("none")
else:
    print("%d samples, hosts: %s"
          % (len(h), ", ".join(sorted(set(h.taxon_name)))))
    if "study_title" in h.columns:
        for t in sorted(set(h.study_title)):
            print("   estudo: %s" % str(t)[:90])
    print("   abundancia: %s" % ", ".join("%.3f" % v for v in sorted(h.ra)))

# ---- does the old classification, by word in the title, agree? ----------
old = os.path.join(FIG_DIR, "Figure_4_samples.tsv")
if os.path.exists(old) and "sample" in sp.columns:
    try:
        v = pd.read_csv(old, sep="\t")
        if {"sample", "environment"} <= set(v.columns):
            j = sp.merge(v[["sample", "environment"]], on="sample", how="inner")
            dif = j[j.environment != j.environment]
            print("\n=== TITLE vs CURATED LABEL ===")
            print("comparadas: %d | discordam: %d (%.0f%%)"
                  % (len(j), len(dif), 100.0 * len(dif) / max(1, len(j))))
            if len(dif):
                print(dif.groupby(["environment", "environment"]).size()
                      .sort_values(ascending=False).head(12).to_string())
    except Exception as e:
        print("  (could not compare with the old classification: %s)" % e)

# ---- os testes -------------------------------------------------------------
print("\n=== DOES ABUNDANCE DIFFER BETWEEN ENVIRONMENTS? ===")
groups = [g["ra"].values for _, g in sp.groupby("environment") if len(g) >= 10]
names = [n for n, g in sp.groupby("environment") if len(g) >= 10]
# scipy is optional: without it the same tests run by permutation, which does not
# depende de distribuicao tabelada e aqui e tao bom quanto
try:
    from scipy.stats import kruskal, mannwhitneyu, spearmanr
    COMO = "scipy"
except ImportError:
    COMO = "permutation (scipy not installed; pip3 install --user scipy)"
    _rng = np.random.default_rng(0)

    def _postos(v):
        v = np.asarray(v, float)
        o = v.argsort()
        r = np.empty(len(v), float)
        r[o] = np.arange(1, len(v) + 1)
        # mid-ranks for ties
        u, inv, cnt = np.unique(v, return_inverse=True, return_counts=True)
        total = np.zeros(len(u))
        np.add.at(total, inv, r)
        return (total / cnt)[inv]

    def kruskal(*gs, n=20000):
        all_items = np.concatenate([np.asarray(g, float) for g in gs])
        size = [len(g) for g in gs]
        def H(x):
            r = _postos(x); N = len(x); i = 0; acc = 0.0
            for t in size:
                acc += r[i:i + t].sum() ** 2 / t; i += t
            return 12.0 / (N * (N + 1)) * acc - 3 * (N + 1)
        obs = H(all_items)
        null_model = np.array([H(_rng.permutation(all_items)) for _ in range(n)])
        return obs, (1 + (null_model >= obs).sum()) / (n + 1)

    def mannwhitneyu(a, b, n=20000):
        a = np.asarray(a, float); b = np.asarray(b, float)
        all_items = np.concatenate([a, b]); na = len(a)
        def U(x):
            r = _postos(x)
            return r[:na].sum() - na * (na + 1) / 2.0
        obs = U(all_items)
        null_model = np.array([U(_rng.permutation(all_items)) for _ in range(n)])
        target = min(obs, na * len(b) - obs)
        p = (1 + ((np.minimum(null_model, na * len(b) - null_model)) <= target).sum()) / (n + 1)
        return obs, p

    def spearmanr(x, y, n=20000):
        x = _postos(np.asarray(x, float)); y = _postos(np.asarray(y, float))
        def rho(a, b):
            a = a - a.mean(); b = b - b.mean()
            d = np.sqrt((a * a).sum() * (b * b).sum())
            return float((a * b).sum() / d) if d else 0.0
        obs = rho(x, y)
        null_model = np.array([rho(x, _rng.permutation(y)) for _ in range(n)])
        return obs, (1 + (np.abs(null_model) >= abs(obs)).sum()) / (n + 1)
FLOOR = 1.0 / 20001 if COMO.startswith("permutacao") else 0.0


def pstr(p):
    return ("< %.0e" % FLOOR) if (FLOOR and p <= FLOOR * 1.001) else ("= %.3g" % p)


print("tests by: %s" % COMO)
if len(groups) >= 3:
    st, p = kruskal(*groups)
    print("Kruskal-Wallis across %d classes (n>=10): H=%.1f  p %s"
          % (len(groups), st, pstr(p)))
    print("   classes: %s" % ", ".join(names))

HIGH = ("Engineered", "Biofilm or mat")
OPEN = ("Freshwater", "Marine or estuarine")
a = sp[sp.environment.isin(HIGH)].ra
b = sp[sp.environment.isin(OPEN)].ra
if len(a) >= 10 and len(b) >= 10:
    u, p = mannwhitneyu(a, b)
    print("\nPrediction: more haem available where cell turnover is higher.")
    print("  renovacao alta %s: n=%d mediana %.3f" % (list(HIGH), len(a), a.median()))
    print("  agua aberta    %s: n=%d mediana %.3f" % (list(OPEN), len(b), b.median()))
    print("  Mann-Whitney U=%.0f  p %s  -> %s"
          % (u, pstr(p), "diferenca detectada" if p < 0.05 else
             "NOT detected: the prediction, in this form, does not hold"))

# ---- the bias that would invalidate the test ------------------------------
cd = "gtdb_known_species_fraction_percent"
if cd in sp.columns:
    d = pd.to_numeric(sp[cd], errors="coerce")
    ok = d.notna() & sp.ra.notna()
    if ok.sum() > 30:
        rho, p = spearmanr(d[ok], sp.ra[ok])
        print("\n=== O VIES DA DIVERSIDADE ===")
        print("abundancia relativa x %s: rho=%.2f  p %s" % (cd, rho, pstr(p)))
        print("   (a better-known, less diverse community tends to dilute less;")
        print("    if |rho| is high, comparing environments compares diversity")
        print("    as much as abundance, and that has to go in the caption)")
        pm = sp.groupby("environment").apply(
            lambda g: pd.Series({"mediana_ra": g.ra.median(),
                                 "mediana_conhecido": pd.to_numeric(
                                     g[cd], errors="coerce").median(),
                                 "n": len(g)}), include_groups=False)
        print(pm[pm.n >= 10].round(2).sort_values("mediana_ra",
                                                  ascending=False).to_string())

sp[[c for c in ("sample", "taxon_name", "environment", "relative_abundance",
                "coverage", "study_title", "latitude", "longitude")
    if c in sp.columns]].to_csv(OUT_DIR, sep="\t", index=False)
print("\ngravado: %s" % OUT_DIR)
print("=== TERMINADO: ambientes_sandpiper.py ===")
