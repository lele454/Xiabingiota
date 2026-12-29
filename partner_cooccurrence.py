#!/usr/bin/env python3
"""Who co-occurs with Xiabingiota more than the environment explains?

The thermodynamics predicted that any partner would respire nitrogen or metal
and would not be a methanogen. That makes co-occurrence a TEST of the
prediction rather than a fishing expedition.

Three traps, each handled:

1. SHARED ENVIRONMENT. Two organisms from the same habitat co-occur without
   interacting. The null permutes Xiabingiota WITHIN each environment class, so
   that only association above what the habitat explains is left.
2. COMPOSITIONAL DATA. Relative abundances sum to one and generate spurious
   correlation. A centred log-ratio (CLR) transformation is applied before
   correlating.
3. MULTIPLE TESTING. Thousands of taxa; Benjamini-Hochberg correction.

Before anything else the script INSPECTS the file: if the Sandpiper table holds
only the Xiabingiota rows, there is no community to correlate against, and it
says what still has to be downloaded.

Usage
  python3 scripts/partner_cooccurrence.py --data-dir DIR
"""
import csv, glob, gzip, os, re, sys
from collections import defaultdict
import numpy as np

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []
# an argument that is a file needs no data directory: it comes from the path itself
_arq_arg = next((a for a in sys.argv[1:] if os.path.isfile(a)), None)
DATA_DIR_CANDIDATES = [b for b in DATA_DIR_CANDIDATES if b != _arq_arg]
if _arq_arg:
    DATA_DIR_CANDIDATES = [os.path.dirname(os.path.abspath(_arq_arg)) or "."] + DATA_DIR_CANDIDATES
DATA_DIR = next((b for b in DATA_DIR_CANDIDATES if os.path.isdir(b)), None)
if DATA_DIR is None:
    sys.exit("ERROR: data directory not found. Set XIABINGIOTA_DATA or pass --data-dir")
print("Base:", DATA_DIR)

B_PERM = 1000
MIN_PREVALENCE = 0.05          # a taxon has to appear in 5% of the samples
TARGET = re.compile(r"CAIWAD01|Xiabingiota", re.I)
np.random.seed(20261225)

# a coarse label, only to guide the reading. CHECK each one: it is
# physiology assigned by group name, not measured.
PHYSIOLOGY = [
    (r"Methanosarcin|Methanobacteri|Methanomicrobi|Methanosaet|Methanothrix|"
     r"Methanocorpuscul|Methanoregul", "metanogenico"),
    (r"Geobacter|Desulfuromon|Geothrix|Shewanell|Rhodoferax", "redutor de metal"),
    (r"Nitrosomon|Nitrospir|Nitrosococc|Nitrobacter|Nitrosopumil",
     "ciclo do N (oxidativo)"),
    (r"Denitr|Thauera|Azoarcus|Paracoccus", "desnitrificante"),
    (r"Desulfovibrio|Desulfobact|Desulfobulb|Desulfococc|Desulfatiglans",
     "redutor de sulfato"),
    (r"Thiobacill|Sulfuri|Thiomicro|Beggiato|Thioploca", "oxidante de enxofre"),
]


def label(name):
    for pad, rot in PHYSIOLOGY:
        if re.search(pad, name, re.I):
            return rot
    return ""


# ---------- find and inspect the table ----------
cands = []
for pad in ("**/*sandpiper*.tsv", "**/*sandpiper*.tsv.gz",
            "**/*sandpiper*.csv", "**/*sandpiper*.csv.gz",
            "**/*per_acc*.csv.gz", "**/*per_acc*.csv",
            "**/*condens*.csv", "**/*condens*.tsv",
            "**/*profile*.csv", "**/*profile*.tsv",
            "supplementary/Table_S6*.tsv"):
    cands += glob.glob(os.path.join(DATA_DIR, pad), recursive=True)
cands = sorted(set(cands), key=lambda p: -os.path.getsize(p))
# an argument that is a file path overrides the search
_expl = [a for a in sys.argv[1:] if os.path.isfile(a)]
if _expl:
    path = _expl[0]
elif not cands:
    sys.exit("ERROR: no Sandpiper table found. Pass the path to the file"
             " as an argument, or look for *sandpiper*")
else:
    # prefer the condensed table / the phylum's own over another taxon's
    def _rank(c):
        n = os.path.basename(c).lower()
        return (0 if ("condens" in n or "profile" in n
                      or "per_acc" in n) else
                1 if ("caiwad" in n or "xiabing" in n) else 2,
                -os.path.getsize(c))
    cands.sort(key=_rank)
    path = cands[0]
    if len(cands) > 1:
        print("other candidates (pass the path as an argument to switch):")
        for c in cands[1:6]:
            print("   %s" % os.path.relpath(c, DATA_DIR))
print("File: %s (%.1f MB)"
      % (os.path.relpath(path, DATA_DIR), os.path.getsize(path) / 1e6))


def open_maybe_gzip(p):
    return gzip.open(p, "rt", errors="replace") if p.endswith(".gz") \
        else open(p, errors="replace")


with open_maybe_gzip(path) as f:
    linha_cab = f.readline().rstrip("\n")
# the file may be a CSV: detect the separator rather than assume a tab
SEP = max(("\t", ",", ";", "|"), key=linha_cab.count)
if linha_cab.count(SEP) == 0:
    sys.exit("ERROR: o cabecalho has no separador reconhecido. Me mande a"
             " the first line of the file.")
print("separador detectado: %r" % SEP)
header = [c.strip().lstrip("\ufeff") for c in linha_cab.split(SEP)]
print("Columns (%d): %s%s" % (len(header), " | ".join(header[:8]),
                              " | ..." if len(header) > 8 else ""))


def find_first(*names):
    for n in names:
        for i, c in enumerate(header):
            if c.lower() == n:
                return i
    for n in names:
        for i, c in enumerate(header):
            if n in c.lower():
                return i
    return None


i_am = find_first("sample", "run", "acc", "accession", "sample_name")
i_tx = find_first("taxonomy", "lineage", "classification", "clade")
i_ab = find_first("relative_abundance", "abundance", "coverage", "rel_abund",
            "fraction", "filled_coverage")
i_env = find_first("taxon_name", "environment", "environment", "biome")
# taxon_name in Sandpiper is the curated ENVIRONMENT label, not taxonomy
if i_tx is not None and i_tx in (i_am, i_ab, i_env):
    i_tx = None
print("columns used -> sample:%s  taxon:%s  abundance:%s  environment:%s"
      % (header[i_am] if i_am is not None else "?",
         header[i_tx] if i_tx is not None else "?",
         header[i_ab] if i_ab is not None else "?",
         header[i_env] if i_env is not None else "?"))
if i_tx is None:
    print("\n" + "=" * 92)
    print("THIS FILE HAS NO COMMUNITY PROFILE")
    print("there is no per-row taxonomy column. The layout is one row per")
    print("SAMPLE for ONE single taxon: the file's own taxon. There is no")
    print("to correlate against, so no code change will fix it.")
    print("")
    print("Testing for partners needs the COMPLETE per-sample profile: the")
    print("Sandpiper condensed table, one row per sample AND per taxon,")
    print("with a taxonomy column in the form d__...;p__...;c__...")
    print("")
    print("Files in this directory, to see whether one of them is it:")
    _d = os.path.dirname(path) or "."
    try:
        for _n in sorted(os.listdir(_d)):
            _c = os.path.join(_d, _n)
            if os.path.isfile(_c):
                print("   %-54s %8.1f MB" % (_n[:54], os.path.getsize(_c) / 1e6))
    except OSError as e:
        print("   (could not list: %s)" % e)
    print("=" * 92)
    print("=== TERMINADO: parceiros_coocorrencia.py ===")
    sys.exit(0)
if None in (i_am, i_ab):
    sys.exit("ERROR: no sample or abundance column. Send over the"
             " cabecalho e eu ajusto.")

dados = defaultdict(dict)
amb = {}
n_lin = 0
with open_maybe_gzip(path) as f:
    f.readline()
    for ln in f:
        c = ln.rstrip("\n").split(SEP)
        if len(c) <= max(i_am, i_tx, i_ab):
            continue
        s, t = c[i_am].strip(), c[i_tx].strip()
        try:
            v = float(c[i_ab])
        except ValueError:
            continue
        if not s or not t:
            continue
        dados[s][t] = dados[s].get(t, 0.0) + v
        if i_env is not None and len(c) > i_env and s not in amb:
            amb[s] = c[i_env].strip() or "unlabelled"
        n_lin += 1

samples = sorted(dados)
taxa = sorted({t for s in dados for t in dados[s]})
print("\nrows read: %d | samples: %d | distinct taxa: %d"
      % (n_lin, len(samples), len(taxa)))

alvo_nomes = [t for t in taxa if TARGET.search(t)]
if not alvo_nomes:
    sys.exit("ERROR: could not find Xiabingiota/CAIWAD01 in the taxon column.")
print("rows of the phylum: %s" % ", ".join(a[:48] for a in alvo_nomes[:3]))

if len(taxa) < 20:
    print("\n" + "=" * 92)
    print("THE TABLE HOLDS THE PHYLUM ONLY, NOT THE COMMUNITY")
    print("With %d distinct taxa there is nothing to correlate against. For this" % len(taxa))
    print("analysis needs the COMPLETE profile of each sample, not only the")
    print("Xiabingiota rows. From Sandpiper, download the per-sample profile")
    print("(condensed/profile) of the %d samples and merge it into a TSV with columns" % len(samples))
    print("sample, taxonomy and relative_abundance. With that the script runs.")
    print("=== TERMINADO: parceiros_coocorrencia.py ===")
    sys.exit(0)

# ---------- matriz, CLR ----------
idx_t = {t: j for j, t in enumerate(taxa)}
X = np.zeros((len(samples), len(taxa)))
for i, s in enumerate(samples):
    for t, v in dados[s].items():
        X[i, idx_t[t]] = v
total = X.sum(axis=1, keepdims=True)
total[total == 0] = 1.0
X = X / total
piso = np.min(X[X > 0]) / 2.0 if np.any(X > 0) else 1e-9
L = np.log(X + piso)
CLR = L - L.mean(axis=1, keepdims=True)

col_alvo = [idx_t[t] for t in alvo_nomes]
y = CLR[:, col_alvo].mean(axis=1)
prev_alvo = float((X[:, col_alvo].sum(axis=1) > 0).mean())
print("Xiabingiota present in %.0f%% of the samples" % (100 * prev_alvo))
if prev_alvo > 0.98:
    print("WARNING: the phylum is in nearly every sample. With no samples lacking it,")
    print("the correlation measures co-abundance among positives, not co-occurrence.")

prev = (X > 0).mean(axis=0)
keep = [j for j in range(len(taxa))
          if prev[j] >= MIN_PREVALENCE and j not in col_alvo]
print("taxa testados (prevalencia >= %.0f%%): %d" % (100 * MIN_PREVALENCE, len(keep)))
if not keep:
    sys.exit("ERROR: none taxon passed o piso de prevalencia.")
M = CLR[:, keep]

# ---------- environment strata ----------
if amb:
    estr = defaultdict(list)
    for i, s in enumerate(samples):
        estr[amb.get(s, "unlabelled")].append(i)
    estratos = [np.array(v) for v in estr.values() if len(v) >= 2]
    print("environment strata used in the null: %d (of %d classes)"
          % (len(estratos), len(estr)))
else:
    estratos = [np.arange(len(samples))]
    print("WARNING: no environment column; the null permutes without stratifying and")
    print("It does NOT control shared habitat. Read the result with reservation.")


def postos(v):
    o = np.argsort(np.argsort(v, kind="mergesort"), kind="mergesort")
    return o.astype(float)


def residualiza(V, Z):
    """Remove from V what Z explains (least squares)."""
    coef, *_ = np.linalg.lstsq(Z, V, rcond=None)
    return V - Z @ coef


def rho_vs(yr, Mr):
    a = yr - yr.mean()
    bm = Mr - Mr.mean(axis=0)
    den = np.sqrt((a * a).sum() * (bm * bm).sum(axis=0))
    den[den == 0] = np.nan
    return (a @ bm) / den


# --- what has to be removed before correlating ------------------------
# 1. environment: one indicator column per stratum
# 2. g = the sample's log mean, the CLR denominator. It is the same
#    in every component, so it positively correlates any pair of
#    low-variance components, and the permutation undoes that
#    coupling and returns it as if it were signal.
g = L.mean(axis=1)
Z = [np.ones(len(samples))]
for ix in estratos:
    d = np.zeros(len(samples))
    d[ix] = 1.0
    Z.append(d)
Z.append((g - g.mean()) / (g.std() or 1.0))
Z = np.column_stack(Z)
print("residualising against %d strata plus the sample's log mean"
      % len(estratos))

yres = residualiza(y.reshape(-1, 1), Z).ravel()
Mres = residualiza(M, Z)
Mr = np.apply_along_axis(postos, 0, Mres)
obs = rho_vs(postos(yres), Mr)

maiores = np.zeros(len(keep))
for _b in range(B_PERM):
    yp = yres.copy()
    for ix in estratos:
        yp[ix] = np.random.permutation(yp[ix])
    maiores += (rho_vs(postos(yp), Mr) >= obs).astype(float)
p = (maiores + 1.0) / (B_PERM + 1.0)          # unilateral: associacao positiva

order = np.argsort(p)
m = len(p)
q = np.empty(m)
smallest = 1.0
for r in range(m - 1, -1, -1):
    j = order[r]
    smallest = min(smallest, p[j] * m / (r + 1))
    q[j] = smallest

RHO_FLOOR = 0.30          # see the calibration at the end: q alone is not enough
sig = [k for k in range(m) if q[k] <= 0.05 and obs[k] > 0]
sig.sort(key=lambda k: -obs[k])
short = [k for k in sig if obs[k] >= RHO_FLOOR]
cauda = [k for k in sig if obs[k] < RHO_FLOOR]
print("\n" + "=" * 100)
print("CANDIDATE PARTNERS: association within the environment, with the")
print("compartilhado do CLR removido")
print("%-56s %7s %8s %8s  %s" % ("taxon", "rho", "q", "prev", "physiology (coarse label)"))
print("-- lista curta: q <= 0,05 E rho >= %.2f --" % RHO_FLOOR)
for k in short[:25]:
    j = keep[k]
    print("%-56s %7.3f %8.4f %7.0f%%  %s"
          % (taxa[j][-56:], obs[k], q[k], 100 * prev[j], label(taxa[j])))
if not short:
    print("   (none)")
print("\n-- tail: q <= 0.05 but rho below the floor (read with reservation) --")
for k in cauda[:10]:
    j = keep[k]
    print("%-56s %7.3f %8.4f %7.0f%%  %s"
          % (taxa[j][-56:], obs[k], q[k], 100 * prev[j], label(taxa[j])))
if len(cauda) > 10:
    print("   ... %d more" % (len(cauda) - 10))
print("\ntaxa with q <= 0.05 and rho > 0: %d (%d in the short list) of %d tested"
      % (len(sig), len(short), m))

cont = defaultdict(int)
for k in short:
    r = label(taxa[keep[k]])
    if r:
        cont[r] += 1
if cont:
    print("\nin the short list, by label:")
    for r, n in sorted(cont.items(), key=lambda x: -x[1]):
        print("   %-26s %d" % (r, n))

d = os.path.join(DATA_DIR, "figures")
os.makedirs(d, exist_ok=True)
t = os.path.join(d, "parceiros_coocorrencia.tsv")
with open(t, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["taxon", "rho", "p", "q", "prevalencia", "rotulo_fisiologia"])
    for k in np.argsort(-obs):
        j = keep[k]
        w.writerow([taxa[j], round(float(obs[k]), 4), round(float(p[k]), 5),
                    round(float(q[k]), 5), round(float(prev[j]), 4),
                    label(taxa[j])])
print("\ngravado: %s" % t)

print("\n" + "=" * 100)
print("HOW TO READ")
print("The thermodynamic prediction is that an acceptor partner respires nitrogen")
print("or metal, and NOT be a methanogen. If the top of the list is a reducer of")
print("metal or the N cycle, the two lines converge. If it is a methanogen, the")
print("potential argument is wrong, and that is what gets written.")
print("\nWARNING: co-occurrence is not interaction, not even with environment controlled.")
print("Two organisms may respond to the same unmeasured gradient. This")
print("produces a candidate for FISH or co-culture, never proof of partnership. And the")
print("physiology label comes from the group name: check each one before")
print("citar.")
print("=== TERMINADO: parceiros_coocorrencia.py ===")
