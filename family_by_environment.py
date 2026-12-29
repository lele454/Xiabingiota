#!/usr/bin/env python3
"""Does the cytochrome repertoire track the environment?

The census gave which families each genome carries. biosample_cache.json gives
where each genome came from. Crossing the two is the only ecological analysis
that can be done without new data, and it is the one that answers "so what?".

If the repertoire tracks the environment, the unknown terminal reductase gains
an associated habitat and the list of plausible acceptors shrinks. If it does
not, the repertoire is historical rather than adaptive - and the paper has to
stop implying otherwise.

MAIN TEST: PERMANOVA on the Jaccard distance between genomes, computed from
family presence. One question, one test. That is better than 22 per-family
tests, which with 11 genomes have no power at all and would still pay a
multiplicity correction.

SECONDARY TEST: a per-family Fisher exact test, exploratory. For each one the
script reports the SMALLEST p reachable given the margins. With 11 genomes
almost every test has a minimum above 0.05 - that is, not even a perfect
separation would reach significance. Where that is the case the script says so,
rather than printing a non-significant p that looks like a result.

The environment classification comes from keywords over the BioSample free
text, and the script PRINTS the raw text beside each genome's category. Check
it. To override the classification, write a two-column TSV (genome, category)
and pass it with --map file.tsv.

Usage
  python3 scripts/family_by_environment.py --data-dir DIR
  python3 scripts/family_by_environment.py --data-dir DIR --map my_map.tsv
"""
import csv, itertools, json, math, os, random, sys
from collections import defaultdict

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

args = sys.argv[1:]


def opcao(name, pattern):
    return args[args.index(name) + 1] if name in args else pattern


KEGG_MAP = opcao("--mapa", None)
N_PERMUTATIONS = int(opcao("--perm", "9999"))
posic = [a for a in args if not a.startswith("--")
         and a != KEGG_MAP and a != str(N_PERMUTATIONS)]
random.seed(20261227)

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []
DATA_DIR = next((b for b in DATA_DIR_CANDIDATES if os.path.isdir(b)), None)
if DATA_DIR is None:
    sys.exit("ERROR: data directory not found. Set XIABINGIOTA_DATA or pass --data-dir")
print("Base:", DATA_DIR)

CENSUS = os.path.join(DATA_DIR, "16_heme", "censo_proteinas.tsv")
S1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
CACHE = os.path.join(DATA_DIR, "figures", "biosample_cache.json")

if not os.path.exists(CENSUS):
    sys.exit("ERROR: could not find %s. Run family_census.py first." % CENSUS)

# --------------------------------------------------- presenca per genome
presenca = defaultdict(set)      # family -> {genomes}
genomes = set()
with open(CENSUS, errors="replace") as f:
    for line in csv.DictReader(f, delimiter="\t"):
        fam, g = line["family"].strip(), line["genome"].strip()
        if fam and g:
            presenca[fam].add(g)
            genomes.add(g)
genomes = sorted(genomes)
print("Genomes in the census: %d     families: %d" % (len(genomes), len(presenca)))

# ------------------------------------------------ environment per genome
acesso_de = {}
if os.path.exists(S1):
    with open(S1, errors="replace") as f:
        for line in csv.DictReader(f, delimiter="\t"):
            g = (line.get("Genome") or "").strip()
            a = (line.get("Accession") or "").strip()
            if g and a:
                acesso_de[g] = a

FIELDS = ("isolation_source", "isolation source", "habitat",
          "env_local_scale", "local environmental context",
          "env_medium", "environmental medium",
          "env_broad_scale", "broad-scale environmental context",
          "description")

KEYS = [
    ("sediment", ("sediment", "sediment", "mud", "silt")),
    ("soil", ("soil", "soil", "rhizosphere", "peat", "permafrost")),
    ("freshwater", ("freshwater", "lake", "river", "stream", "groundwater",
                   "aquifer", "pond", "spring water")),
    ("marine", ("marine", "seawater", "ocean", "sea water", "coastal",
                 "hydrothermal", "estuar")),
    ("host-associated", ("gut", "rumen", "feces", "faeces", "host", "intestin",
                    "oral", "skin")),
    ("engineered", ("bioreactor", "digester", "sludge", "wastewater", "reactor",
                "anaerobic digest")),
    ("subsurface", ("subsurface", "deep", "borehole", "well", "mine",
                       "cave", "aquitard")),
]


def classifica(text):
    t = (text or "").lower()
    for rot, palavras in KEYS:
        if any(p in t for p in palavras):
            return rot
    return "not determined"


# The BioSample text is read WHENEVER it exists: it is the declared source of
# each genome, and it is what a reviewer checks against the category. --map wins
# in the category, the provenance is not erased.
amb, cru = {}, {}
if not os.path.exists(CACHE) and not (KEGG_MAP and os.path.exists(KEGG_MAP)):
    sys.exit("ERROR: found neither %s nor --map. Run environment_search.py first."
             % CACHE)
if os.path.exists(CACHE):
    dados = json.load(open(CACHE, errors="replace"))
    for g in genomes:
        a = acesso_de.get(g)
        at = dados.get(a) or dados.get(g) or {}
        baixo = {k.lower(): v for k, v in at.items()} if isinstance(at, dict) else {}
        text = ""
        for c in FIELDS:
            if baixo.get(c):
                text = baixo[c]
                break
        cru[g] = text or "(no environmental field in the BioSample record)"
        amb[g] = classifica(text)

if KEGG_MAP and os.path.exists(KEGG_MAP):
    n_mapa = 0
    with open(KEGG_MAP, errors="replace") as f:
        for ln in f:
            campos = ln.rstrip("\n").split("\t")
            if len(campos) >= 2 and campos[0].strip():
                amb[campos[0].strip()] = campos[1].strip()
                cru.setdefault(campos[0].strip(), "(not in the BioSample cache)")
                n_mapa += 1
    print("Category of %d genomes read from %s" % (n_mapa, KEGG_MAP))
    if os.path.exists(CACHE):
        print("The BioSample text is kept in the table, for checking.")

print("\n" + "=" * 100)
print("ENVIRONMENT per genome  (check the right-hand column against the category)")
print("%-24s %-16s %s" % ("genome", "categoria", "texto do BioSample"))
for g in genomes:
    print("%-24s %-16s %s" % (g[:24], amb.get(g, "not determined"),
                              (cru.get(g) or "")[:52]))

cat = defaultdict(list)
for g in genomes:
    cat[amb.get(g, "not determined")].append(g)
print("\nCategorias: " + ", ".join("%s (%d)" % (k, len(v))
                                   for k, v in sorted(cat.items())))

uteis = {k: v for k, v in cat.items() if k != "not determined"}
if len(uteis) < 2:
    print("\nThere is only one usable category. There is nothing to test: either the genomes come")
    print("all from the same environment type, or the BioSample lacks the field.")
    print("If you know where they came from, pass --map with the classification.")
    sys.exit(0)

target = [g for g in genomes if amb.get(g) != "not determined"]
groups = [amb[g] for g in target]
n = len(target)

# ------------------------------------------------------ Jaccard + PERMANOVA
fams = sorted(presenca, key=lambda x: int(x) if x.isdigit() else 0)
vet = {g: set(f for f in fams if g in presenca[f]) for g in target}


def jaccard(a, b):
    u = len(vet[a] | vet[b])
    return 0.0 if u == 0 else 1.0 - len(vet[a] & vet[b]) / float(u)


D = [[jaccard(a, b) for b in target] for a in target]


def pseudo_f(labels):
    levels = sorted(set(labels))
    a = len(levels)
    if a < 2 or n <= a:
        return None
    sst = sum(D[i][j] ** 2 for i in range(n) for j in range(i + 1, n)) / float(n)
    ssw = 0.0
    for lv in levels:
        idx = [i for i, r in enumerate(labels) if r == lv]
        if len(idx) < 2:
            continue
        ssw += sum(D[i][j] ** 2 for i, j in itertools.combinations(idx, 2)) \
            / float(len(idx))
    ssa = sst - ssw
    if ssw <= 0:
        return None
    return (ssa / (a - 1)) / (ssw / (n - a))


print("\n" + "=" * 100)
print("MAIN TEST: PERMANOVA on the Jaccard distance of the family repertoire")
print("%d genomes with a defined environment, %d categories, %d families"
      % (n, len(set(groups)), len(fams)))
obs = pseudo_f(groups)
if obs is None:
    print("cannot compute: one of the categories holds a single genome.")
else:
    emb = list(groups)
    largest = 0
    for _ in range(N_PERMUTATIONS):
        random.shuffle(emb)
        v = pseudo_f(emb)
        if v is not None and v >= obs:
            largest += 1
    p = (largest + 1) / float(N_PERMUTATIONS + 1)
    print("pseudo-F = %.3f     p = %.4f  (%d permutacoes)" % (obs, p, N_PERMUTATIONS))
    menor_p = 1.0 / (N_PERMUTATIONS + 1)
    if p <= 0.05:
        print("-> The repertoire tracks the environment.")
    else:
        print("-> No signal. Smallest p possible with %d permutations: %.4f"
              % (N_PERMUTATIONS, menor_p))
        print("   With %d genomes the test has little power: absence of signal" % n)
        print("   here does not prove absence of association.")

# ------------------------------------------------- Fisher per family
def fisher2x2(a, b, c, d):
    """p bilateral exato."""
    lin1, lin2 = a + b, c + d
    col1 = a + c
    tot = a + b + c + d

    def pr(x):
        return (math.comb(lin1, x) * math.comb(lin2, col1 - x)
                / float(math.comb(tot, col1)))
    lo = max(0, col1 - lin2)
    hi = min(lin1, col1)
    p0 = pr(a)
    return min(1.0, sum(pr(x) for x in range(lo, hi + 1)
                        if pr(x) <= p0 + 1e-12))


def menor_p_possivel(lin1, lin2, col1):
    tot = lin1 + lin2
    lo, hi = max(0, col1 - lin2), min(lin1, col1)
    return min(fisher2x2(x, lin1 - x, col1 - x, lin2 - (col1 - x))
               for x in range(lo, hi + 1))


print("\n" + "=" * 100)
print("SECONDARY: family against environment, Fisher exact (exploratory)")
print("%-5s %7s %-18s %9s %10s  %s"
      % ("fam", "genom", "categoria+", "p", "p min", "veredicto"))
sec = []
for f in fams:
    tem = [g for g in target if g in presenca[f]]
    if not tem or len(tem) == len(target):
        continue
    best = None
    for lv in sorted(set(groups)):
        a = sum(1 for g in tem if amb[g] == lv)
        b = len(tem) - a
        c = sum(1 for g in target if amb[g] == lv and g not in tem)
        d = len(target) - len(tem) - c
        p = fisher2x2(a, b, c, d)
        if best is None or p < best[1]:
            best = (lv, p, a, b, c, d)
    lv, p, a, b, c, d = best
    pmin = menor_p_possivel(a + b, c + d, a + c)
    vere = ("no power: not even perfect separation would give 0.05"
            if pmin > 0.05 else ("signal" if p <= 0.05 else "nada"))
    sec.append((f, len(tem), lv, p, pmin, vere))
    print("%-5s %7d %-18s %9.4f %10.4f  %s"
          % (f, len(tem), lv, p, pmin, vere))

sem_poder = sum(1 for r in sec if r[4] > 0.05)
if sem_poder:
    print("\n%d of the %d families have no power at all at that n." % (sem_poder, len(sec)))
    print("Do not report their p: report that the design does not test them.")

# ----------------------------------------------------------------- output
d_ = os.path.join(DATA_DIR, "16_heme")
os.makedirs(d_, exist_ok=True)
t = os.path.join(d_, "familia_ambiente.tsv")
with open(t, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["genome", "environment_category", "biosample_text"]
               + ["family_" + x for x in fams])
    for g in genomes:
        w.writerow([g, amb.get(g, "not determined"), cru.get(g, "")]
                   + [1 if g in presenca[x] else 0 for x in fams])
print("\nMatriz: %s" % t)

tj = os.path.join(d_, "familia_ambiente_jaccard.tsv")
with open(tj, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow([""] + target)
    for i, g in enumerate(target):
        w.writerow([g] + ["%.4f" % x for x in D[i]])
print("Distancias: %s" % tj)
print("\n" + "=" * 100)
print("FINISHED.")
