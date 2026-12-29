#!/usr/bin/env python3
"""Is the genome recovered from the Metopus culture the reduced extreme of the
series?

A MAG recovered from an anaerobic ciliate culture may be a symbiont, or it may
be a free-living bacterium from the enrichment. A symbiont's genome shrinks:
fewer genes, fewer pathways, loss of genes the rest of the lineage keeps. If
that genome is the most reduced of the eleven, the hypothesis gains substance.
If it sits in the middle of the distribution, it dies here, which is cheap.

CORRECTING FOR COMPLETENESS IS MANDATORY. These are MAGs; a raw gene count
measures assembly completeness as much as real reduction. Everything here is
divided by completeness before comparison, and the script refuses to compare a
genome with no declared completeness.

LOST CORE is the measure that matters. Instead of an external list of pathways,
the script asks: which KOs are in nearly all the other genomes and missing from
this one? Loss of the lineage's core is the signature of reduction, and it
comes from the data themselves, with no reference database.

With 11 genomes no test has power. The script gives each genome's rank on each
measure and its z score, and says when an extreme rank is expected by chance.
Rank 1 of 11 on several independent measures is evidence; a p-value is not.

Usage
  python3 scripts/genome_reduction.py --data-dir DIR
  python3 scripts/genome_reduction.py --data-dir DIR --focus "G963663545 sp963663545"
"""
import csv, glob, gzip, os, re, statistics, sys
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


FOCO = opcao("--foco", "G963663545 sp963663545")
posic = [a for a in args if not a.startswith("--") and a != FOCO]

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []
DATA_DIR = next((b for b in DATA_DIR_CANDIDATES if os.path.isdir(b)), None)
if DATA_DIR is None:
    sys.exit("ERROR: data directory not found. Set XIABINGIOTA_DATA or pass --data-dir")
print("Base:", DATA_DIR)
print("Focus genome:", FOCO)

S1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
if not os.path.exists(S1):
    sys.exit("ERROR: could not find %s" % S1)


def acha_coluna(campos, *pedacos):
    for c in campos:
        b = c.lower().replace("_", " ").replace("%", "")
        if any(p in b for p in pedacos):
            return c
    return None


def as_float(v):
    if v is None:
        return None
    m = re.search(r"-?\d+(?:[.,]\d+)?", str(v).replace(",", "."))
    return float(m.group()) if m else None


rows, campos = [], None
with open(S1, errors="replace") as f:
    r = csv.DictReader(f, delimiter="\t")
    campos = r.fieldnames or []
    for line in r:
        if (line.get("Phylum") or "").strip() == "Xiabingiota":
            rows.append(line)
if not rows:
    sys.exit("ERROR: no Xiabingiota row in Table_S1.")

c_gen = acha_coluna(campos, "genome", "genome") or "Genome"
c_acc = acha_coluna(campos, "accession", "acesso") or "Accession"
c_cmp = acha_coluna(campos, "completeness", "completeness", "complet")
c_con = acha_coluna(campos, "contamination", "contamination", "contam")
c_tam = acha_coluna(campos, "size", "size", "length", "mb", "bp")
print("\nColunas usadas da Table_S1:")
for rot, c in (("genome", c_gen), ("acesso", c_acc), ("completeness", c_cmp),
               ("contamination", c_con), ("size", c_tam)):
    print("   %-14s %s" % (rot, c if c else "could not find"))
if not c_cmp:
    sys.exit("ERROR: with no completeness column, MAGs cannot be compared.\n"
             "      Add it to Table_S1 or the comparison is invalid.")

# --------------------------------------------------- proteins per genome
def conta_proteinas(acc):
    for p in ("**/%s*.faa" % acc, "**/%s*.faa.gz" % acc):
        h = glob.glob(os.path.join(DATA_DIR, p), recursive=True)
        if h:
            path = sorted(h, key=len)[0]
            open_maybe_gzip = gzip.open if path.endswith(".gz") else open
            with open_maybe_gzip(path, "rt", errors="replace") as f:
                return sum(1 for ln in f if ln.startswith(">"))
    return None


# ----------------------------------------------------------- KO per genome
def carrega_ko():
    """genome -> set of KOs. Looks for ko_presence.tsv, else the annotation."""
    for pattern in ("**/ko_presence.tsv", "**/ko_presenca.tsv"):
        for t in glob.glob(os.path.join(DATA_DIR, pattern), recursive=True):
            with open(t, errors="replace") as f:
                r = csv.reader(f, delimiter="\t")
                header = next(r, None)
                if not header:
                    continue
                cols = {i: c for i, c in enumerate(header) if re.search(r"sp\d+", c)}
                if not cols:
                    continue
                ko_por = defaultdict(set)
                for lin in r:
                    if not lin:
                        continue
                    ko = lin[0].strip()
                    if not re.match(r"^K\d{5}$", ko):
                        continue
                    for i, c in cols.items():
                        if i < len(lin) and str(lin[i]).strip() not in ("", "0",
                                                                        "NA", "-"):
                            ko_por[c].add(ko)
                if ko_por:
                    print("KOs read from %s (%d columns)"
                          % (os.path.basename(t), len(cols)))
                    return ko_por
    for t in glob.glob(os.path.join(DATA_DIR, "**", "annotation_*.tsv"),
                       recursive=True):
        ko_por = defaultdict(set)
        with open(t, errors="replace") as f:
            for line in csv.DictReader(f, delimiter="\t"):
                g = (line.get("species") or line.get("genome") or "").strip()
                ko = (line.get("KO") or line.get("ko") or "").strip()
                if g and re.match(r"^K\d{5}$", ko):
                    ko_por[g].add(ko)
        if ko_por:
            print("KO lidos de %s" % os.path.basename(t))
            return ko_por
    return {}


ko_por = carrega_ko()


def casa_ko(genome):
    if genome in ko_por:
        return ko_por[genome]
    m = re.search(r"sp(\d+)", genome)
    if m:
        for k in ko_por:
            if m.group(1) in k:
                return ko_por[k]
    return set()


# -------------------------------------------------------- families of the census
fam_por = defaultdict(set)
CENSUS = os.path.join(DATA_DIR, "16_heme", "censo_proteinas.tsv")
if os.path.exists(CENSUS):
    with open(CENSUS, errors="replace") as f:
        for line in csv.DictReader(f, delimiter="\t"):
            fam_por[line["genome"].strip()].add(line["family"].strip())

# ---------------------------------------------------------------- medidas
dados = []
for line in rows:
    g = (line.get(c_gen) or "").strip()
    a = (line.get(c_acc) or "").strip()
    comp = as_float(line.get(c_cmp))
    if not g or not comp or comp <= 0:
        print("WARNING: %s has no completeness; left out of the comparison." % (g or a))
        continue
    if comp <= 1.5:
        comp *= 100.0            # came through as a fraction
    np_ = conta_proteinas(a)
    size = as_float(line.get(c_tam)) if c_tam else None
    if size and size < 100:
        size *= 1e6               # veio em Mb
    kos = casa_ko(g)
    dados.append({
        "genome": g, "completeness": comp,
        "contamination": as_float(line.get(c_con)) if c_con else None,
        "prot": np_, "prot_corr": (np_ / comp * 100) if np_ else None,
        "tam": size, "tam_corr": (size / comp * 100) if size else None,
        "ko": len(kos), "ko_corr": (len(kos) / comp * 100) if kos else None,
        "kos": kos, "families": len(fam_por.get(g, ()))})
if len(dados) < 4:
    sys.exit("ERROR: too few genomes with completeness to compare.")

# lost core: a KO in nearly all the others and absent in this one
n = len(dados)
limiar = max(2, n - 3)
for d in dados:
    outros = [x for x in dados if x is not d and x["kos"]]
    if not outros or not d["kos"]:
        d["nucleo_perdido"] = None
        continue
    cont = defaultdict(int)
    for x in outros:
        for k in x["kos"]:
            cont[k] += 1
    core = set(k for k, v in cont.items() if v >= limiar)
    d["nucleo_perdido"] = len(core - d["kos"])
    d["nucleo_tam"] = len(core)

MEASURES = [("tam_corr", "size corrected (bp)", False),
           ("prot_corr", "proteins corrected", False),
           ("ko_corr", "KO distintos corrigidos", False),
           ("nucleo_perdido", "lineage core lost", True),
           ("families", "cytochrome families", False)]

print("\n" + "=" * 104)
print("MEASURES per genome  (corr = divided by completeness)")
print("%-24s %6s %6s %9s %8s %7s %8s %5s"
      % ("genome", "compl", "contam", "tam_corr", "prot_c", "KO_c",
         "nuc_perd", "fam"))
for d in sorted(dados, key=lambda x: x["prot_corr"] or 9e9):
    stamp = "  <<<" if d["genome"] == FOCO else ""
    print("%-24s %6.1f %6s %9s %8s %7s %8s %5d%s"
          % (d["genome"][:24], d["completeness"],
             "%.1f" % d["contamination"] if d["contamination"] is not None else "-",
             "%.0f" % d["tam_corr"] if d["tam_corr"] else "-",
             "%.0f" % d["prot_corr"] if d["prot_corr"] else "-",
             "%.0f" % d["ko_corr"] if d["ko_corr"] else "-",
             "%d" % d["nucleo_perdido"] if d["nucleo_perdido"] is not None else "-",
             d["families"], stamp))

target = next((d for d in dados if d["genome"] == FOCO), None)
print("\n" + "=" * 104)
if target is None:
    print("The focus genome (%s) is not in the comparison." % FOCO)
    print("Use --focus with the exact name in the 'genome' column above.")
    sys.exit(0)

print("RANK OF THE FOCUS GENOME")
print("%-30s %10s %8s %9s %s"
      % ("medida", "value", "posto", "escore z", "leitura"))
extremos = 0
testaveis = 0
for ch, rot, maior_e_reduzido in MEASURES:
    vals = [(d["genome"], d[ch]) for d in dados if d.get(ch) is not None]
    if len(vals) < 4 or target.get(ch) is None:
        print("%-30s %10s %8s %9s %s" % (rot, "-", "-", "-", "no data"))
        continue
    testaveis += 1
    ordenado = sorted(vals, key=lambda kv: -kv[1] if maior_e_reduzido else kv[1])
    posto = [k for k, v in ordenado].index(target["genome"]) + 1
    nums = [v for k, v in vals]
    dp = statistics.pstdev(nums)
    z = (target[ch] - statistics.mean(nums)) / dp if dp > 0 else 0.0
    if posto == 1:
        extremos += 1
    leitura = ("most reduced of the series" if posto == 1
               else "posto %d de %d" % (posto, len(vals)))
    print("%-30s %10.0f %8d %9.2f %s"
          % (rot, target[ch], posto, z, leitura))

print("\n" + "=" * 104)
print("VERDICT")
if testaveis == 0:
    print("no measure can be computed. Check Table_S1.")
else:
    print("Rank 1 on %d of the %d measures." % (extremos, testaveis))
    acaso = (1.0 / len(dados)) ** extremos if extremos else 1.0
    if extremos >= 3:
        print("The measures are not independent (a smaller genome has fewer genes and")
        print("fewer KOs by construction), so do not multiply the probabilities.")
        print("Even so, rank 1 on %d measures is consistent with reduction." % extremos)
        print("-> The symbiont hypothesis survives. Next step: look at WHICH")
        print("   core KOs it has lost; if they are biosynthetic, it is a symbiont.")
    elif extremos == 0:
        print("is not o extremo em none medida (acaso puro daria %.2f)." % acaso)
        print("-> The symbiont hypothesis does NOT hold. The MAG is most likely")
        print("   a free-living bacterium from the enrichment. Do not write symbiosis.")
    else:
        print("Extreme on few measures; ambiguous. With 11 genomes that settles nothing.")

if target.get("nucleo_perdido"):
    outros = [x for x in dados if x is not target and x["kos"]]
    cont = defaultdict(int)
    for x in outros:
        for k in x["kos"]:
            cont[k] += 1
    perdidos = sorted(k for k, v in cont.items()
                      if v >= limiar and k not in target["kos"])
    print("\nCore KOs absent from this genome (%d of %d), for you to look at:"
          % (len(perdidos), target.get("nucleo_tam", 0)))
    for i in range(0, min(len(perdidos), 60), 12):
        print("   " + " ".join(perdidos[i:i + 12]))
    if len(perdidos) > 60:
        print("   ... %d more in the TSV" % (len(perdidos) - 60))

d_ = os.path.join(DATA_DIR, "16_heme")
os.makedirs(d_, exist_ok=True)
t = os.path.join(d_, "reducao_genomica.tsv")
with open(t, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["genome", "completeness", "contamination", "size_bp",
                "size_corrected", "proteins", "proteins_corrected",
                "KO_distinct", "KO_corrected", "lineage_core_lost",
                "cytochrome_families"])
    for d in dados:
        w.writerow([d["genome"], d["completeness"], d["contamination"], d["tam"],
                    d["tam_corr"], d["prot"], d["prot_corr"], d["ko"],
                    d["ko_corr"], d["nucleo_perdido"], d["families"]])
print("\nTabela: %s" % t)
print("\n" + "=" * 104)
print("FINISHED.")
