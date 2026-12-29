#!/usr/bin/env python3
"""Is the extracellular electron transfer toolkit in the cytochrome operons?

Metals and humics both require EET and tend to use the same machinery, so the
question is not only "which cytochrome" but "what else is in the locus". This
script scans the cytochrome clusters for the families associated with EET and
counts them PER GENOME, not per occurrence.

It looks for three things:

1. IN THE LOCUS. Neighbours of the cytochromes, within 5 genes on the same
   contig, classified into the EET families: flavin shuttle, type IV pilus,
   cytochrome c maturation, multicopper oxidase, exopolysaccharide,
   outer-membrane porin, quinol dehydrogenase.

2. IN THE GENOME. The same families anywhere, in both phyla, which separates
   "the phylum has it" from "it sits beside the cytochromes".

3. LOOP GEOMETRY. The spacing between motifs IS the length of the loop between
   haems, and it sets the haem-to-haem distance. Compared with MtrA, whose
   residues per haem is 30.4.

Solvent exposure of the haem does NOT come from here: that needs a structure,
and folding predictors do not model haem. The script says which proteins would
be worth the effort of modelling.

Usage
  python3 scripts/eet_toolkit.py --data-dir DIR
"""
import csv, glob, gzip, os, re, sys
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
print("Base:", DATA_DIR)

MIN_HAEMS = 4
WINDOW = 5
CXXCH = re.compile(r"(?=(C..CH))")

# family -> (KOs, words in the definition)
FAMILIES = {
    "flavina (lancadeira)": (
        {"K00794", "K00793", "K11752", "K22912", "K20861", "K01497", "K14652"},
        r"riboflavin|\bFAD synthetase\b|\bFMN\b|flavin.{0,20}(?:transport|export)"),
    "pilus tipo IV": (
        {"K02650", "K02652", "K02653", "K02662", "K02654", "K02666"},
        r"type IV pilus|\bpilin\b|\bfimbrial\b|\bPilA\b|\bPilQ\b"),
    "Cytochrome c maturation": (
        {"K02197", "K02198", "K02199", "K02200", "K06196", "K07399", "K02193"},
        r"cytochrome c.{0,12}(?:maturation|biogenesis)|thiol:disulfide"),
    "oxidase multicobre": (
        {"K14588", "K12262", "K05810"},
        r"multicopper oxidase|cuprous oxidase|\bCotA\b"),
    "Exopolysaccharide": (
        set(),
        r"exopolysaccharide|polysaccharide export|\bWza\b|\bcapsul"),
    "Outer membrane porin": (
        {"K02014", "K07277", "K03286"},
        r"outer membrane.{0,30}(?:porin|channel|beta-barrel)|\bBamA\b|\bLptD\b|\bOmpA\b|\bOmpF\b"),
    "Quinol dehydrogenase": (
        {"K15876", "K02826", "K08738"},
        r"\bNrfH\b|\bNapC\b|\bCymA\b|quinol dehydrogenase|cytochrome c nitrite"),
    "Disulfide reductase": (
        {"K26960", "K05838", "K08364"},
        r"disulfide reductase|bacillithiol|mycothiol"),
}


s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
if not os.path.exists(s1):
    sys.exit("ERROR: could not find Table_S1_genomes.tsv")
phylum, name = {}, {}
with open(s1) as f:
    for line in csv.DictReader(f, delimiter="\t"):
        a = (line.get("Accession") or "").strip()
        if a:
            phylum[a] = (line.get("Phylum") or "").strip()
            name[a] = (line.get("Genome") or "").strip()
XIABINGIOTA = [a for a in phylum if phylum[a] == "Xiabingiota"]

# --- annotation by index ------------------------------------------------
anot = defaultdict(dict)
for p in sorted(glob.glob(os.path.join(DATA_DIR, "15_functional_profile",
                                       "annotation_*.tsv"))):
    with open(p, errors="replace") as f:
        header = [c.strip().lower() for c in f.readline().rstrip("\n").split("\t")]
        ip = header.index("protein") if "protein" in header else 0
        ik = header.index("ko") if "ko" in header else None
        idf = header.index("definition") if "definition" in header else None
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if len(c) <= ip:
                continue
            m = re.match(r"(GC[AF]_\d+\.\d+)__(\d+)$", c[ip].strip())
            if not m:
                continue
            anot[m.group(1)][int(m.group(2))] = (
                (c[ik].strip() if ik is not None and len(c) > ik else ""),
                (c[idf].strip() if idf is not None and len(c) > idf else ""))
print("annotation: %d genomes" % len(anot))


def classifica(ko, df):
    out = []
    for fam, (kos, txt) in FAMILIES.items():
        if (ko and ko in kos) or (df and re.search(txt, df, re.I)):
            out.append(fam)
    return out


def read_metadata(acc):
    for p in ("**/%s*.faa" % acc, "**/%s*.faa.gz" % acc):
        h = glob.glob(os.path.join(DATA_DIR, p), recursive=True)
        if h:
            path = sorted(h, key=len)[0]
            break
    else:
        return
    open_maybe_gzip = gzip.open if path.endswith(".gz") else open
    idx, header, buf = -1, None, []
    with open_maybe_gzip(path, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                if header:
                    yield idx, header, "".join(buf).replace("*", "")
                idx += 1
                header, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if header:
        yield idx, header, "".join(buf).replace("*", "")


# --- 1 and 3: cytochromes, clusters, loops ------------------------------
no_locus = defaultdict(set)      # family -> genomes
no_genoma = defaultdict(lambda: defaultdict(set))   # phylum -> family -> genomes
alcas = []
detail = []

for acc in sorted(phylum, key=lambda x: (phylum[x] != "Xiabingiota", name[x])):
    reg = list(read_metadata(acc))
    if not reg:
        continue
    d = anot.get(acc, {})
    # posicao no contig
    info = {}
    for idx, header, seq in reg:
        m = re.match(r"(.+)_(\d+)$", header)
        info[idx] = (m.group(1) if m else header, int(m.group(2)) if m else 0, seq)
    cit_idx = [i for i, (_c, _g, s) in info.items()
               if len(CXXCH.findall(s)) >= MIN_HAEMS]
    # families anywhere in the genome
    for i, (ko, df) in d.items():
        for fam in classifica(ko, df):
            no_genoma[phylum[acc]][fam].add(acc)
    if acc not in XIABINGIOTA:
        continue
    # the cytochromes' neighbourhood
    por_contig = defaultdict(list)
    for i, (c, g, _s) in info.items():
        por_contig[c].append((g, i))
    for c in por_contig:
        por_contig[c].sort()
    for i in cit_idx:
        contig, gene, seq = info[i]
        pos = [m.start() for m in CXXCH.finditer(seq)]
        if len(pos) >= 2:
            esp = [b - a for a, b in zip(pos, pos[1:])]
            alcas.append({"genome": name[acc], "hemes": len(pos),
                          "aa_por_heme": len(seq) / float(len(pos)),
                          "esp_mediano": sorted(esp)[len(esp) // 2]})
        for g2, j in por_contig[contig]:
            if j == i or abs(g2 - gene) > WINDOW:
                continue
            ko, df = d.get(j, ("", ""))
            for fam in classifica(ko, df):
                no_locus[fam].add(acc)
                if len(detail) < 40:
                    detail.append((name[acc], fam, ko or "-", df[:38]))

# --- 2: the sister can ONLY be read from ko_presence (the annotation has 11)
# the path was fixed at 15_functional_profile/, and if the file sat in
# another directory, the WARNING fired and the sister column came out all zeros in silence.
# Now it searches, preferring the historical directory.
import glob as _glob
_cands = [os.path.join(DATA_DIR, "15_functional_profile", "ko_presence.tsv")]
_cands += sorted(_glob.glob(os.path.join(DATA_DIR, "**", "ko_presence.tsv"),
                            recursive=True), key=len)
kp = next((c for c in _cands if os.path.exists(c)), _cands[0])
pres_fam = defaultdict(lambda: defaultdict(set))
if os.path.exists(kp):
    print("ko_presence: %s" % kp)
    def keys(a):
        ks = {a, name.get(a, "")}
        m = re.match(r"GC[AF]_(\d+)\.\d+", a)
        if m:
            dd = m.group(1).lstrip("0")
            ks |= {"GCA-" + dd, "GCA_" + dd}
        return {k for k in ks if k}
    mp = {}
    for a in phylum:
        for k in keys(a):
            mp.setdefault(k, a)
    todos_kos = set()
    for kos, _t in FAMILIES.values():
        todos_kos |= kos
    with open(kp, errors="replace") as f:
        cabk = [c.strip() for c in f.readline().rstrip("\n").split("\t")]
        colk = {i: mp[c] for i, c in enumerate(cabk) if c in mp}
        _por_filo = defaultdict(int)
        for _i, _a in colk.items():
            _por_filo[phylum.get(_a, "?")] += 1
        print("columns matched: %s" % (", ".join(
            "%s %d" % (f_, n_) for f_, n_ in sorted(_por_filo.items()))
            or "none"))
        if not _por_filo.get("Delongbacteria"):
            print("WARNING: no Delongbacteria column matched the header.")
            print("       The sister column will come out ALL ZEROS. The header has: %s"
                  % ", ".join(cabk[1:6]))
        ikk = next((i for i, c in enumerate(cabk)
                    if c.lower() in ("ko", "kegg", "ko_id")), 0)
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if len(c) <= ikk:
                continue
            ko = c[ikk].strip()
            if ko not in todos_kos:
                continue
            fams = [fam for fam, (kos, _t) in FAMILIES.items() if ko in kos]
            for i, acc in colk.items():
                if len(c) > i and c[i].strip():
                    try:
                        if float(c[i]) >= 1.0:
                            for fam in fams:
                                pres_fam[phylum[acc]][fam].add(acc)
                    except ValueError:
                        pass
    print("ko_presence: %d genomes read"
          % len({a for f_ in pres_fam for fam in pres_fam[f_]
                 for a in pres_fam[f_][fam]}))
else:
    print("WARNING: no ko_presence.tsv; the sister column stays empty.")

print("\n" + "=" * 104)
print("EET TOOLKIT: IN THE CYTOCHROME LOCUS AGAINST IN THE GENOME")
print("(locus and Xiab-in-genome come from the annotation, which holds Xiabingiota only;")
print(" the per-KO columns come from ko_presence, which holds all 22)")
print("%-26s %14s %16s %18s"
      % ("family", "no locus", "Xiab in the genome", "Delong in the genome"))
for fam in FAMILIES:
    nd_ko = len(pres_fam["Delongbacteria"].get(fam, ()))
    nx_ko = len(pres_fam["Xiabingiota"].get(fam, ()))
    has_ko = bool(FAMILIES[fam][0])
    print("%-26s %9d de %2d %11d de %2d %13s"
          % (fam, len(no_locus.get(fam, ())), len(XIABINGIOTA),
             len(no_genoma["Xiabingiota"].get(fam, ())), len(XIABINGIOTA),
             ("%d de %d (KO: Xiab %d)" % (nd_ko, sum(1 for a in phylum
              if phylum[a] == "Delongbacteria"), nx_ko)) if has_ko
             else "text only"))

if detail:
    print("\n  exemplos no locus:")
    for g, fam, ko, df in detail[:14]:
        print("     %-24s %-24s %-9s %s" % (g[:24], fam[:24], ko, df))

print("\n" + "=" * 104)
print("LOOP GEOMETRY BETWEEN HAEMS  (MtrA: 30.4 aa per haem)")
if alcas:
    faixas = [(">= 20 haems", lambda r: r["hemes"] >= 20),
              ("10 a 19", lambda r: 10 <= r["hemes"] < 20),
              ("4 a 9", lambda r: r["hemes"] < 10)]
    print("%-14s %5s %12s %16s" % ("classe", "n", "aa/heme", "espaco mediano"))
    for rot, filtro in faixas:
        sub = [r for r in alcas if filtro(r)]
        if sub:
            a = sorted(r["aa_por_heme"] for r in sub)
            e = sorted(r["esp_mediano"] for r in sub)
            print("%-14s %5d %12.1f %16d"
                  % (rot, len(sub), a[len(a) // 2], e[len(e) // 2]))
    g = [r for r in alcas if r["hemes"] >= 20]
    if g:
        print("\n  proteins that would be worth modelling structurally (largest, shortest loop):")
        for r in sorted(g, key=lambda x: x["esp_mediano"])[:5]:
            print("     %-26s %3d haems, median spacing %d aa"
                  % (r["genome"][:26], r["hemes"], r["esp_mediano"]))

d_ = os.path.join(DATA_DIR, "16_heme")
os.makedirs(d_, exist_ok=True)
t = os.path.join(d_, "toolkit_eet.tsv")
with open(t, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["family", "genomas_no_locus", "genomas_Xiabingiota",
                "genomas_Delongbacteria"])
    for fam in FAMILIES:
        # the sister column came from in_genome, which comes from the annotation and holds only
        # Xiabingiota: gave zero in every family. The right source is
        # pres_fam, from ko_presence, which is the same as the printed table uses.
        has_ko = bool(FAMILIES[fam][0])
        w.writerow([fam, len(no_locus.get(fam, ())),
                    len(no_genoma["Xiabingiota"].get(fam, ())),
                    len(pres_fam["Delongbacteria"].get(fam, ()))
                    if has_ko else "NA"])
print("\ngravado: %s" % t)

print("\n" + "=" * 104)
print("HOW TO READ")
print("A family present in the GENOME but not in the LOCUS: the phylum has the part, but it")
print("is not coupled to the cytochromes, and coupling is what the hypothesis of")
print("EET needs. Present in the locus across several genomes: a real module.")
print("\nFlavin matters because Shewanella secretes flavin as a shuttle to")
print("reduce metal at a distance. Riboflavin was already in the study as a control")
print("of a module; here it stops being a control and becomes a candidate.")
print("\nHAEM EXPOSURE DOES NOT COME FROM HERE. That needs a structure, and a predictor of")
print("folding does not model haem: a model of a 40-haem protein says nothing about")
print("which sit on the surface. What can be claimed from the sequence is the")
print("the loop length, which sets the haem-to-haem distance, and the topology from the")
print("the signal peptide. The list above says which proteins would be worth the effort.")
print("=== TERMINADO: toolkit_eet.py ===")
