#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""The metabolic overview figure: tree, metabolic dot matrix and side bars, after
the layout of Sheridan et al. 2022.

Rows    : the 11 Xiabingiota genomes plus the 11 of the sister phylum
          (UBA4055/Delongbacteria), in the order of the final phylogeny
          (LG+C60+F+G by PMSF).
Columns : five blocks - tetrapyrrole synthesis, haem use, respiration, central
          carbon, biosynthesis (with riboflavin as a control).
Bars    : genome size, protein count, multi-haem cytochromes, exported
          peptidases.

Everything comes from tables already written by the earlier steps. No value is
taken from memory. Figure text in English. PDF output, Type 42 fonts, no title
and no overlaid text - the caption goes in the body of the manuscript.

Which exported enzymes to count is set by ENZYME_CLASS near the top of the
file; see the comment there, because exported_degradation.tsv mixes peptidases,
other degradative hydrolases, and envelope genes that degrade nothing.

Usage
  python3 scripts/figure_metabolism.py --data-dir DIR
"""

import os
import re, sys, re, gzip, glob, math, signal

# --------------------------------------------------------------------------
# 0. Caminhos
# --------------------------------------------------------------------------
from common import data_dir

_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()


DATA_DIR = str(_DATA) if _DATA else ""

FIG_DIR = os.path.join(DATA_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)
SUPP_DIR = os.path.join(DATA_DIR, "supplementary")
os.makedirs(SUPP_DIR, exist_ok=True)
OUT_DIR = os.path.join(FIG_DIR, "Figure_2.pdf")
TABLE_PATH = os.path.join(SUPP_DIR, "Figure_2_data.tsv")


def find_first(*cands):
    """The first path that exists, wildcards allowed."""
    for c in cands:
        p = c if os.path.isabs(c) else os.path.join(DATA_DIR, c)
        hits = sorted(glob.glob(p))
        if hits:
            return hits[0]
    return None


F_MOD = find_first("15_functional_profile/modules.tsv")
F_KO = find_first("15_functional_profile/ko_presence.tsv")
F_MH = find_first("15_functional_profile/multiheme_CAIWAD01.tsv")
F_DEG = find_first("15_functional_profile/exported_degradation.tsv")
F_HEME = find_first("16_heme/heme_genes.tsv")
F_TAXA = find_first("09_phylogeny/taxa.tsv", "taxa.tsv", "*/taxa.tsv")
F_META = find_first("00_gtdb_metadata/bac120_metadata.tsv.gz",
              "*/bac120_metadata.tsv.gz", "bac120_metadata.tsv.gz",
              os.path.join(os.path.dirname(DATA_DIR),
                           "filos_candidatos_genomica_comparativa",
                           "00_gtdb_metadata", "bac120_metadata.tsv.gz"),
              os.path.join(os.path.dirname(DATA_DIR), "*/00_gtdb_metadata/bac120_metadata.tsv.gz"))
F_TREE = find_first("12_final_phylogeny/gtdb_bac120_final.treefile",
              "12_final_phylogeny/*_final.treefile",
              "09_phylogeny/gtdb_bac120.treefile")

print("\nArquivos encontrados:")
for name, p in [("modules.tsv", F_MOD), ("ko_presence.tsv", F_KO),
                ("multiheme", F_MH), ("exported_degradation", F_DEG),
                ("heme_genes.tsv", F_HEME), ("taxa.tsv", F_TAXA),
                ("metadata GTDB", F_META), ("final tree", F_TREE)]:
    print("  %-22s %s" % (name, p if p else "*** could not find ***"))

missing = [n for n, p in [("modules.tsv", F_MOD), ("heme_genes.tsv", F_HEME),
                         ("tree", F_TREE)] if p is None]
if missing:
    sys.exit("\nERROR: without " + ", ".join(missing) + " cannot montar a figura.")

try:
    import pandas as pd
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
except ImportError as e:
    sys.exit("ERROR: a package is missing (%s). Install it with:\n"
             "  pip3 install --user pandas matplotlib" % e.name)

# --------------------------------------------------------------------------
# 1. The 22 genomes
# --------------------------------------------------------------------------
PHYLUM_GENOMES = ["BS150m-G50 sp964501185", "BS150m-G50 sp964517435", "CAIWAD01 sp020726405",
       "CAIWAD01 sp030685015", "CAIWAD01 sp041675285", "CAIWAD01 sp903910645",
       "CAYFPS01 sp964345075", "CAZMSD01 sp964568855", "G963663545 sp963663545",
       "JACKCN01 sp020634015", "JAUIFJ01 sp030429345"]
SISTER_GENOMES = ["GCA-2742935 sp002742935", "JAFGUZ01 sp016938275", "SLFX01 sp007124045",
       "UBA12480 sp003477045", "UBA12480 sp029559475", "UBA12480 sp937873545",
       "UBA4055 sp002382735", "UBA4055 sp003252515", "UBA4055 sp036721445",
       "UBA4055 sp964648295", "WTAK01 sp016937995"]
ALL_GENOMES = PHYLUM_GENOMES + SISTER_GENOMES

# --------------------------------------------------------------------------
# 2. Tables
# --------------------------------------------------------------------------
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


mod = pd.read_csv(F_MOD, sep="\t")
NAMES = load_names(DATA_DIR)


def rot(g):
    return NAMES.get(g, g)

heme = pd.read_csv(F_HEME, sep="\t")
for d in (mod, heme):
    falt = [c for c in ALL_GENOMES if c not in d.columns]
    if falt:
        sys.exit("ERROR: columns missing from a table: %s" % falt[:3])
heme[ALL_GENOMES] = heme[ALL_GENOMES].apply(pd.to_numeric, errors="coerce").fillna(0.0)
mod_i = mod.set_index("module")

# ko_presence.tsv: the layout is not known in advance, so be tolerant
KO = None
if F_KO:
    k = pd.read_csv(F_KO, sep="\t")
    candidates = [c for c in k.columns if c.lower() in ("ko", "ko_id", "kegg", "knum")]
    if candidates and all(c in k.columns for c in ALL_GENOMES):
        KO = k.set_index(candidates[0])[ALL_GENOMES].apply(pd.to_numeric, errors="coerce").fillna(0)
    elif all(c in k.columns for c in ALL_GENOMES):          # the first column is the KO
        KO = k.set_index(k.columns[0])[ALL_GENOMES].apply(pd.to_numeric, errors="coerce").fillna(0)
    else:
        print("\nWARNING: could not make sense of the ko_presence.tsv layout.")
        print("       Cabecalho:", list(k.columns)[:8], "...")
        print("       The KO columns (complexes I-III, bd, Nrf) will come out empty.")
if KO is None:
    print("\nWARNING: no usable ko_presence.tsv; the KO-based columns stay empty.")

# --------------------------------------------------------------------------
# 3. Column values (0 to 1; -1 = no data)
# --------------------------------------------------------------------------
STRONG = 1.0          # bitscore over threshold that counts as present


def by_module(m):
    if m not in mod_i.index:
        return {g: -1.0 for g in ALL_GENOMES}
    r = mod_i.loc[m]
    n = float(r["steps"])
    return {g: min(float(r[g]) / n, 1.0) for g in ALL_GENOMES}


def by_haem(kos):
    sub = heme[heme.KO.isin(kos)]
    if sub.empty:
        return {g: 0.0 for g in ALL_GENOMES}
    return {g: 1.0 if (sub[g] >= STRONG).any() else 0.0 for g in ALL_GENOMES}


def by_ko(kos, minimum=1):
    """Fraction of the KO set that is present; minimum = how many make it 1.0."""
    if KO is None:
        return {g: -1.0 for g in ALL_GENOMES}
    sub = KO.reindex(kos).fillna(0)
    out = {}
    for g in ALL_GENOMES:
        n = int((sub[g] > 0).sum())
        out[g] = min(n / float(minimum), 1.0)
    return out


NUO = ["K00330", "K00331", "K00332", "K00333", "K00334", "K00335", "K00336",
       "K00337", "K00338", "K00339", "K00340", "K00341", "K00342", "K00343"]
SDH = ["K00234", "K00235", "K00236", "K00237", "K00239", "K00240", "K00241", "K00242"]
PET = ["K02634", "K02635", "K02636", "K03886", "K03887", "K03888"]
BD = ["K00425", "K00426", "K22501"]

COLUMNS = [
    # (block, label, values)
    ("Tetrapyrrole synthesis", "ALA synthesis (hemA/hemL)", by_haem(["K02492", "K01845", "K00643"])),
    ("Tetrapyrrole synthesis", "Porphobilinogen synthase (hemB)", by_haem(["K01698"])),
    ("Tetrapyrrole synthesis", "Hydroxymethylbilane synthase (hemC)", by_haem(["K01749"])),
    ("Tetrapyrrole synthesis", "Uroporphyrinogen-III synthase (hemD)", by_haem(["K01719"])),
    ("Tetrapyrrole synthesis", "Uroporphyrinogen decarboxylase (hemE)", by_haem(["K01599"])),
    ("Tetrapyrrole synthesis", "Protoporphyrinogen oxidase", by_haem(["K00230", "K00231", "K02495", "K08973"])),
    ("Tetrapyrrole synthesis", "Ferrochelatase", by_haem(["K01772"])),
    ("Tetrapyrrole synthesis", "Siroheme biosynthesis", by_module("M00846")),
    ("Tetrapyrrole synthesis", "Cobalamin biosynthesis", by_module("M00122")),

    ("Haem utilization", "Cytochrome c maturation", by_haem(["K06196", "K02199", "K07399"])),
    ("Haem utilization", "Haem O synthase", by_haem(["K02257"])),
    ("Haem utilization", "Multihaem cytochromes (4+ haems)", None),      # preenchido adiante
    ("Haem utilization", "Nitrite reductase NrfA", by_ko(["K03385"])),
    ("Haem utilization", "NrfH / NrfB", by_ko(["K15876", "K04013"])),
    ("Haem utilization", "Octahaem cytochrome", by_ko(["K10535"])),

    ("Respiration", "Complex I (nuo, 14 subunits)", by_ko(NUO, minimum=10)),
    ("Respiration", "Complex II (succinate dehydrogenase)", by_ko(SDH, minimum=3)),
    ("Respiration", "Complex III (bc1 / alternative)", by_ko(PET, minimum=2)),
    ("Respiration", "Cytochrome c oxidase (aa3)", by_module("M00155")),
    ("Respiration", "Cytochrome c oxidase (cbb3)", by_module("M00156")),
    ("Respiration", "Cytochrome bd oxidase", by_ko(BD, minimum=1)),
    ("Respiration", "F-type ATP synthase", by_module("M00157")),

    ("Central carbon", "Glycolysis", by_module("M00001")),
    ("Central carbon", "TCA cycle", by_module("M00009")),
    ("Central carbon", "Glyoxylate cycle", by_module("M00012")),
    ("Central carbon", "Methylcitrate cycle", by_module("M00982")),
    ("Central carbon", "beta-Oxidation", by_module("M00086")),

    ("Biosynthesis", "Lysine (DAP aminotransferase)", by_module("M00527")),
    ("Biosynthesis", "Threonine", by_module("M00018")),
    ("Biosynthesis", "Thiamine", by_module("M00127")),
    ("Biosynthesis", "Riboflavin", by_module("M00125")),
]

# --------------------------------------------------------------------------
# 4. Side bars: genome size, protein count, multi-haem cytochromes
# --------------------------------------------------------------------------
# 4a. accession <-> label
def pick_column(cols, *preferidas):
    """First column whose name matches exactly, in order of preference."""
    baixo = {c.lower(): c for c in cols}
    for p in preferidas:
        if p in baixo:
            return baixo[p]
    return None


acc, by_accession = {}, {}          # species -> accession and accession -> species
sources = []


def register(a, s):
    a = str(a).replace("RS_", "").replace("GB_", "").strip()
    s = str(s).strip()
    if s not in ALL_GENOMES or not re.match(r"^GC[AF]_\d+", a):
        return
    acc.setdefault(s, a)
    by_accession.setdefault(a, s)


# 1. exported_degradation.tsv: has accession and species, and covers both phyla
if F_DEG:
    try:
        d0 = pd.read_csv(F_DEG, sep="\t")
        ca = pick_column(d0.columns, "genome", "accession", "tip", "assembly")
        cs = pick_column(d0.columns, "species", "label", "taxon")
        if ca and cs:
            n0 = len(by_accession)
            for a, s in d0[[ca, cs]].drop_duplicates().itertuples(index=False):
                register(a, s)
            sources.append("exported_degradation.tsv (+%d)" % (len(by_accession) - n0))
    except Exception as e:
        print("WARNING: could not read %s (%s)" % (F_DEG, e))

# 2. taxa.tsv
if F_TAXA:
    t = pd.read_csv(F_TAXA, sep="\t")
    ca = pick_column(t.columns, "tip", "accession", "genome", "assembly")
    cs = pick_column(t.columns, "species", "label", "taxon")
    if ca and cs:
        n0 = len(by_accession)
        for a, s in t[[ca, cs]].itertuples(index=False):
            register(a, s)
        sources.append("taxa.tsv (+%d)" % (len(by_accession) - n0))
    else:
        print("WARNING: did not recognise the columns of taxa.tsv:", list(t.columns))

# 3. multiheme: the protein IDs carry the accession (GCA_020634015.1__2605)
for F in (F_MH, find_first("15_functional_profile/multiheme_UBA4055.tsv")):
    if not F:
        continue
    m0 = pd.read_csv(F, sep="\t")
    cp = pick_column(m0.columns, "protein", "id")
    cs = pick_column(m0.columns, "species")
    if cp and cs:
        n0 = len(by_accession)
        for p, s in m0[[cp, cs]].itertuples(index=False):
            mm = re.match(r"(GC[AF]_\d+\.\d+)", str(p))
            if mm:
                register(mm.group(1), s)
        if len(by_accession) > n0:
            sources.append("%s (+%d)" % (os.path.basename(F), len(by_accession) - n0))

print("\nAccession to label mapping: %d of the 22 genomes" % len(by_accession))
print("  fontes: %s" % ("; ".join(sources) if sources else "none"))
without_accession = [g for g in ALL_GENOMES if g not in acc]
if without_accession:
    print("  NO accession (%d) -- these stay out of the tree and the bars:" % len(without_accession))
    for g in without_accession:
        print("     %s" % g)

# 4b. genome size and protein count, from the GTDB metadata
def keys(a):
    """The forms an accession can take in the GTDB metadata."""
    a = a.replace("RS_", "").replace("GB_", "").strip()
    base = a.split(".")[0]
    out = {a, base}
    for pre, alt in (("GCA_", "GCF_"), ("GCF_", "GCA_")):
        if a.startswith(pre):
            out.add(alt + a[4:])
            out.add(alt + base[4:])
    return out


size, nprot = {}, {}
if F_META and by_accession:
    target = {}
    for a, g in by_accession.items():
        for k in keys(a):
            target[k] = g
    with gzip.open(F_META, "rt", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        iA = header.index("accession")
        iG = header.index("genome_size") if "genome_size" in header else None
        iP = header.index("protein_count") if "protein_count" in header else None
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            a = f[iA].replace("RS_", "").replace("GB_", "")
            g = target.get(a) or target.get(a.split(".")[0])
            if g:
                if iG is not None and g not in size:
                    try: size[g] = float(f[iG]) / 1e6
                    except ValueError: pass
                if iP is not None and g not in nprot:
                    try: nprot[g] = float(f[iP])
                    except ValueError: pass
print("Genome size: %d/22 | protein count: %d/22" % (len(size), len(nprot)))
without = [g for g in ALL_GENOMES if g not in size]
if without:
    print("could not find no metadata do GTDB (%d):" % len(without))
    for g in without:
        print("   %-26s acesso em taxa.tsv: %s" % (g, acc.get(g, "absent from taxa.tsv")))

# 4b-bis. where any is missing, measure it from the files themselves (one source)
CACHE = os.path.join(FIG_DIR, "genome_stats.tsv")


def read_fasta(p):
    """(kind, n_sequences, n_residues) of a FASTA file, gzipped or not."""
    ab = gzip.open(p, "rt", errors="replace") if p.endswith(".gz") \
        else open(p, errors="replace")
    n, total, sample = 0, 0, []
    with ab as fh:
        for ln in fh:
            if ln.startswith(">"):
                n += 1
            else:
                s = ln.strip()
                total += len(s)
                if len(sample) < 40:
                    sample.append(s)
    seq = "".join(sample).upper()
    nt = sum(seq.count(c) for c in "ACGTN")
    return ("nt" if seq and nt / float(len(seq)) > 0.9 else "aa"), n, total


if without:
    print("\nMeasuring size and protein count from the files themselves...")
    medido = {}
    if os.path.exists(CACHE):
        cg = pd.read_csv(CACHE, sep="\t")
        for _, r in cg.iterrows():
            medido[str(r["species"])] = (r.get("genome_size_mb"), r.get("proteins"))
        print("  cache: %d genomes already measured (%s)" % (len(medido), CACHE))

    missing = [g for g in ALL_GENOMES if g not in medido]
    if missing:
        base_acc = {}
        for g in ALL_GENOMES:
            if g in acc:
                base_acc[acc[g].split(".")[0]] = g
        raizes = [DATA_DIR]
        if F_META:
            raizes.append(os.path.dirname(os.path.dirname(F_META)))
        EXT = (".fna", ".fa", ".fasta", ".faa", ".fna.gz", ".fa.gz",
               ".fasta.gz", ".faa.gz")
        found = {}
        for root in raizes:
            if not os.path.isdir(root):
                continue
            for dirp, dirn, files in os.walk(root):
                dirn[:] = [d for d in dirn if not d.startswith(".")]
                for fn in files:
                    if not fn.lower().endswith(EXT):
                        continue
                    m = re.search(r"(GC[AF]_\d+)", fn)
                    if m and m.group(1) in base_acc:
                        found.setdefault(base_acc[m.group(1)], []).append(
                            os.path.join(dirp, fn))
        print("  FASTA files found for %d of the 22 genomes" % len(found))
        for g in missing:
            mb = npr = None
            for p in sorted(found.get(g, []), key=os.path.getsize, reverse=True):
                try:
                    kind, n, total = read_fasta(p)
                except OSError:
                    continue
                if kind == "nt" and mb is None:
                    mb = total / 1e6
                elif kind == "aa" and npr is None:
                    npr = float(n)
                if mb is not None and npr is not None:
                    break
            medido[g] = (mb, npr)
        pd.DataFrame([{"species": g, "genome_size_mb": medido[g][0],
                       "proteins": medido[g][1]} for g in ALL_GENOMES if g in medido]
                     ).to_csv(CACHE, sep="\t", index=False)

    # one source wherever possible: measured for all; metadata only where no file
    nt_ok = sum(1 for g in ALL_GENOMES if medido.get(g, (None, None))[0] is not None)
    aa_ok = sum(1 for g in ALL_GENOMES if medido.get(g, (None, None))[1] is not None)
    print("  measured from the files: size %d/22 | proteins %d/22" % (nt_ok, aa_ok))
    if nt_ok == len(ALL_GENOMES):
        size = {g: medido[g][0] for g in ALL_GENOMES}
        print("  -> genome size: measured from the FASTA files (one source, not GTDB)")
    else:
        for g in ALL_GENOMES:
            v = medido.get(g, (None, None))[0]
            if v is not None and g not in size:
                size[g] = v
        print("  -> genome size: metadata plus measurement; %d/22 filled" % len(size))
    if aa_ok == len(ALL_GENOMES):
        nprot = {g: medido[g][1] for g in ALL_GENOMES}
        print("  -> protein count: counted from the .faa files (one source)")
    else:
        for g in ALL_GENOMES:
            v = medido.get(g, (None, None))[1]
            if v is not None and g not in nprot:
                nprot[g] = v
        print("  -> protein count: metadata plus counting; %d/22" % len(nprot))
    ainda = [g for g in ALL_GENOMES if g not in size]
    if ainda:
        print("  STILL no size (%d): %s" % (len(ainda), "; ".join(ainda)))
        print("     no FASTA with the accession in its name under:")
        for r in raizes if 'raizes' in dir() else []:
            print("       %s" % r)

# 4c. multi-haem cytochromes
mh_n = {}
if F_MH:
    mh = pd.read_csv(F_MH, sep="\t")
    cesp = "species" if "species" in mh.columns else mh.columns[1]
    for g, sub in mh.groupby(cesp):
        if g in ALL_GENOMES:
            mh_n[g] = len(sub)
F_MH2 = find_first("15_functional_profile/multiheme_UBA4055.tsv")
if F_MH2:
    mh2 = pd.read_csv(F_MH2, sep="\t")
    c2 = "species" if "species" in mh2.columns else mh2.columns[1]
    for g, sub in mh2.groupby(c2):
        if g in ALL_GENOMES:
            mh_n[g] = len(sub)
    for g in SISTER_GENOMES:
        mh_n.setdefault(g, 0)
else:
    print("WARNING: no multiheme_UBA4055.tsv; the cytochrome bar covers the phylum only.")
print("Multi-haem cytochromes: %d/22 genomes" % len(mh_n))

# 4e. exported degradation enzymes
deg_n = {}
if F_DEG:
    dg = pd.read_csv(F_DEG, sep="\t")
    cd = pick_column(dg.columns, "species", "taxon", "genome")
    cdf = pick_column(dg.columns, "definition")
    if cd:
        deg_n, deg_resumo = count_enzymes(dg, cd, cdf, set(ALL_GENOMES))
        print("Exported enzymes by class: %s" % deg_resumo)
    else:
        print("WARNING: no genome column in exported_degradation.tsv.")
print("exported degradation enzymes: %d/22 genomes" % len(deg_n))

# 4d. the multi-haem dot column
col_mh = {}
for g in ALL_GENOMES:
    col_mh[g] = -1.0 if g not in mh_n else (min(mh_n[g] / 20.0, 1.0) if mh_n[g] else 0.0)
COLUMNS = [(b, r, col_mh if r.startswith("Multihaem") else v) for b, r, v in COLUMNS]

# --------------------------------------------------------------------------
# 5. Tree: read, prune, root between the two phyla, order
# --------------------------------------------------------------------------
class No(object):
    __slots__ = ("name", "comp", "filhos", "pai")
    def __init__(self, name="", comp=0.0):
        self.name, self.comp, self.children, self.parent = name, comp, [], None


def read_newick(txt):
    txt = txt.strip()
    txt = txt[txt.index("("):] if "(" in txt else txt
    i = [0]
    def no():
        n = No()
        if txt[i[0]] == "(":
            i[0] += 1
            while True:
                f = no(); f.parent = n; n.children.append(f)
                if txt[i[0]] == ",":
                    i[0] += 1
                else:
                    break
            i[0] += 1                                   # fecha parentese
        j = i[0]
        while txt[i[0]] not in ",():;":
            i[0] += 1
        n.name = txt[j:i[0]].strip().strip("'\"")
        if txt[i[0]] == ":":
            i[0] += 1
            j = i[0]
            while txt[i[0]] not in ",():;":
                i[0] += 1
            try: n.comp = float(txt[j:i[0]])
            except ValueError: n.comp = 0.0
        return n
    return no()


def leaves(n):
    return [n] if not n.children else [x for f in n.children for x in leaves(f)]


def prune(root, keep):
    def rec(n):
        if not n.children:
            return n if n.name in keep else None
        vivos = [x for x in (rec(f) for f in n.children) if x is not None]
        if not vivos:
            return None
        if len(vivos) == 1:                              # colapsa o no
            vivos[0].comp += n.comp
            return vivos[0]
        new = No(n.name, n.comp)
        for v in vivos:
            v.parent = new
        new.children = vivos
        return new
    return rec(root)


with open(F_TREE) as fh:
    root = read_newick(fh.read())
tips = {f.name for f in leaves(root)}
print("\nTree: %d tips" % len(tips))

# match the tree's labels to the genome names
BROAD = {}                      # every form of the accession -> species
for _a, _g in by_accession.items():
    for _k in keys(_a):
        BROAD.setdefault(_k, _g)


def match_label(label):
    """The tree tips are accessions (GCA_963663545.1)."""
    r = label.strip().strip("'\"").replace("GB_", "").replace("RS_", "")
    if r in BROAD:
        return BROAD[r]
    if r.split(".")[0] in BROAD:
        return BROAD[r.split(".")[0]]
    m = re.search(r"(GC[AF]_\d+\.\d+)", r)
    if m:
        for k in keys(m.group(1)):
            if k in BROAD:
                return BROAD[k]
    rr = r.replace("_", " ").strip()           # tree labelled by species
    for g in ALL_GENOMES:
        if rr == g or g in rr:
            return g
    sp = re.search(r"(sp\d{9})", r)            # last resort: the sp suffix
    if sp:
        for g in ALL_GENOMES:
            if sp.group(1) in g:
                return g
    return None

mapping = {}
for f in leaves(root):
    g = match_label(f.name)
    if g:
        mapping[f.name] = g
na_arvore = set(mapping.values())
print("Tips matched to the 22 genomes: %d" % len(na_arvore))
outside = [g for g in ALL_GENOMES if g not in na_arvore]
if outside:
    print("NOT in the tree (%d) -- these enter as a row with no branch:" % len(outside))
    for g in outside:
        a = acc.get(g)
        if a is None:
            print("     %-26s (no known accession)" % g)
        elif any(a.split(".")[0] in x for x in tips):
            print("     %-26s accession %s is in the tree but did not match" % (g, a))
        else:
            print("     %-26s accession %s is not among the %d tips" % (g, a, len(tips)))
    if all(g in SISTER_GENOMES for g in outside):
        print("   -> all from the sister phylum: they enter the comparison block, branchless,")
        print("      which is how the figure is drawn.")
    else:
        print("   -> genomes of the phylum ITSELF are outside the tree; check the phylogeny.")
    print("   Example tree labels:", sorted(tips)[:3])

sub = prune(root, set(mapping))
if sub is None:
    sys.exit("ERROR: pruning left nothing of the tree.")
sub.parent = None
for f in leaves(sub):
    f.name = mapping.get(f.name, f.name)

# root between the two phyla: find the node holding exactly one of the clades
def reroot(root, target):
    """Place the root halfway along the branch above `target`."""
    if target.parent is None:
        return root
    comp = target.comp
    parent = target.parent

    def invert(n):
        """Invert the path from n to the old root; n becomes the root."""
        p = n.parent
        if p is None:
            return
        invert(p)
        p.children.remove(n)
        n.children.append(p)
        p.parent = n
        p.comp = n.comp          # o ramo n-p passa a pender de n
        n.parent = None

    invert(parent)                 # the parent becomes the root of the "rest"; the target is still below
    parent.children.remove(target)

    def collapse(n):
        n.children = [collapse(f) for f in n.children]
        for f in n.children:
            f.parent = n
        if len(n.children) == 1:   # no de grau 1: colapsa
            f = n.children[0]
            f.comp += n.comp
            return f
        return n

    rest = collapse(parent)
    new = No("", 0.0)
    target.comp = comp / 2.0
    rest.comp = comp - comp / 2.0
    new.children = [target, rest]
    target.parent = new
    rest.parent = new
    return new


def acha_clado(n, conj):
    """The node whose tip set is exactly `wanted`."""
    if not n.children:
        return n if {n.name} == conj else None
    s = {f.name for f in leaves(n)}
    if s == conj:
        return n
    for f in n.children:
        r = acha_clado(f, conj)
        if r is not None:
            return r
    return None

presentes_phy = {g for g in PHYLUM_GENOMES if g in na_arvore}
target = acha_clado(sub, presentes_phy)
if target is not None and target.parent is not None:
    sub = reroot(sub, target)
    print("Tree rooted with the sister phylum as the outgroup.")
elif target is None:
    print("WARNING: the phylum did not come out monophyletic in the pruned tree; drawing all of it.")

# only Xiabingiota is drawn as a tree; the sister enters as a comparison block
arv = target if target is not None else sub


def ladder(n):
    for f in n.children:
        ladder(f)
    n.children.sort(key=lambda f: -len(leaves(f)))
ladder(arv)

ordem_phy = [f.name for f in leaves(arv) if f.name in PHYLUM_GENOMES]
ordem_phy += [g for g in PHYLUM_GENOMES if g not in ordem_phy]      # no branch, but still in the figure
order = ordem_phy + sorted(SISTER_GENOMES)
print("Row order: %d Xiabingiota (tree) + %d Delongbacteria "
      "(comparison block, no tree)" % (len(ordem_phy), len(SISTER_GENOMES)))

# coordenadas
xy = {}
def coord(n, x0):
    x = x0 + n.comp
    if not n.children:
        xy[id(n)] = (x, float(order.index(n.name)))
    else:
        for f in n.children:
            coord(f, x)
        ys = [xy[id(f)][1] for f in n.children]
        xy[id(n)] = (x, sum(ys) / len(ys))
coord(arv, 0.0)
xmax = max(v[0] for v in xy.values()) or 1.0

# --------------------------------------------------------------------------
# 6. Desenho
# --------------------------------------------------------------------------
matplotlib.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6,
    "ytick.labelsize": 6, "axes.linewidth": 0.5,
    "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2.0, "ytick.major.size": 2.0,
    "savefig.bbox": "tight", "savefig.dpi": 400,
})

n_lin, n_col = len(order), len(COLUMNS)
WIDTH_MM, HEIGHT_MM = 183.0, 182.0
fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4))
gs = fig.add_gridspec(1, 6, width_ratios=[1.75, 3.05, 0.38, 0.38, 0.38, 0.38],
                      wspace=0.06, left=0.012, right=0.988, top=0.655, bottom=0.085)

GREY = "#9A9A9A"
cmap = plt.get_cmap("YlGnBu")
BLOCK_COLOUR = {"Tetrapyrrole synthesis": "#B2182B", "Haem utilization": "#762A83",
             "Respiration": "#1B7837", "Central carbon": "#2166AC",
             "Biosynthesis": "#8C6D31"}

# --- 6a. tree ---
ax = fig.add_subplot(gs[0, 0])
def draw(n):
    x, y = xy[id(n)]
    if n.children:
        ys = [xy[id(f)][1] for f in n.children]
        ax.plot([x, x], [min(ys), max(ys)], color="black", lw=0.6,
                solid_capstyle="butt")
        for f in n.children:
            fx, fy = xy[id(f)]
            ax.plot([x, fx], [fy, fy], color="black", lw=0.6,
                    solid_capstyle="butt")
            draw(f)
draw(arv)
# row labels, right of the tree (the matrix carries no row label)
xlab = xmax * 1.05
for i, g in enumerate(order):
    ax.text(xlab, i, rot(g), ha="left", va="center", fontsize=5.5, clip_on=False,
            style="italic" if g in NAMES else "normal")
# each block's name, vertical, on the left
n_phy = len(ordem_phy)
xg = -xmax * 0.17
ax.text(xg, (n_phy - 1) / 2.0, "Xiabingiota", rotation=90, ha="center",
        va="center", fontsize=6.5, fontweight="bold")
ax.text(xg, n_phy + (len(SISTER_GENOMES) - 1) / 2.0, "Delongbacteria", rotation=90,
        ha="center", va="center", fontsize=6.5, fontweight="bold", color="#555555")
for y0, y1, cor in ((-0.35, n_phy - 0.65, "black"),
                    (n_phy - 0.35, n_lin - 0.65, "#555555")):
    ax.plot([xg * 0.45, xg * 0.45], [y0, y1], color=cor, lw=0.7,
            solid_capstyle="butt", clip_on=False)
ax.set_xlim(-xmax * 0.26, xmax * 2.70)
ax.set_ylim(n_lin - 0.5, -0.5)          # the SAME range as the matrix: rows stay aligned
ax.axis("off")
# scale bar, below the axis (in axis fraction, so the rows do not move)
esc = 10 ** math.floor(math.log10(xmax * 0.35))
for mult in (5, 2, 1):
    if esc * mult <= xmax * 0.45:
        esc *= mult
        break
ta = ax.get_xaxis_transform()           # (data, axis fraction)
ax.plot([0, esc], [-0.016, -0.016], transform=ta, color="black", lw=0.8,
        solid_capstyle="butt", clip_on=False)
ax.text(esc / 2.0, -0.030, "%g" % esc, transform=ta, ha="center", va="top",
        fontsize=5.5, clip_on=False)

# --- 6b. matriz de pontos ---
axm = fig.add_subplot(gs[0, 1])
for j, (block, rot, vals) in enumerate(COLUMNS):
    for i, g in enumerate(order):
        v = vals.get(g, -1.0)
        if v < 0:
            axm.plot(j, i, marker="x", ms=2.2, color="#CCCCCC", mew=0.5)
        elif v == 0:
            axm.plot(j, i, marker="o", ms=3.0, mfc="none", mec=GREY, mew=0.45)
        else:
            axm.scatter(j, i, s=10 + 34 * v, c=[cmap(0.25 + 0.75 * v)],
                        edgecolors="#404040", linewidths=0.25, zorder=3)
# separadores de bloco
lim = []
for j in range(1, n_col):
    if COLUMNS[j][0] != COLUMNS[j - 1][0]:
        lim.append(j - 0.5)
        axm.axvline(j - 0.5, color="#666666", lw=0.5, zorder=1)
# separator between the two phyla
cutoff = max(i for i, g in enumerate(order) if g in PHYLUM_GENOMES) + 0.5
axm.axhline(cutoff, color="#666666", lw=0.5, zorder=1)
ax.axhline(cutoff, color="#666666", lw=0.5, zorder=1)

axm.set_xlim(-0.6, n_col - 0.4)
axm.set_ylim(n_lin - 0.5, -0.5)
axm.set_xticks(range(n_col))
axm.set_xticklabels([r for _, r, _ in COLUMNS], rotation=90, ha="center",
                    va="bottom", fontsize=6)
axm.xaxis.set_ticks_position("top")
axm.tick_params(axis="x", length=0, pad=3)
axm.set_yticks([])
for s in ("top", "right", "bottom", "left"):
    axm.spines[s].set_visible(False)

# block headers, BELOW the matrix (the column labels take the top)
bordas = [-0.5] + lim + [n_col - 0.5]
names = [COLUMNS[0][0]] + [COLUMNS[int(b + 1)][0] for b in lim]
SHORT_NAME = {"Tetrapyrrole synthesis": "Tetrapyrrole\nsynthesis",
         "Haem utilization": "Haem\nuse", "Respiration": "Respiration",
         "Central carbon": "Central\ncarbon", "Biosynthesis": "Amino acids\n& cofactors"}
tx = axm.get_xaxis_transform()          # (data, axis fraction)
for b0, b1, name in zip(bordas[:-1], bordas[1:], names):
    axm.plot([b0 + 0.12, b1 - 0.12], [-0.016, -0.016], transform=tx,
             color=BLOCK_COLOUR.get(name, "black"), lw=1.1,
             solid_capstyle="butt", clip_on=False)
    axm.text((b0 + b1) / 2.0, -0.030, SHORT_NAME.get(name, name), transform=tx,
             ha="center", va="top", fontsize=5.0, fontweight="bold",
             linespacing=1.15, color=BLOCK_COLOUR.get(name, "black"), clip_on=False)

# --- 6c. barras ---
BARS = [("Genome\nsize (Mb)", size, "#4D4D4D"),
          ("Proteins\n(x1000)", {g: v / 1000.0 for g, v in nprot.items()}, "#4D4D4D"),
          ("Multihaem\ncytochromes\n(count)",
           {g: float(v) for g, v in mh_n.items()}, "#762A83"),
          (LABEL[ENZYME_CLASS].replace("Exported ", "Exported\n") + "\n(count)",
           {g: float(v) for g, v in deg_n.items()}, "#1B7837")]
for k, (rot, dados, cor) in enumerate(BARS):
    axb = fig.add_subplot(gs[0, 2 + k])
    vs = [dados.get(g, np.nan) for g in order]
    axb.barh(range(n_lin), vs, height=0.62, color=cor, linewidth=0)
    axb.set_ylim(n_lin - 0.5, -0.5)
    axb.set_yticks([])
    vmax = np.nanmax(vs) if np.any(~np.isnan(vs)) else 1.0
    axb.set_xlim(0, vmax * 1.12)
    step = 10 ** math.floor(math.log10(vmax)) if vmax > 0 else 1
    if vmax / step >= 4: step *= 2
    axb.set_xticks([t for t in np.arange(0, vmax * 1.05, step)][:3])
    axb.set_title(rot, fontsize=5.5, pad=3, linespacing=1.15)
    axb.axhline(cutoff, color="#666666", lw=0.5)
    for s in ("top", "right"):
        axb.spines[s].set_visible(False)
    axb.tick_params(axis="x", labelsize=5, pad=1.5)

# --- 6d. dot key, in the free strip below the tree ---
axk = fig.add_axes([0.012, 0.008, 0.30, 0.042]); axk.axis("off")
axk.set_xlim(0, 30); axk.set_ylim(-0.6, 0.6)
axk.plot(0.5, 0, marker="x", ms=2.2, color="#CCCCCC", mew=0.5)
axk.text(1.4, 0, "no data", fontsize=5.5, va="center")
axk.plot(7.5, 0, marker="o", ms=3.0, mfc="none", mec=GREY, mew=0.45)
axk.text(8.4, 0, "absent", fontsize=5.5, va="center")
axk.text(13.0, 0, "partial", fontsize=5.5, va="center", ha="left")
for q, x in zip((0.25, 0.5, 0.75, 1.0), (17.8, 19.2, 20.6, 22.0)):
    axk.scatter(x, 0, s=10 + 34 * q, c=[cmap(0.25 + 0.75 * q)],
                edgecolors="#404040", linewidths=0.25)
axk.text(23.0, 0, "complete", fontsize=5.5, va="center")

# Shows: Figure 1: tree of 22 genomes with a metabolic dot matrix and side bars.
#        Rows are genomes (Xiabingiota above the line, Delongbacteria below),
#        columns are pathways in five blocks, dot size and colour give the
#        fraction of steps present. See the printed table for the values.
# Methods:
# 1. The tree is the 11 Xiabingiota genomes, taken from the final phylogeny
#    (LG+C60+F+G by PMSF) and rooted with the sister phylum as outgroup. The 11
#    Delongbacteria genomes below the line are a comparison block in alphabetical
#    order and carry no tree: 8 of them were not in that phylogeny.
# 2. Module columns give steps present divided by total steps, from
#    15_functional_profile/modules.tsv (KofamScan against the full KOfam).
# 3. Tetrapyrrole and haem columns are called present when the bitscore reaches
#    the KOfam threshold for that gene, from 16_heme/heme_genes.tsv.
# 4. Multi-subunit complexes (I, II, III, bd) are called present when enough
#    subunits are found: 10 of 14 nuo genes, 3 of 8 for complex II, 2 for III.
# 5. Riboflavin is kept as a control: it is one step short in both phyla, so a
#    near-complete dot there marks a divergent gene rather than a missing route.
# 6. Genome size and protein count come from the GTDB R232 metadata; multihaem
#    cytochromes are proteins with four or more CXXCH motifs.
fig.savefig(OUT_DIR)
plt.close(fig)

# --------------------------------------------------------------------------
# 7. Table of the values
# --------------------------------------------------------------------------
lin = []
for block, rot, vals in COLUMNS:
    d = {"block": block, "feature": rot}
    for g in order:
        v = vals.get(g, -1.0)
        d[g] = "" if v < 0 else round(v, 3)
    lin.append(d)
for rot, dados, _ in BARS:
    d = {"block": "side bars", "feature": rot}
    for g in order:
        d[g] = round(dados[g], 3) if g in dados else ""
    lin.append(d)
pd.DataFrame(lin).to_csv(TABLE_PATH, sep="\t", index=False)

# --------------------------------------------------------------------------
# 8. Summary
# --------------------------------------------------------------------------
print("\n=== SUMMARY ===")
print("Rows: %d (%d phylum, %d sister) | columns: %d"
      % (n_lin, sum(1 for g in order if g in PHYLUM_GENOMES),
         sum(1 for g in order if g in SISTER_GENOMES), n_col))
vazias = [r for _, r, v in COLUMNS if all(v.get(g, -1) < 0 for g in ALL_GENOMES)]
if vazias:
    print("Columns with no data (drawn as a grey x): %s" % ", ".join(vazias))
nulas = [r for _, r, v in COLUMNS
         if all(v.get(g, -1) == 0 for g in ALL_GENOMES)]
if nulas:
    print("Columns absent from all 22 genomes: %s" % ", ".join(nulas))
print("\nPhylum against sister (median fraction of steps):")
for block, rot, v in COLUMNS:
    p = np.median([v[g] for g in PHYLUM_GENOMES if v.get(g, -1) >= 0] or [np.nan])
    s = np.median([v[g] for g in SISTER_GENOMES if v.get(g, -1) >= 0] or [np.nan])
    if not (np.isnan(p) or np.isnan(s)) and abs(p - s) >= 0.3:
        print("  %-38s phylum %.2f  sister %.2f" % (rot[:38], p, s))
print("\nFigura: %s" % OUT_DIR)
print("Table: %s" % TABLE_PATH)
print("=== TERMINADO: figura1_metabolismo.py ===")
