#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build the paper's supplementary tables, all of them from what is already in the
data directory. Nothing is recomputed: the script only gathers, checks and
formats.

  Table_S1_genomes.tsv           one genome per row: accession, quality, size,
                                 environment of origin, functional counts
  Table_S2_kegg_modules.tsv      completeness of every KEGG module per genome
  Table_S3_multiheme.tsv         every cytochrome with 4+ haems, with its KO
                                 and export call
  Table_S4_tetrapyrrole.tsv      bitscore over threshold for each tetrapyrrole
                                 gene
  Table_S5_exported_enzymes.tsv  exported enzymes by family, with the class
  Table_S6_sandpiper.tsv         detections in public metagenomes, by study

Headers in English.

Usage
  python3 scripts/supplementary_tables.py --data-dir DIR
"""

import os
import re, sys, glob, re, json, gzip, re

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

# --------------------------------------------------------------------------
# Which exported enzymes to count. EDIT HERE.
#
# The exported_degradation.tsv table mixes three things: peptidases, other
# hydrolases that degrade substrate (glycosidases, nucleases, lipases), and
# envelope genes that degrade nothing (LPS export, exopolysaccharide).
# Calling the whole set "exported peptidases" was wrong.
#
#   "peptidases"  protease/peptidase only (EC 3.4 overrides the name)
#   "hidrolases"  peptidases plus the other degradative hydrolases
#   "tudo"        as it was before, with the envelope genes included
ENZYME_CLASS = "peptidases"

EC34 = r"EC:3\.4"
EXCLUDE = (r"modulator of|L,D-transpeptidase|lipopolysaccharide|"
        r"polysaccharide biosynthesis|polysaccharide export|exopolysaccharide|"
        r"polysaccharide transporter|alginate|assembly protein|export system|"
        r"heptosyltransferase|cholinephosphotransferase|production protein")
PEPTIDASE = r"protease|peptidase|proteinase"
HYDROLASE = (r"EC:3\.1|EC:3\.2|glucosidase|galactosidase|mannosidase|fucosidase|"
        r"amylase|glucanase|hexosaminidase|sialidase|nuclease|lipase|esterase|"
        r"phosphodiesterase|glucosaminidase|chitinase|pullulanase|glycosidase")
LABEL = {"peptidases": "Exported peptidases",
          "hidrolases": "Exported degradation enzymes",
          "tudo": "Exported degradation enzymes (unfiltered)"}


def enzyme_class(d):
    """peptidase, other hydrolase, or out (not a degradation enzyme)."""
    d = str(d)
    if re.search(EC34, d):
        return "peptidase"
    if re.search(EXCLUDE, d, re.I):
        return "outside"
    if re.search(PEPTIDASE, d, re.I):
        return "peptidase"
    if re.search(HYDROLASE, d, re.I):
        return "other hydrolase"
    return "outside"


def count_enzymes(dg, col_genoma, col_def, genomes):
    """Count per genome the chosen CLASS only; returns (counts, summary)."""
    cl = dg[col_def].map(enzyme_class) if col_def else None
    if cl is None:
        print("  WARNING: no definition column; counting everything, unfiltered.")
        sel = dg
    elif ENZYME_CLASS == "peptidases":
        sel = dg[cl == "peptidase"]
    elif ENZYME_CLASS == "hidrolases":
        sel = dg[cl != "outside"]
    else:
        sel = dg
    out = {}
    for g, sub in sel.groupby(col_genoma):
        if str(g) in genomes:
            out[str(g)] = len(sub)
    summary = dict(cl.value_counts()) if cl is not None else {}
    return out, summary

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []
DATA_DIR = next((b for b in DATA_DIR_CANDIDATES
             if os.path.isdir(os.path.join(b, "15_functional_profile"))), None)
if DATA_DIR is None:
    DATA_DIR = next((b for b in DATA_DIR_CANDIDATES if os.path.isdir(b)), None)
if DATA_DIR is None:
    sys.exit("ERROR: data directory not found.\n      Looked in:\n        "
             + "\n        ".join(DATA_DIR_CANDIDATES))
print("Base:", DATA_DIR)

OUT_DIR = os.path.join(DATA_DIR, "supplementary")
os.makedirs(OUT_DIR, exist_ok=True)


def find_first(*c):
    for p in c:
        h = sorted(glob.glob(p if os.path.isabs(p) else os.path.join(DATA_DIR, p)))
        if h:
            return h[0]
    return None


F_TAXA = find_first("09_phylogeny/taxa.tsv", "taxa.tsv", "*/taxa.tsv")
F_MOD = find_first("15_functional_profile/modules.tsv")
F_MH = find_first("15_functional_profile/multiheme_CAIWAD01.tsv")
# only the one in the functional-profile directory itself: the one in 10_jajvif_respiration belongs to
# JAJVIF01 is another phylum, and its protein IDs do not match these
F_MHN = find_first("15_functional_profile/multiheme_neighbours.tsv")
F_DEG = find_first("15_functional_profile/exported_degradation.tsv")
F_HEME = find_first("16_heme/heme_genes.tsv")
F_STATS = find_first("figures/genome_stats.tsv")
F_BIO = find_first("figures/biosample_cache.json")
F_SAND = find_first("*sandpiper*.csv", "*/*sandpiper*.csv", "*/*/*sandpiper*.csv",
              os.path.expanduser("~/Downloads/*sandpiper*.csv"))
# the same search order as figure_metabolism.py, so that both use the same
# file: there is more than one copy of the metadata in the data directory, and they may be of different
# diferentes do GTDB
F_META = find_first("00_gtdb_metadata/bac120_metadata.tsv.gz",
              "*/bac120_metadata.tsv.gz", "bac120_metadata.tsv.gz",
              os.path.join(os.path.dirname(DATA_DIR),
                           "filos_candidatos_genomica_comparativa",
                           "00_gtdb_metadata", "bac120_metadata.tsv.gz"),
              os.path.join(os.path.dirname(DATA_DIR),
                           "*/00_gtdb_metadata/bac120_metadata.tsv.gz"))

print("\nArquivos:")
for n, p in [("taxa.tsv", F_TAXA), ("modules.tsv", F_MOD), ("multiheme", F_MH),
             ("multiheme_neighbours", F_MHN), ("exported_degradation", F_DEG),
             ("heme_genes", F_HEME), ("genome_stats", F_STATS),
             ("biosample_cache", F_BIO), ("sandpiper csv", F_SAND),
             ("metadata GTDB", F_META)]:
    print("  %-22s %s" % (n, p if p else "could not find"))

try:
    import pandas as pd
except ImportError:
    sys.exit("ERROR: falta pandas. pip3 install --user pandas")

PHYLUM_GENOMES = ["BS150m-G50 sp964501185", "BS150m-G50 sp964517435", "CAIWAD01 sp020726405",
       "CAIWAD01 sp030685015", "CAIWAD01 sp041675285", "CAIWAD01 sp903910645",
       "CAYFPS01 sp964345075", "CAZMSD01 sp964568855", "G963663545 sp963663545",
       "JACKCN01 sp020634015", "JAUIFJ01 sp030429345"]
SISTER_GENOMES = ["GCA-2742935 sp002742935", "JAFGUZ01 sp016938275", "SLFX01 sp007124045",
       "UBA12480 sp003477045", "UBA12480 sp029559475", "UBA12480 sp937873545",
       "UBA4055 sp002382735", "UBA4055 sp003252515", "UBA4055 sp036721445",
       "UBA4055 sp964648295", "WTAK01 sp016937995"]
ALL_GENOMES = PHYLUM_GENOMES + SISTER_GENOMES
PHYLUM = {g: ("Xiabingiota" if g in PHYLUM_GENOMES else "Delongbacteria") for g in ALL_GENOMES}
escritas = []


def fetch(cols, *pref):
    b = {c.lower(): c for c in cols}
    for p in pref:
        if p in b:
            return b[p]
    return None


def write_tsv(name, df):
    # wholly empty columns are leftovers of a merge that did not match: they do not go into the
    # supplement, but the script says which it dropped
    vazias = [c for c in df.columns if df[c].isna().all()
              or (df[c].astype(str).str.strip() == "").all()]
    if vazias:
        print("  (%s: dropped %d empty column(s): %s)"
              % (name, len(vazias), ", ".join(map(str, vazias))))
        df = df.drop(columns=vazias)
    p = os.path.join(OUT_DIR, name)
    df.to_csv(p, sep="\t", index=False)
    escritas.append((name, df.shape))
    print("  %-30s %d rows x %d columns" % (name, df.shape[0], df.shape[1]))


# --------------------------------------------------------------------------
# accession <-> species, from the same three sources as Figure 1
# --------------------------------------------------------------------------
acc = {}
if F_DEG:
    d = pd.read_csv(F_DEG, sep="\t")
    ca, cs = fetch(d.columns, "genome", "accession"), fetch(d.columns, "species")
    if ca and cs:
        for a, s in d[[ca, cs]].drop_duplicates().itertuples(index=False):
            if str(s) in ALL_GENOMES:
                acc.setdefault(str(s), str(a).replace("GB_", "").replace("RS_", ""))
if F_TAXA:
    t = pd.read_csv(F_TAXA, sep="\t")
    ca, cs = fetch(t.columns, "tip", "accession"), fetch(t.columns, "species")
    if ca and cs:
        for a, s in t[[ca, cs]].itertuples(index=False):
            if str(s) in ALL_GENOMES:
                acc.setdefault(str(s), str(a).replace("GB_", "").replace("RS_", ""))
print("\nAcessos conhecidos: %d de %d" % (len(acc), len(ALL_GENOMES)))

# --------------------------------------------------------------------------
# Table S1 -- genomes
# --------------------------------------------------------------------------
print("\nEscrevendo:")
qual = {}
if F_TAXA:
    t = pd.read_csv(F_TAXA, sep="\t")
    cs = fetch(t.columns, "species")
    cc = fetch(t.columns, "completeness")
    cn = fetch(t.columns, "contamination")
    if cs:
        for _, r in t.iterrows():
            if str(r[cs]) in ALL_GENOMES:
                qual[str(r[cs])] = (r.get(cc), r.get(cn))

def as_float(v):
    """The value as a float, or None if empty, text or NaN."""
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return None if f != f else f          # f != f e NaN


size, nprot, gc = {}, {}, {}
if F_STATS:
    gs = pd.read_csv(F_STATS, sep="\t")
    for _, r in gs.iterrows():
        s = str(r["species"])
        if s not in ALL_GENOMES:
            continue
        v = as_float(r.get("genome_size_mb"))
        if v is not None:
            size[s] = v                    # write only what exists, so that the
        v = as_float(r.get("proteins"))        # metadata do GTDB poder completar
        if v is not None:
            nprot[s] = v
if F_META and acc:
    target = {}
    for s, a in acc.items():
        target[a] = s
        target[a.split(".")[0]] = s
    with gzip.open(F_META, "rt", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        iA = header.index("accession")
        iG = header.index("genome_size") if "genome_size" in header else None
        iP = header.index("protein_count") if "protein_count" in header else None
        iC = header.index("gc_percentage") if "gc_percentage" in header else None
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            a = f[iA].replace("GB_", "").replace("RS_", "")
            s = target.get(a) or target.get(a.split(".")[0])
            if not s:
                continue
            try:
                if iG is not None and s not in size: size[s] = float(f[iG]) / 1e6
                if iP is not None and s not in nprot: nprot[s] = float(f[iP])
                if iC is not None: gc[s] = float(f[iC])
            except ValueError:
                pass

amb = {}
if F_BIO:
    try:
        bio = json.load(open(F_BIO))
        FIELDS = ("isolation_source", "isolation source", "habitat",
                  "env_local_scale", "local environmental context",
                  "env_medium", "environmental medium",
                  "env_broad_scale", "broad-scale environmental context",
                  "host scientific name", "host", "project name", "description")
        for s, a in acc.items():
            v = bio.get(a) or bio.get(a.split(".")[0])
            if isinstance(v, str):
                amb[s] = v
            elif isinstance(v, dict):
                baixo = {str(k).lower(): vv for k, vv in v.items()}
                for c in FIELDS:
                    if baixo.get(c):
                        amb[s] = str(baixo[c])
                        break
    except Exception as e:
        print("  WARNING: could not read biosample_cache.json (%s)" % e)

mh_n, mh_max = {}, {}
if F_MH:
    mh = pd.read_csv(F_MH, sep="\t")
    cs = fetch(mh.columns, "species")
    ch = fetch(mh.columns, "cxxch")
    if cs:
        for g, sub in mh.groupby(cs):
            if str(g) in ALL_GENOMES:
                mh_n[str(g)] = len(sub)
                if ch:
                    mh_max[str(g)] = int(sub[ch].max())

deg_n, deg_resumo = {}, {}
if F_DEG:
    d = pd.read_csv(F_DEG, sep="\t")
    cs = fetch(d.columns, "species")
    cdf = fetch(d.columns, "definition")
    if cs:
        deg_n, deg_resumo = count_enzymes(d, cs, cdf, ALL_GENOMES)
        print("  exported enzymes by class: %s" % deg_resumo)
        print("  counting as '%s' -> column '%s'"
              % (ENZYME_CLASS, LABEL[ENZYME_CLASS]))

def arred(v, casas):
    v = as_float(v)
    return "" if v is None else round(v, casas)


def inteiro(v):
    v = as_float(v)
    return "" if v is None else int(round(v))


NAMES = {}
for p in (os.path.join(DATA_DIR, "nomes.tsv"), os.path.join(OUT_DIR, "nomes.tsv")):
    if os.path.exists(p):
        d = pd.read_csv(p, sep="\t")
        if d.shape[1] >= 2:
            NAMES = {str(a).strip(): str(b).strip()
                     for a, b in d.iloc[:, :2].itertuples(index=False)
                     if str(b).strip() and str(b).strip().lower() != "nan"}
        break
print("  nomes.tsv: %d species named" % len(NAMES))

s1 = []
for g in ALL_GENOMES:
    c, k = qual.get(g, (None, None))
    s1.append({
        "Genome": g, "Proposed name": NAMES.get(g, ""),
        "Accession": acc.get(g, ""), "Phylum": PHYLUM[g],
        "Completeness (%)": arred(c, 2), "Contamination (%)": arred(k, 2),
        "Genome size (Mb)": arred(size.get(g), 3),
        "Protein-coding genes": inteiro(nprot.get(g)),
        "GC (%)": arred(gc.get(g), 1),
        "Multihaem cytochromes (4+ haems)": mh_n.get(g, ""),
        "Highest haem count in one protein": mh_max.get(g, ""),
        LABEL[ENZYME_CLASS]: deg_n.get(g, ""),
        "Environment of origin": amb.get(g, "")})
# the GTDB species label carries the representative genome's accession, which
# is not always the genome used; warn so that it does not become a reviewer's question
for line in s1:
    a, g = str(line.get("Accession", "")), str(line.get("Genome", ""))
    m = re.search(r"sp(\d{6,})", g)
    if m and m.group(1) not in a.replace("_", "").replace(".", ""):
        print("  WARNING: %s has accession %s; the species number and the genome "
              "do not agree. Check whether that is deliberate (a non-representative genome)."
              % (g, a))
write_tsv("Table_S1_genomes.tsv", pd.DataFrame(s1))

# --------------------------------------------------------------------------
# Table S2 -- KEGG modules
# --------------------------------------------------------------------------
if F_MOD:
    m = pd.read_csv(F_MOD, sep="\t")
    cols = [c for c in ("module", "name", "class", "steps") if c in m.columns]
    presentes = [g for g in ALL_GENOMES if g in m.columns]
    out = m[cols + presentes].copy()
    out.columns = [c.capitalize() if c in cols else c for c in out.columns]
    if "Steps" in out.columns:
        for g in presentes:
            out[g] = out[g].astype(str) + "/" + out["Steps"].astype(str)
    write_tsv("Table_S2_kegg_modules.tsv", out)

# --------------------------------------------------------------------------
# Table S3 -- multi-haem cytochromes
# --------------------------------------------------------------------------
if F_MH:
    mh = pd.read_csv(F_MH, sep="\t")
    if F_MHN:
        try:
            nb = pd.read_csv(F_MHN, sep="\t")
            cp = fetch(nb.columns, "protein", "id")
            if cp and "protein" in mh.columns:
                nb = nb.drop_duplicates(subset=[cp])
                antes = len(mh.columns)
                mh = mh.merge(nb, left_on="protein", right_on=cp, how="left",
                              suffixes=("", "_neighbour"))
                novas = [c for c in mh.columns[antes:]]
                casou = int(mh[novas].notna().any(axis=1).sum()) if novas else 0
                if casou == 0:
                    print("  WARNING: multiheme_neighbours.tsv did not match "
                          "no protein; its columns come out empty.")
                else:
                    print("  multiheme_neighbours.tsv: %d proteins matched"
                          % casou)
        except Exception as e:
            print("  WARNING: did not merge multiheme_neighbours.tsv (%s)" % e)
    ren = {"protein": "Protein", "species": "Genome", "length": "Length (aa)",
           "CXXCH": "CXXCH motifs", "export_signal": "Signal peptide",
           "KO": "KEGG orthologue", "definition": "KO definition"}
    mh = mh.rename(columns={k: v for k, v in ren.items() if k in mh.columns})
    if "Genome" in mh.columns:
        mh.insert(1, "Phylum", mh["Genome"].map(PHYLUM))
        mh = mh.sort_values(["Phylum", "Genome", "CXXCH motifs"],
                            ascending=[True, True, False])
    write_tsv("Table_S3_multiheme.tsv", mh)

# --------------------------------------------------------------------------
# Table S4 -- genes de tetrapirrol
# --------------------------------------------------------------------------
if F_HEME:
    h = pd.read_csv(F_HEME, sep="\t")
    cols = [c for c in ("group", "KO", "definition") if c in h.columns]
    presentes = [g for g in ALL_GENOMES if g in h.columns]
    out = h[cols + presentes].copy()
    out = out.rename(columns={"group": "Pathway block", "KO": "KEGG orthologue",
                              "definition": "Gene"})
    write_tsv("Table_S4_tetrapyrrole.tsv", out)

# --------------------------------------------------------------------------
# Table S5 -- exported enzymes, by family, WITH each one's class
# --------------------------------------------------------------------------
# The table keeps all 77 families, not only the counted ones: a reader of the supplement sees
# what went in and what stayed out, and why. The "Class" column says which is which
# which, and the Table S1 column counts only the CLASS chosen above.
if F_DEG:
    d = pd.read_csv(F_DEG, sep="\t")
    cs, ck = fetch(d.columns, "species"), fetch(d.columns, "ko")
    cd = fetch(d.columns, "definition")
    if cs and ck:
        piv = (d.groupby([ck, cs]).size().unstack(fill_value=0)
               .reindex(columns=ALL_GENOMES, fill_value=0).reset_index())
        if cd:
            defs = d.drop_duplicates(subset=[ck]).set_index(ck)[cd]
            piv.insert(1, "Definition", piv[ck].map(defs))
            CL = {"peptidase": "peptidase",
                  "other hydrolase": "other hydrolase",
                  "outside": "not a degradation enzyme"}
            piv.insert(2, "Class", piv["Definition"].map(
                lambda x: CL[enzyme_class(x)]))
        piv = piv.rename(columns={ck: "KEGG orthologue"})
        piv["Total"] = piv[ALL_GENOMES].sum(axis=1)
        ordem_cl = {"peptidase": 0, "other hydrolase": 1,
                    "not a degradation enzyme": 2}
        if "Class" in piv.columns:
            piv = piv.sort_values(
                ["Class", "Total"], ascending=[True, False],
                key=lambda c: c.map(ordem_cl) if c.name == "Class" else c)
        else:
            piv = piv.sort_values("Total", ascending=False)
        write_tsv("Table_S5_exported_enzymes.tsv", piv)
        if "Class" in piv.columns:
            print("  (S5: %s)" % dict(piv["Class"].value_counts()))

# --------------------------------------------------------------------------
# Table S6 -- Sandpiper
# --------------------------------------------------------------------------
if F_SAND:
    try:
        sp = pd.read_csv(F_SAND)
        cc = fetch(sp.columns, "coverage")
        cl = fetch(sp.columns, "low_complexity")
        if cl is not None:
            sp = sp[~sp[cl].astype(str).str.lower().isin(("true", "1", "yes"))]
        if cc is not None:
            sp = sp[pd.to_numeric(sp[cc], errors="coerce") >= 1.0]
        write_tsv("Table_S6_sandpiper.tsv", sp)
        print("     (cobertura >= 1, corridas de baixa complexidade removidas)")
    except Exception as e:
        print("  WARNING: could not read the Sandpiper CSV (%s)" % e)
else:
    print("  Table_S6_sandpiper.tsv      not written: the Sandpiper CSV was not found")

# --------------------------------------------------------------------------
print("\n=== SUMMARY ===")
for n, (a, b) in escritas:
    print("  %-30s %5d x %3d" % (n, a, b))
missing = [g for g in ALL_GENOMES if g not in acc]
if missing:
    print("No known accession (%d): %s" % (len(missing), "; ".join(missing)))
sem_amb = [g for g in ALL_GENOMES if not amb.get(g)]
if sem_amb:
    print("No environment of origin (%d of 22)" % len(sem_amb))
print("\nPasta: %s" % OUT_DIR)
print("=== TERMINADO: tabelas_suplementares.py ===")
