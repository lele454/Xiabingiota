#!/usr/bin/env python3
"""Do the cytochromes come in tandem, and is any haem catalytic?

The anatomy showed a pure wire: 87 to 94% of the length inside the motif
region, with no accessory domain. But in this family catalysis sits AT the
haem, with a lysine ligand (CXXCK in place of CXXCH), so the variant motif
still has to be looked at. And the contig identifiers put the giants side by
side, sometimes a periplasmic one with a lipobox one - the MtrA/MtrC logic
without MtrB.

Three things here:

1. KO BY INDEX. The .faa file uses contig_gene while the annotation uses
   GCA__index, which is why the KO column came out empty for all 176 proteins.
   Here the two are joined by the record's order in the .faa file, which is
   what defines the index.

2. VARIANT MOTIF. CXXCK (lysine, catalytic in the NrfA family), CXXXCH
   (non-canonical spacing) and CX15CH (the MccA type). A catalytic haem changes
   the reading: the protein stops being a wire and becomes an active site.

3. TANDEM. Groups by contig and gene number; says how many cytochromes sit in
   each cluster, how many haems they add up to, and which topologies combine.

Usage
  python3 scripts/cytochrome_clusters.py --data-dir DIR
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
VIZINHO = 2                 # genes of slack allowed within one cluster
CXXCH = re.compile(r"(?=(C..CH))")
CXXCK = re.compile(r"(?=(C..CK))")
CXXXCH = re.compile(r"(?=(C...CH))")
CX15CH = re.compile(r"(?=(C.{15}CH))")

s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
if not os.path.exists(s1):
    sys.exit("ERROR: could not find Table_S1_genomes.tsv")
target, name = [], {}
with open(s1) as f:
    for line in csv.DictReader(f, delimiter="\t"):
        a = (line.get("Accession") or "").strip()
        if a and (line.get("Phylum") or "").strip() == "Xiabingiota":
            target.append(a)
            name[a] = (line.get("Genome") or "").strip()

# --- annotation by index ----------------------------------------------
ko_idx = {}      # (acesso, indice) -> (ko, definicao)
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
            ko_idx[(m.group(1), int(m.group(2)))] = (
                (c[ik].strip() if ik is not None and len(c) > ik else ""),
                (c[idf].strip() if idf is not None and len(c) > idf else ""))
print("annotation: %d proteins indexed" % len(ko_idx))


def acha_faa(acc):
    for p in ("**/%s*.faa" % acc, "**/%s*.faa.gz" % acc):
        h = glob.glob(os.path.join(DATA_DIR, p), recursive=True)
        if h:
            return sorted(h, key=len)[0]
    return None


LIPOBOX = re.compile(r"[LVIAMFGST][ASTVIG][GASNQ]C")
STRONG = set("ILVFMWC")
KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5,
      "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9,
      "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9,
      "Y": -1.3, "V": 4.2}


def hidro(seq, jan=19, cutoff=1.6, minf=9):
    if len(seq) < jan:
        return 0
    vals = [KD.get(c, 0.0) for c in seq]
    strong = [1 if c in STRONG else 0 for c in seq]
    total, nf = sum(vals[:jan]), sum(strong[:jan])
    picos, inside = 0, False
    for i in range(len(seq) - jan + 1):
        if i:
            total += vals[i + jan - 1] - vals[i - 1]
            nf += strong[i + jan - 1] - strong[i - 1]
        alto = total / jan >= cutoff and nf >= minf
        if alto and not inside:
            picos += 1
        inside = alto
    return picos


def signal_peptide_hint(seq):
    n = seq[:45]
    m = LIPOBOX.search(n)
    if m and 12 <= m.end() <= 42 and hidro(n[:m.end()], 11, 1.4, 5):
        return "II"
    return "I" if hidro(seq[:30], 11, 1.8, 6) else "-"


prots = []
for acc in sorted(target, key=lambda x: name[x]):
    p = acha_faa(acc)
    if p is None:
        continue
    open_maybe_gzip = gzip.open if p.endswith(".gz") else open
    idx, header, buf = -1, None, []

    def fecha():
        if header is None:
            return
        seq = "".join(buf).replace("*", "")
        n = len(CXXCH.findall(seq))
        if n < MIN_HAEMS:
            return
        m = re.match(r"(.+)_(\d+)$", header)
        contig, gene = (m.group(1), int(m.group(2))) if m else (header, 0)
        ko, df = ko_idx.get((acc, idx), ("", ""))
        prots.append({
            "genome": name[acc], "acesso": acc, "contig": contig, "gene": gene,
            "idx": idx, "aa": len(seq), "hemes": n,
            "CXXCK": len(CXXCK.findall(seq)),
            "CXXXCH": len(CXXXCH.findall(seq)),
            "CX15CH": len(CX15CH.findall(seq)),
            "signal": signal_peptide_hint(seq), "ko": ko or "-", "def": df[:40]})

    with open_maybe_gzip(p, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                fecha()
                idx += 1
                header, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    fecha()

if not prots:
    sys.exit("ERROR: no cytochrome at all. Check the .faa files.")
print("cytochromes with >= %d haems: %d" % (MIN_HAEMS, len(prots)))
com_ko = sum(1 for r in prots if r["ko"] != "-")
print("with a KO after the fix: %d of %d" % (com_ko, len(prots)))

# --- 1. motivo variante -------------------------------------------------
print("\n" + "=" * 100)
print("A CATALYTIC HAEM? VARIANT MOTIFS")
cat = [r for r in prots if r["CXXCK"]]
print("  with CXXCK (lysine ligand): %d of %d" % (len(cat), len(prots)))
if cat:
    print("  %-24s %7s %6s %6s %-9s %s"
          % ("genome", "gene", "hemes", "CXXCK", "KO", "definicao"))
    for r in sorted(cat, key=lambda x: -x["hemes"])[:25]:
        print("  %-24s %7d %6d %6d %-9s %s"
              % (r["genome"][:24], r["gene"], r["hemes"], r["CXXCK"],
                 r["ko"][:9], r["def"]))
print("  with CXXXCH: %d    with CX15CH: %d"
      % (sum(1 for r in prots if r["CXXXCH"]),
         sum(1 for r in prots if r["CX15CH"])))

# --- 2. tandem ----------------------------------------------------------
print("\n" + "=" * 100)
print("AGRUPAMENTOS EM TANDEM (folga de %d genes)" % VIZINHO)
por_contig = defaultdict(list)
for r in prots:
    por_contig[(r["acesso"], r["contig"])].append(r)

groups = []
for key, rs in por_contig.items():
    rs.sort(key=lambda x: x["gene"])
    atual = [rs[0]]
    for a, b in zip(rs, rs[1:]):
        if b["gene"] - a["gene"] <= VIZINHO:
            atual.append(b)
        else:
            groups.append(atual)
            atual = [b]
    groups.append(atual)

multi = sorted([g for g in groups if len(g) > 1],
               key=lambda g: -sum(r["hemes"] for r in g))
print("  clusters with 2 or more cytochromes: %d of %d"
      % (len(multi), len(groups)))
print("  cytochromes in tandem: %d of %d"
      % (sum(len(g) for g in multi), len(prots)))
print("\n  %-24s %-22s %4s %6s %-14s %s"
      % ("genome", "contig", "n", "haems", "topologias", "genes"))
for g in multi[:25]:
    tops = "+".join(r["signal"] for r in g)
    print("  %-24s %-22s %4d %6d %-14s %s"
          % (g[0]["genome"][:24], g[0]["contig"][-22:], len(g),
             sum(r["hemes"] for r in g), tops,
             ",".join(str(r["gene"]) for r in g)))
if len(multi) > 25:
    print("  ... %d more (all of them in the TSV)" % (len(multi) - 25))

misto = [g for g in multi if {"I", "II"} <= {r["signal"] for r in g}]
print("\n  clusters combining a periplasmic (I) with an exposed (II) protein: %d"
      % len(misto))
for g in misto:
    print("     %-26s genes %s, haems %s"
          % (g[0]["genome"][:26], ",".join(str(r["gene"]) for r in g),
             ",".join(str(r["hemes"]) for r in g)))

# --- grava --------------------------------------------------------------
d = os.path.join(DATA_DIR, "16_heme")
os.makedirs(d, exist_ok=True)
t = os.path.join(d, "clusters_citocromos.tsv")
with open(t, "w", newline="") as f:
    campos = list(prots[0]) + ["group", "n_no_grupo"]
    w = csv.DictWriter(f, delimiter="\t", fieldnames=campos)
    w.writeheader()
    for i, g in enumerate(groups):
        for r in g:
            line = dict(r)
            line["group"] = i
            line["n_no_grupo"] = len(g)
            w.writerow(line)
print("\ngravado: %s" % t)

print("\n" + "=" * 100)
print("HOW TO READ")
print("CXXCK at zero: no NrfA-type catalytic haem, and the giants are")
print("a wire and nothing more. CXXCK present in the giants: they are an active site, and the")
print("acceptor is the reaction that site runs.")
print("A recurrent I+II pair across different genomes: a periplasmic conduit")
print("coupled to a surface cytochrome, which is the architecture of extracellular")
print("extracellular transfer with no barrel needed. A single pair, in a single genome, is chance.")
print("\nCAUTION: tandem here means closeness of gene number on the same contig, not")
print("a confirmed operon. The same 2-gene slack as in Figure 3.")
print("=== TERMINADO: clusters_citocromos.py ===")
