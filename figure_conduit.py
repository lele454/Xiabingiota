#!/usr/bin/env python3
"""The conduit figure, second version: three questions, three comparative panels.

The first version drew 17 proteins as near-identical lines. The regularity that
makes the finding interesting was exactly what drained the contrast out of the
drawing, and no difference could be read off it. This version changes the
logic:

  a) GENE MAP of the loci, with arrows to scale in base pairs and strand.
     Answers what a locus is and who the neighbours are.
  b) SCATTER of haems against residues per haem, the phylum's 176 proteins plus
     the references. Answers where the phylum sits relative to what is known.
  c) CV of the spacing against the null. Answers whether the arrangement is
     regular.

Needs coordinates in the .faa header (prodigal format, "# start # end #
strand #"). Without them panel a falls back to gene number at a fixed width and
says so.

Usage
  python3 scripts/figure_conduit.py --data-dir DIR
"""
import csv, glob, gzip, json, os, re, sys
import urllib.parse, urllib.request

import matplotlib

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow
import numpy as np

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []
DATA_DIR = next((b for b in DATA_DIR_CANDIDATES if os.path.isdir(b)), None)
if DATA_DIR is None:
    sys.exit("ERROR: data directory not found. Set XIABINGIOTA_DATA or pass --data-dir")
print("Base:", DATA_DIR)
FIG_DIR = os.path.join(DATA_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)
SUPP_DIR = os.path.join(DATA_DIR, "supplementary")
os.makedirs(SUPP_DIR, exist_ok=True)
OUT_DIR = os.path.join(FIG_DIR, "Figure_4.pdf")

N_LOCI = 5
CXXCH = re.compile(r"(?=(C..CH))")
LIPOBOX = re.compile(r"[LVIAMFGST][ASTVIG][GASNQ]C")
STRONG = set("ILVFMWC")
KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5,
      "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9,
      "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9,
      "Y": -1.3, "V": 4.2}
np.random.seed(20261225)

# neighbours worth labelling on the map
TAGS = [("K15876", "NrfH"), ("K26960", "Bst-red"), ("K00127", "Fdh\u03b3"),
        ("K04013", "NrfB"), ("K03385", "NrfA"), ("K10535", "octa"),
        ("K02199", "CcmG"), ("K03286", "OmpA")]
REFS = [("MtrA", 'protein_name:"decaheme cytochrome c MtrA" AND organism_name:"Shewanella oneidensis"'),
        ("MtrC", 'gene:mtrC AND organism_name:"Shewanella oneidensis" AND length:[600 TO 800]'),
        ("OmcA", 'gene:omcA AND organism_name:"Shewanella oneidensis" AND length:[600 TO 850]'),
        ("NrfB", 'gene:nrfB AND organism_name:"Escherichia coli" AND reviewed:true'),
        ("OmcS", 'gene:omcS AND organism_name:"Geobacter sulfurreducens" AND reviewed:true')]
API = "https://rest.uniprot.org/uniprotkb/search?"


def hidro(seq, jan=19, cutoff=1.6, minf=9):
    if len(seq) < jan:
        return 0
    v = [KD.get(c, 0.0) for c in seq]
    f = [1 if c in STRONG else 0 for c in seq]
    s, nf, picos, inside = sum(v[:jan]), sum(f[:jan]), 0, False
    for i in range(len(seq) - jan + 1):
        if i:
            s += v[i + jan - 1] - v[i - 1]
            nf += f[i + jan - 1] - f[i - 1]
        alto = s / jan >= cutoff and nf >= minf
        if alto and not inside:
            picos += 1
        inside = alto
    return picos


def topologia(seq):
    n = seq[:45]
    m = LIPOBOX.search(n)
    if m and 12 <= m.end() <= 42 and hidro(n[:m.end()], 11, 1.4, 5):
        return "II"
    return "I" if hidro(seq[:30], 11, 1.8, 6) else "-"


def cv_espaco(pos):
    if len(pos) < 3:
        return float("nan")
    e = np.diff(pos)
    return float(np.std(e, ddof=1) / np.mean(e)) if np.mean(e) else float("nan")


def cv_nulo(n, comp, reps=300):
    out = [cv_espaco(np.sort(np.random.choice(comp - 5, size=n, replace=False)))
           for _ in range(reps)]
    return float(np.nanmedian(out))


# ---------------- genomes and names ----------------
s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
if not os.path.exists(s1):
    sys.exit("ERROR: could not find Table_S1_genomes.tsv")
target, name, phylum = [], {}, {}
with open(s1) as f:
    for line in csv.DictReader(f, delimiter="\t"):
        a = (line.get("Accession") or "").strip()
        if a and (line.get("Phylum") or "").strip() in ("Xiabingiota",
                                                          "Delongbacteria"):
            target.append(a)
            name[a] = (line.get("Genome") or "").strip()
            phylum[a] = (line.get("Phylum") or "").strip()
NAMES = {}
for p in (os.path.join(DATA_DIR, "nomes.tsv"),
          os.path.join(DATA_DIR, "supplementary", "nomes.tsv")):
    if os.path.exists(p):
        with open(p) as f:
            r = csv.reader(f, delimiter="\t")
            next(r, None)
            NAMES = {a.strip(): b.strip() for a, b, *_ in r if b.strip()}
        break

ko_idx = {}
for p in sorted(glob.glob(os.path.join(DATA_DIR, "15_functional_profile",
                                       "annotation_*.tsv"))):
    with open(p, errors="replace") as f:
        header = [c.strip().lower() for c in f.readline().rstrip("\n").split("\t")]
        ip = header.index("protein") if "protein" in header else 0
        ik = header.index("ko") if "ko" in header else None
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if len(c) <= ip or ik is None or len(c) <= ik:
                continue
            m = re.match(r"(GC[AF]_\d+\.\d+)__(\d+)$", c[ip].strip())
            if m:
                ko_idx[(m.group(1), int(m.group(2)))] = c[ik].strip()

HEADER = re.compile(r"(\S+)\s+#\s*(\d+)\s*#\s*(\d+)\s*#\s*(-?1)\s*#")
genes, sem_coord = [], 0
for acc in target:
    for pad in ("**/%s*.faa" % acc, "**/%s*.faa.gz" % acc):
        h = glob.glob(os.path.join(DATA_DIR, pad), recursive=True)
        if h:
            path = sorted(h, key=len)[0]
            break
    else:
        continue
    open_maybe_gzip = gzip.open if path.endswith(".gz") else open
    idx, header, buf = -1, None, []

    def fecha():
        global sem_coord
        if header is None:
            return
        seq = "".join(buf).replace("*", "")
        m = HEADER.match(header)
        pid = m.group(1) if m else header.split()[0]
        mm = re.match(r"(.+)_(\d+)$", pid)
        contig = mm.group(1) if mm else pid
        gene = int(mm.group(2)) if mm else 0
        if m:
            ini, end, fita = int(m.group(2)), int(m.group(3)), int(m.group(4))
        else:
            sem_coord += 1
            ini, end, fita = gene * 1200, gene * 1200 + 900, 1
        pos = [x.start() for x in CXXCH.finditer(seq)]
        genes.append({"acc": acc, "phylum": phylum[acc],
                      "rot": NAMES.get(name[acc], name[acc]),
                      "contig": contig, "gene": gene, "ini": ini, "fim": end,
                      "fita": fita, "aa": len(seq), "pos": pos,
                      "hemes": len(pos), "idx": idx,
                      "ko": ko_idx.get((acc, idx), ""),
                      "topo": topologia(seq) if len(pos) >= 4 else ""})
    with open_maybe_gzip(path, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                fecha()
                idx += 1
                header, buf = ln[1:].rstrip("\n"), []
            else:
                buf.append(ln.strip())
    fecha()

CLASSES = [
    ("cit_g", "cytochrome, \u2265 20 haems", "#4A1486"),
    ("cit_m", "cytochrome, 10-19 haems", "#807DBA"),
    ("cit_p", "cytochrome, 4-9 haems", "#BCBDDC"),
    ("nrfh", "quinol dehydrogenase (NrfH)", "#1B7837"),
    ("bst", "disulfide reductase", "#D95F0E"),
    ("ccm", "cytochrome c maturation", "#2166AC"),
    ("other", "other annotated", "#9A9A9A"),
    ("nada", "no KO assignment", "#DDDDDD"),
]
COLOUR = {k: c for k, _r, c in CLASSES}


def klass(g):
    if g["hemes"] >= 20:
        return "cit_g"
    if g["hemes"] >= 10:
        return "cit_m"
    if g["hemes"] >= 4:
        return "cit_p"
    if g["ko"] in ("K15876", "K02826"):
        return "nrfh"
    if g["ko"] in ("K26960", "K05838"):
        return "bst"
    if g["ko"] in ("K02199", "K02198", "K02197", "K06196", "K07399"):
        return "ccm"
    return "other" if g["ko"] else "nada"


for g in genes:
    g["classe"] = klass(g)
cits = [g for g in genes if g["hemes"] >= 4]
print("genes read: %d | cytochromes: %d" % (len(genes), len(cits)))
if sem_coord:
    print("WARNING: %d proteins with no coordinate in the header; panel a falls back on"
          " a fixed width for those." % sem_coord)
for g in cits:
    g["cv"] = cv_espaco(g["pos"])
    g["cv0"] = cv_nulo(g["hemes"], g["aa"]) if g["hemes"] >= 3 else float("nan")

# ---------------- referencias ----------------
refs = []
for rot, consulta in REFS:
    url = API + urllib.parse.urlencode(
        {"query": consulta, "fields": "accession,sequence", "format": "json",
         "size": "1"})
    try:
        with urllib.request.urlopen(url, timeout=40) as r:
            d = json.load(r)
    except Exception as e:
        print("  %s: rede failed (%s)" % (rot, str(e)[:38]))
        continue
    res = d.get("results") or []
    if not res:
        print("  %s: UniProt returned nothing" % rot)
        continue
    seq = (res[0].get("sequence") or {}).get("value", "")
    pos = [m.start() for m in CXXCH.finditer(seq)]
    if len(pos) < 4:
        continue
    refs.append({"rot": rot, "acesso": res[0].get("primaryAccession", "?"),
                 "aa": len(seq), "hemes": len(pos), "cv": cv_espaco(pos),
                 "cv0": cv_nulo(len(pos), len(seq))})
    print("  %s: %s, %d aa, %d haems" % (rot, refs[-1]["acesso"], len(seq), len(pos)))

# ---------------- choose the loci, in both phyla ----------------
por_contig = {}
for g in genes:
    por_contig.setdefault((g["acc"], g["contig"]), []).append(g)
for k in por_contig:
    por_contig[k].sort(key=lambda x: x["gene"])


def candidates(qual_filo, min_cits):
    out = []
    for k, gs in por_contig.items():
        if phylum.get(k[0]) != qual_filo:
            continue
        c = [x for x in gs if x["hemes"] >= 4]
        if len(c) < min_cits:
            continue
        g0, g1 = min(x["gene"] for x in c), max(x["gene"] for x in c)
        if g1 - g0 > 8:
            continue
        janela = [x for x in gs if g0 - 2 <= x["gene"] <= g1 + 2]
        tops = {x["topo"] for x in c}
        out.append({"genes": janela, "cits": c, "phylum": qual_filo,
                    "haems": sum(x["hemes"] for x in c),
                    "misto": 1 if {"I", "II"} <= tops else 0,
                    "tags": sum(1 for x in janela
                                if x["classe"] in ("nrfh", "bst", "ccm"))})
    out.sort(key=lambda d: (-d["misto"], -d["tags"], -d["haems"]))
    return out


xi = candidates("Xiabingiota", 2)[:N_LOCI]
# in the sister ONE cytochrome is enough: that is the point of the comparison
de = candidates("Delongbacteria", 1)[:2]
print("loci: Xiabingiota %d, Delongbacteria %d" % (len(xi), len(de)))
if not de:
    print("  (the sister has no cytochrome locus: the figure will say so)")
rows = xi + de

# ---------------- desenho: um painel so ----------------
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
WIDTH_MM = 183.0
HEIGHT_MM = 27 + 11.0 * max(len(rows), 1)
fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4))
base = 23.0 / HEIGHT_MM          # bottom strip: x axis plus legend
ax = fig.add_axes([0.205, base, 0.782, 0.985 - base])

HEIGHT = 0.34
maxkb = max((max(x["fim"] for x in L["genes"])
             - min(x["ini"] for x in L["genes"])) / 1000.0
            for L in rows) if rows else 1
ticks, labs, cores_lab = [], [], []
for y, L in enumerate(rows):
    gsx = L["genes"]
    x0 = min(x["ini"] for x in gsx)
    for g in gsx:
        a, b = (g["ini"] - x0) / 1000.0, (g["fim"] - x0) / 1000.0
        width = b - a
        ponta = min(width * 0.42, 0.20)
        cor = COLOUR[g["classe"]]
        xi_, dx = (a, width) if g["fita"] > 0 else (b, -width)
        ax.add_patch(FancyArrow(xi_, y, dx, 0, width=HEIGHT,
                                head_width=HEIGHT * 1.4, head_length=ponta,
                                length_includes_head=True, lw=0.25,
                                facecolor=cor, edgecolor="white", zorder=3))
        if g["hemes"] >= 4:
            claro = g["classe"] == "cit_p"
            if width > 0.30:
                ax.text((a + b) / 2.0, y, str(g["hemes"]), ha="center",
                        va="center", fontsize=5.6,
                        color="#222222" if claro else "white",
                        fontweight="bold", zorder=5)
            else:
                ax.text((a + b) / 2.0, y - HEIGHT * 0.95, str(g["hemes"]),
                        ha="center", va="bottom", fontsize=5.2,
                        color=COLOUR["cit_g"], fontweight="bold", zorder=5)
            if g["topo"] in ("I", "II"):
                xc = (a - maxkb * 0.011) if g["fita"] > 0 else (b + maxkb * 0.011)
                ax.plot([xc], [y], marker="o", ms=3.0,
                        mfc=(COLOUR["cit_g"] if g["topo"] == "II" else "white"),
                        mec=COLOUR["cit_g"], mew=0.6, zorder=6, clip_on=False)
    ticks.append(y)
    labs.append(L["cits"][0]["rot"][:26])
    cores_lab.append("black" if L["phylum"] == "Xiabingiota" else "#555555")

# separator between the phyla
if xi and de:
    ax.axhline(len(xi) - 0.5, color="#999999", lw=0.6, ls=(0, (3, 2)))
ax.set_yticks(ticks)
ax.set_yticklabels(labs, fontsize=6, style="italic")
for t, c in zip(ax.get_yticklabels(), cores_lab):
    t.set_color(c)
ax.set_ylim(len(rows) - 0.4, -0.7)
ax.set_xlim(-maxkb * 0.016, maxkb * 1.02)
ax.set_xlabel("kb along contig", labelpad=2)
for sp in ("top", "right", "left"):
    ax.spines[sp].set_visible(False)
ax.tick_params(axis="y", length=0)

# key: a matplotlib legend, two rows, below the axis
usadas = {g["classe"] for L in rows for g in L["genes"]}
handles = [plt.Rectangle((0, 0), 1, 1, facecolor=c, edgecolor="white", lw=0.25,
                         label=rot)
           for k, rot, c in CLASSES if k in usadas]
handles += [plt.Line2D([], [], marker="o", ls="none", ms=3.4, mfc="white",
                       mec=COLOUR["cit_g"], mew=0.6,
                       label="type I signal peptide"),
            plt.Line2D([], [], marker="o", ls="none", ms=3.4,
                       mfc=COLOUR["cit_g"], mec=COLOUR["cit_g"], mew=0.6,
                       label="lipobox")]
fig.legend(handles=handles, loc="lower center",
           bbox_to_anchor=(0.595, 0.012), ncols=4, frameon=False,
           fontsize=5.6, handlelength=1.1, handleheight=0.9,
           columnspacing=1.1, labelspacing=0.45, borderpad=0.0)

# Shows: Figure 5: cytochrome gene loci in Xiabingiota and in the sister
#        phylum, drawn to scale in kb with strand. Arrows are genes, coloured
#        by family; cytochromes carry their haem count, and a circle on the
#        baseline marks the predicted N-terminal topology (open type I, filled
#        lipobox). Rows above the dashed line are Xiabingiota, below it
#        Delongbacteria. See the printed table for the values.
# Methods:
# 1. Gene coordinates and strand come from the prodigal headers of the
#    proteomes; proteins without coordinates get a fixed width and are counted
#    in a warning.
# 2. A Xiabingiota locus is two or more cytochromes of four or more CXXCH
#    motifs within eight genes on one contig; those shown mix type I with
#    lipobox topology and carry the most named neighbours. For the sister
#    phylum a single cytochrome is enough, since that is the comparison.
# 3. Haem positions are CXXCH matches found with an overlapping search.
# 4. Gene families come from the KOfam assignment of each protein; the sister
#    phylum has no annotation table, so its genes show as unassigned.
# 5. Topology marks are sequence rules, not a trained predictor.
fig.savefig(OUT_DIR)
plt.close(fig)
print("\ngravado: %s" % OUT_DIR)

t = os.path.join(SUPP_DIR, "Figure_4_data.tsv")
with open(t, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["conjunto", "phylum", "label", "contig", "gene", "inicio", "fim",
                "fita", "aa", "hemes", "aa_por_heme", "topologia", "KO",
                "cv", "cv_nulo"])
    for g in cits:
        w.writerow([g["phylum"], g["phylum"], g["rot"], g["contig"], g["gene"], g["ini"],
                    g["fim"], g["fita"], g["aa"], g["hemes"],
                    round(g["aa"] / g["hemes"], 1), g["topo"], g["ko"] or "",
                    round(g["cv"], 3) if g["cv"] == g["cv"] else "",
                    round(g["cv0"], 3) if g["cv0"] == g["cv0"] else ""])
    for r in refs:
        w.writerow(["referencia", "-", r["rot"], r["acesso"], "", "", "", "",
                    r["aa"], r["hemes"], round(r["aa"] / r["hemes"], 1), "",
                    "", round(r["cv"], 3), round(r["cv0"], 3)])
print("  (the references and the CV live in the TSV and the text, not the figure)")
print("gravado: %s" % t)
print("=== TERMINADO: figura5_conduite.py ===")
