#!/usr/bin/env python3
"""Circular tree of the 151 species (GTDB bac120, LG+C60+F+G), with Xiabingiota
and the sister phylum highlighted, and rings for environment, GC content,
genome size, completeness and genome type.

Uses the final tree and the GTDB metadata table already in the data directory.
Writes a PDF and the table behind every ring.

Usage
  python3 scripts/figure_tree.py --data-dir DIR
"""
import argparse
import csv
import glob
import gzip
import json
import math
import os
import re
import sys
import time
import xml.etree.ElementTree as ET
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Wedge
except ImportError:
    sys.exit("ERROR: this python has no matplotlib.\n"
             "Instale: python3 -m pip install --user matplotlib")

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
DATA_ROOT = str(_DATA.parent) if _DATA else ""
DATA_DIR = str(_DATA) if _DATA else ""
PHYLUM, SISTER = "CAIWAD01", "UBA4055"
MM = 1 / 25.4
UFB = 95
FOCO, COR_IRMAO = "#F2B701", "#7FB3D5"          # the two phyla highlighted
# name, colour, pattern in the BioSample text (the first match wins)
ENVIRONMENT = [
    ("Host-associated", "#E78AC3",
     r"\bgut\b|\bhuman\b|fa?ec(es|al)|rumen|\boral\b|\bskin\b|sponge|\bcoral\b|"
     r"insect|termite|\bmouse\b|patient|blood|sputum|stool|\bciliate|protist|"
     r"\bworm\b|\bhost\b|symbiont|\bgill|digestive|intestin"),
    ("Hot spring or hydrothermal", "#D55E00",
     r"hot spring|hydrothermal|geothermal|\bvent\b|thermal spring|fumarole|"
     r"\bgeyser"),
    ("Engineered system", "#7B4FA3",
     r"waste\s?water|sludge|sewage|bio\s?reactor|anaerobic digest|biogas|"
     r"aquaculture|biofloc|landfill|leachate|compost|activated|"
     r"drinking water|treatment plant|bioremediation|enrichment culture"),
    ("Groundwater or subsurface", "#8C5A2B",
     r"ground\s?water|aquifer|subsurface|borehole|\bcave\b|\bmine\b|"
     r"sinkhole|anchialine|\bkarst|deep biosphere|\bshale\b|coal bed|"
     r"\boil reservoir|\bwell water"),
    ("Sediment", "#4DAF6B",
     r"sediment|\bmud\b|mangrove|estuar|\bseep\b|microbial mat|\bsalt marsh"),
    ("Soil or wetland", "#B8A13A",
     r"\bsoil|rhizosphere|permafrost|\bpeat|wetland|\bbog\b|\bfen\b|\broots?\b|"
     r"\brice paddy"),
    ("Freshwater", "#56B4E9",
     r"fresh\s?water|\blake\b|\briver\b|reservoir|\bpond\b|\bstream\b|"
     r"\bspring water|limnic|\bcreek\b"),
    ("Marine water", "#0B4F8A",
     r"marine|sea\s?water|\bocean|\bsea\b|\bgulf\b|\bbay\b|coastal|saline|"
     r"brine|hypersaline|\bsalt lake")]
EMPTY_VALUES = "#E4E4E4"
# BioSample fields that say where the sample came from, most to least precise
FIELDS = ("isolation_source", "isolation source", "habitat",
          "env_local_scale", "local environmental context",
          "env_medium", "environmental medium",
          "env_broad_scale", "broad-scale environmental context",
          "metagenome-source", "metagenomic source", "host scientific name",
          "host", "project name", "sample type", "description")
# corrections checked by hand against the NCBI record (acc: environment)
CORRECT = {}
KINDS = [("Isolate", "#1F3FBF", "s"), ("Metagenome-assembled", "#F07F1A", "o"),
         ("Single cell", "#1FA64A", "^")]


def achar_meta(dado):
    if dado:
        return dado
    c = os.path.join(DATA_ROOT, "filos_candidatos_genomica_comparativa",
                     "00_gtdb_metadata", "bac120_metadata.tsv.gz")
    if os.path.exists(c):
        return c
    a = glob.glob(glob.escape(DATA_ROOT) + "/**/bac120_metadata*.tsv.gz", recursive=True)
    if not a:
        sys.exit("ERROR: could not find bac120_metadata.tsv.gz. Give it with --meta FILE")
    return a[0]


def ler_meta(path, tips):
    out = {}
    with (gzip.open if path.endswith(".gz") else open)(path, "rt",
                                                      encoding="utf-8") as f:
        ix = {c: i for i, c in enumerate(f.readline().rstrip("\n").split("\t"))}
        for l in f:
            g = l[:l.index("\t")]
            g = g[3:] if g[:3] in ("RS_", "GB_") else g
            if g in tips:
                v = l.rstrip("\n").split("\t")
                out[g] = {c: v[i] for c, i in ix.items() if i < len(v)}
                if len(out) == len(tips):
                    break
    return out


class NCBI:
    """BioSample de each genome, guardado em disco"""

    def __init__(self, path):
        self.path, self.d = path, {}
        if os.path.exists(path):
            with open(path) as f:
                self.d = json.load(f)

    def write_tsv(self):
        with open(self.path + ".tmp", "w") as f:
            json.dump(self.d, f)
        os.replace(self.path + ".tmp", self.path)

    def fetch(self, url, dados=None):
        err = None
        for i in range(4):
            try:
                q = urllib.request.Request(
                    url, data=dados,
                    headers={"User-Agent": "figura2 (pesquisa academica)"})
                with urllib.request.urlopen(q, timeout=120) as o:
                    return o.read().decode("utf-8", "replace")
            except (urllib.error.URLError, OSError) as x:
                err = x
                time.sleep(4 * (i + 1))
        print(f"  WARNING: NCBI did not answer ({err})")
        return ""

    def search(self, db, termo, retmax=500):
        r = self.fetch(f"{EUTILS}esearch.fcgi?db={db}&retmode=json&retmax={retmax}"
                      "&term=" + urllib.parse.quote(termo))
        try:
            return json.loads(r)["esearchresult"]["idlist"]
        except (ValueError, KeyError):
            return []

    def biosamples(self, gs, bs):
        """{genome: {field: value}}; bs carries the BioSamples already known."""
        missing = [g for g in gs if g not in self.d]
        if missing:
            print(f"  buscando {len(missing)} registros no NCBI", flush=True)
        # 1) the BioSample accession, from the metadata or the assembly
        for i in range(0, len(missing), 40):
            L = [g for g in missing[i:i + 40] if not bs.get(g)]
            if L:
                ids = self.search("assembly", " OR ".join(
                    g + "[Assembly Accession]" for g in L))
                if ids:
                    r = self.fetch(f"{EUTILS}esummary.fcgi?db=assembly&retmode=json"
                                  "&id=" + ",".join(ids))
                    try:
                        s = json.loads(r)["result"]
                        for u in s["uids"]:
                            bs[s[u]["assemblyaccession"]] = s[u].get("biosampleaccn")
                    except (ValueError, KeyError):
                        pass
                time.sleep(0.4)
        # 2) attributes of each BioSample
        by = {v: k for k, v in bs.items() if v and k in missing}
        A = sorted(by)
        for i in range(0, len(A), 40):
            batch = A[i:i + 40]
            ids = self.search("biosample", " OR ".join(x + "[Accession]"
                                                      for x in batch))
            time.sleep(0.4)
            if not ids:
                continue
            x = self.fetch(EUTILS + "efetch.fcgi", urllib.parse.urlencode(
                {"db": "biosample", "retmode": "xml",
                 "id": ",".join(ids)}).encode())
            time.sleep(0.4)
            try:
                root = ET.fromstring(x)
            except ET.ParseError:
                print("  WARNING: resposta do NCBI ilegivel neste lote")
                continue
            for sm in root.iter("BioSample"):
                a = sm.get("accession")
                if a not in by:
                    continue
                v = {q.get("attribute_name") or q.get("harmonized_name") or "":
                     (q.text or "") for q in sm.iter("Attribute")}
                v["description"] = (sm.findtext(".//Title") or "")[:200]
                self.d[by[a]] = v
            self.write_tsv()
        for g in missing:                 # not found: do not search again
            self.d.setdefault(g, {})
        self.write_tsv()
        return self.d


def environment(at):
    """Classify by the most precise field that matches."""
    for c in FIELDS:
        v = (at.get(c) or "").strip().lower()
        if not v or v in ("metagenome", "not applicable", "missing", "na",
                          "not collected", "none", "unknown", "aquatic",
                          "aquatic biome", "n/a", "not provided"):
            continue
        n = next((n for n, _, p in ENVIRONMENT if re.search(p, v)), None)
        if n:
            return n, f"{c}={at[c][:60]}"
    return None, ""


def as_float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


class No:
    def __init__(self):
        self.f, self.name, self.d, self.ufb = [], "", 0.0, None


def newick(t):
    root = no = No()
    stack, i = [], 0
    t = t.strip().rstrip(";")
    while i < len(t):
        c = t[i]
        if c == "(":
            stack.append(no)
            n = No()
            no.f.append(n)
            no, i = n, i + 1
        elif c == ",":
            n = No()
            stack[-1].f.append(n)
            no, i = n, i + 1
        elif c == ")":
            no, i = stack.pop(), i + 1
        else:
            m = re.match(r"([^,():]*)(?::([^,()]*))?", t[i:])
            no.name, no.d = m.group(1), float(m.group(2) or 0)
            if no.f:
                s = no.name.split("/")
                no.ufb = as_float(s[-1]) if s[-1] else None
            i += m.end()
    return root


def raiz_no_meio(root):
    """Root at the midpoint of the longest path between two species."""
    neighbour, names, k = {}, {}, [0]

    def cria(n, parent):
        i = k[0]
        k[0] += 1
        neighbour[i], names[i] = [], n.name if not n.f else None
        if parent is not None:
            neighbour[i].append((parent, n.d, n.ufb))
            neighbour[parent].append((i, n.d, n.ufb))
        for x in n.f:
            cria(x, i)
    cria(root, None)

    def longe(a):
        d, de, q = {a: 0.0}, {a: None}, [a]
        for x in q:
            for y, l, _ in neighbour[x]:
                if y not in d:
                    d[y], de[y] = d[x] + l, x
                    q.append(y)
        b = max((x for x in d if names[x]), key=d.get)
        return b, d, de
    a = longe(next(x for x in names if names[x]))[0]
    b, d, de = longe(a)
    meio, x = d[b] / 2, b
    while d[de[x]] > meio:
        x = de[x]
    y = de[x]
    l, u = next((l, u) for z, l, u in neighbour[x] if z == y)

    def build(i, parent, dist, ufb):
        n = No()
        n.d, n.ufb, n.name = dist, ufb, names[i] or ""
        n.f = [build(z, i, l2, u2) for z, l2, u2 in neighbour[i] if z != parent]
        # the old root can be left with a single child
        if len(n.f) == 1:
            f = n.f[0]
            f.d += n.d
            return f
        if not n.f:
            n.ufb = None
        return n
    r = No()
    r.f = [build(x, y, d[x] - meio, u), build(y, x, l - (d[x] - meio), u)]
    return r


def ordenar(n):
    """Smaller branches first; returns the number of tips."""
    if not n.f:
        n.n = 1
        return 1
    n.n = sum(ordenar(x) for x in n.f)
    n.f.sort(key=lambda x: x.n)
    return n.n


def leaves(n):
    return [n] if not n.f else [y for x in n.f for y in leaves(x)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=DATA_DIR)
    ap.add_argument("--meta", help="bac120_metadata.tsv.gz")
    ap.add_argument("--name", default="Xiabingiota", help="phylum name in the figure")
    a = ap.parse_args()
    arv = os.path.join(a.base, "12_final_phylogeny", "gtdb_bac120_final.treefile")
    tax = os.path.join(a.base, "09_phylogeny", "taxa.tsv")
    for c in (arv, tax):
        if not os.path.exists(c):
            sys.exit(f"ERROR: could not find {c} (is the data directory set?)")
    out_dir = os.path.join(a.base, "figures")
    os.makedirs(out_dir, exist_ok=True)
    SUPP_DIR = os.path.join(a.base, "supplementary")
    os.makedirs(SUPP_DIR, exist_ok=True)

    print("[1/3] Tree", flush=True)
    with open(arv) as f:
        r = raiz_no_meio(newick(f.read()))
    ordenar(r)
    L = leaves(r)
    tips = {n.name for n in L}
    with open(tax, encoding="utf-8") as f:
        info = {l["tip"]: l for l in csv.DictReader(f, delimiter="\t")}
    missing = tips - set(info)
    if missing:
        sys.exit(f"ERROR: species outside taxa.tsv: {sorted(missing)[:3]}")

    print("[2/3] Metadados do GTDB e do NCBI (a few minutes)", flush=True)
    M = ler_meta(achar_meta(a.meta), tips)
    without = tips - set(M)
    if len(without) > 5:
        sys.exit(f"ERROR: {len(without)} genomes outside the metadata; the file is from "
                 "same GTDB release (R232)?")
    nc = NCBI(os.path.join(out_dir, "biosample_cache.json"))
    BS = nc.biosamples(sorted(tips), {g: M.get(g, {}).get("ncbi_biosample")
                                      for g in tips})
    D = {}
    for g in tips:
        m = M.get(g, {})
        at = dict(BS.get(g) or {})
        for k, c in (("ncbi_isolation_source", "isolation_source"),
                     ("ncbi_organism_name", "description")):
            at.setdefault(c, m.get(k, ""))
        amb, by = environment(at)
        if g in CORRECT:
            amb, by = CORRECT[g], "checado by hand"
        cat = m.get("ncbi_genome_category", "").lower()
        kind = (None if not m else "Metagenome-assembled" if "metagenome" in cat
                or "environmental" in cat else "Single cell" if "single" in cat
                else "Isolate")
        D[g] = dict(env=amb, gc=as_float(m.get("gc_percentage")),
                    size=(as_float(m.get("genome_size")) or 0) / 1e6 or None,
                    comp=as_float(m.get("checkm2_completeness")), kind=kind,
                    src=by or m.get("ncbi_isolation_source", ""))

    print("[3/3] Figura", flush=True)
    sources = {f.name for f in matplotlib.font_manager.fontManager.ttflist}
    plt.rcParams.update({
        "font.family": next((f for f in ("Arial", "Helvetica", "Liberation Sans",
                                         "DejaVu Sans") if f in sources),
                            "sans-serif"),
        "font.size": 7, "pdf.fonttype": 42, "ps.fonttype": 42})
    W, H = 183, 232                     # mm: pagina inteira
    fig = plt.figure(figsize=(W * MM, H * MM))
    ax = fig.add_axes([0, 1 - 183 / H, 1, 183 / H])
    lim = 91.5
    ax.set(xlim=(-lim, lim), ylim=(-lim, lim), aspect="equal")
    ax.axis("off")

    # angles: the opening at the top, where the ring names sit
    abre = 24.0
    step = (360 - abre) / len(L)
    for i, n in enumerate(L):
        n.t = 90 - abre / 2 - step * (i + 0.5)
    P = lambda t, rr: (rr * math.cos(math.radians(t)), rr * math.sin(math.radians(t)))

    def prof(n, x):
        n.r = x
        for f in n.f:
            prof(f, x + f.d)
        if n.f:
            n.t = (n.f[0].t + n.f[-1].t) / 2
    prof(r, 0)
    R_ARV = 46.0                        # tree radius, mm
    esc = (R_ARV - 1.5) / max(n.r for n in L)
    pos = lambda n: 1.5 + n.r * esc

    # sectors: one band per phylum (a continuous run of tips)
    blocks = []
    for n in L:
        p = info[n.name]["phylum"]
        if blocks and blocks[-1][0] == p:
            blocks[-1][1].append(n)
        else:
            blocks.append((p, [n]))
    R0, PASSO, LARG = 47.6, 3.6, 3.1    # start, step and width of the rings
    aneis = ["Environment", "GC content", "Genome size", "Completeness",
             "Genome type"]
    R_FIM = R0 + PASSO * len(aneis)
    for j, (p, ns) in enumerate(blocks):
        cor = {PHYLUM: FOCO, SISTER: COR_IRMAO}.get(p)
        t1, t2 = ns[-1].t - step / 2, ns[0].t + step / 2
        ax.add_patch(Wedge((0, 0), R0 - 0.5, t1, t2, width=R0 - 6,
                           fc=cor or ("#F1F1F1" if j % 2 else "#FFFFFF"),
                           alpha=0.55 if cor else 1, lw=0, zorder=0))
        # phylum name outside the rings
        t = (t1 + t2) / 2
        name = {PHYLUM: a.name, SISTER: "Delongbacteria\n(UBA4055)"}.get(p, p)
        x, y = P(t, R_FIM + 1.6)
        vira = 90 < t % 360 < 270
        ax.text(x, y, name, rotation=t + 180 if vira else t,
                rotation_mode="anchor", ha="right" if vira else "left",
                va="center", fontsize=8 if cor else 7, linespacing=1.2,
                fontweight="bold" if cor else "normal",
                color="black" if cor else "#333333")
        if len(ns) > 1:                 # arc joining the phylum's species
            ax.add_patch(Wedge((0, 0), R_FIM + 0.9, t1 + 0.35, t2 - 0.35,
                               width=0.45, fc=cor or "#8A8A8A", lw=0))

    def branches(n):
        for f in n.f:
            x0, y0 = P(f.t, pos(n))
            x1, y1 = P(f.t, pos(f))
            ax.plot([x0, x1], [y0, y1], color="black", lw=0.5, zorder=3,
                    solid_capstyle="round")
            branches(f)
        if n.f:
            ts = [n.f[0].t + (n.f[-1].t - n.f[0].t) * k / 40 for k in range(41)]
            ax.plot(*zip(*(P(t, pos(n)) for t in ts)), color="black", lw=0.5,
                    zorder=3)
            if n.ufb is not None and n.ufb >= UFB:
                ax.plot(*P(n.t, pos(n)), "o", ms=1.5, mfc="black", mew=0, zorder=4)
    branches(r)
    for n in L:                         # line from the tip to the rings
        x0, y0 = P(n.t, pos(n) + 0.3)
        x1, y1 = P(n.t, R0 - 0.6)
        ax.plot([x0, x1], [y0, y1], color="#A0A0A0", lw=0.25, ls=(0, (1, 2)),
                zorder=2)

    # aneis
    val = lambda k: [D[g][k] for g in tips if D[g][k] is not None]
    mapping = {"gc": (LinearSegmentedColormap.from_list("gc", ["#F7F7F7", "#111111"]),
                   Normalize(math.floor(min(val("gc"))), math.ceil(max(val("gc"))))),
            "size": (LinearSegmentedColormap.from_list(
                "sz", ["#EAF5F1", "#0B6B57"]),
                Normalize(math.floor(min(val("size"))), math.ceil(max(val("size"))))),
            "comp": (LinearSegmentedColormap.from_list(
                "co", ["#FBECEC", "#7A0C17"]),
                Normalize(math.floor(min(val("comp")) / 5) * 5, 100))}
    cor_amb = {n: k for n, k, _ in ENVIRONMENT}
    kind = {n: (k, m) for n, k, m in KINDS}
    for n in L:
        d = D[n.name]
        t1, t2 = n.t - step / 2, n.t + step / 2
        for j, k in enumerate(("env", "gc", "size", "comp")):
            v = d[k]
            fc = (EMPTY_VALUES if v is None else cor_amb[v] if k == "env"
                  else mapping[k][0](mapping[k][1](v)))
            ri = R0 + PASSO * j
            ax.add_patch(Wedge((0, 0), ri + LARG, t1, t2, width=LARG, fc=fc,
                               ec="white", lw=0.25, zorder=2))
        if d["tipo"]:
            k, m = kind[d["tipo"]]
            ax.plot(*P(n.t, R0 + PASSO * 4 + LARG / 2), m, ms=3.4, mfc=k, mew=0)
    for j in range(4):                  # a thin outline, for the pale shades
        for rr in (R0 + PASSO * j, R0 + PASSO * j + LARG):
            ts = [90 - abre / 2 - (360 - abre) * k / 400 for k in range(401)]
            ax.plot(*zip(*(P(t, rr) for t in ts)), color="#9A9A9A", lw=0.3,
                    zorder=3)
    for j, s in enumerate(aneis):       # ring names, at the opening
        ax.text(0, R0 + PASSO * j + LARG / 2, s, ha="center", va="center",
                fontsize=7)

    # escala, no canto livre
    e = next(v for v in (0.5, 0.2, 0.1, 0.05) if v * esc <= 14)
    x0, y0 = -88, -84
    ax.plot([x0, x0 + e * esc], [y0, y0], color="black", lw=1, solid_capstyle="butt")
    ax.text(x0 + e * esc / 2, y0 + 1.2, f"{e:g}", ha="center", va="bottom")
    ax.text(x0, y0 - 1.2, "substitutions per site", ha="left", va="top")

    # legendas, na faixa de baixo
    leg = fig.add_axes([0, 0, 1, (H - 183) / H])
    leg.set(xlim=(0, W), ylim=(0, H - 183))
    leg.axis("off")
    kw = dict(frameon=False, fontsize=7, title_fontsize=7.5, handlelength=1.1,
              handleheight=1.1, labelspacing=0.35, borderaxespad=0,
              loc="upper left", bbox_transform=leg.transData)
    used = {D[g]["env"] for g in tips}
    h = [Patch(fc=k, label=n) for n, k, _ in ENVIRONMENT if n in used]
    if None in used:
        h.append(Patch(fc=EMPTY_VALUES, label="Not reported"))
    q = leg.legend(handles=h, title="Environment", bbox_to_anchor=(5, 46), **kw)
    q._legend_box.align = "left"
    leg.add_artist(q)
    h = [Line2D([], [], marker=m, color="none", mfc=k, mew=0, ms=5, label=n)
         for n, k, m in KINDS if n in {D[g]["tipo"] for g in tips}]
    h.append(Line2D([], [], marker="o", color="none", mfc="black", mew=0, ms=2.5,
                    label=f"UFBoot \u2265 {UFB}"))
    q = leg.legend(handles=h, title="Genome type and support",
                   bbox_to_anchor=(58, 46), **kw)
    q._legend_box.align = "left"
    for j, (k, s) in enumerate((("gc", "GC content (%)"),
                                ("size", "Genome size (Mb)"),
                                ("comp", "Completeness (%)"))):
        cm, nm = mapping[k]
        cx = fig.add_axes([118 / W, (38 - 14 * j) / H, 52 / W, 3 / H])
        q = fig.colorbar(ScalarMappable(nm, cm), cax=cx, orientation="horizontal")
        q.set_ticks([nm.vmin, (nm.vmin + nm.vmax) / 2, nm.vmax])
        q.ax.set_xticklabels([f"{v:g}" for v in q.get_ticks()])
        q.ax.tick_params(length=2, width=0.5, labelsize=7, pad=1.5)
        q.outline.set_linewidth(0.4)
        cx.set_title(s, loc="left", fontsize=7.5, pad=2)
    pdf = os.path.join(out_dir, "Figure_1.pdf")
    # nada pode sair da pagina
    fig.canvas.draw()
    for x in ax.texts:
        b = x.get_window_extent()
        if (min(b.x0, b.y0) < 0 or b.x1 > fig.bbox.x1 or b.y1 > fig.bbox.y1):
            print(f"  WARNING: text outside the page: {x.get_text()!r}")
    fig.savefig(pdf)
    plt.close(fig)

    with open(os.path.join(SUPP_DIR, "Figure_1_data.tsv"), "w", newline="",
              encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["genome", "phylum", "species", "environment", "gc_percent",
                    "genome_size_mb", "completeness", "genome_type",
                    "environment_evidence"])
        for n in L:
            d = D[n.name]
            w.writerow([n.name, info[n.name]["phylum"], info[n.name]["species"],
                        d["env"] or "not reported", d["gc"], d["size"] and
                        round(d["size"], 3), d["comp"], d["tipo"], d["src"]])
    print("\n=== SUMMARY ===")
    print(f"{len(L)} species, {len({info[g]['phylum'] for g in tips})} phyla"
          + (f" | no metadata: {', '.join(sorted(without))}" if without else ""))
    print("Environments: " + "; ".join(f"{k or 'not reported'} {v}" for k, v in
                                    Counter(D[g]["env"] for g in tips).most_common()))
    print("Tipos: " + "; ".join(f"{k} {v}" for k, v in
                                Counter(D[g]["tipo"] for g in tips).most_common()))
    print(f"\nEnvironment of the species of {PHYLUM}, to check:")
    for n in L:
        if info[n.name]["phylum"] == PHYLUM:
            print(f"  {n.name} {info[n.name]['species']}: "
                  f"{D[n.name]['env'] or 'not reported'}  [{D[n.name]['src'][:60]}]")
    print(f"\nFigura: {pdf}\n=== TERMINADO: figura2_arvore.py ===")


if __name__ == "__main__":
    main()
