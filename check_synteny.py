#!/usr/bin/env python3
"""Are the gene clusters in panel b of the multi-haem figure real?

The figure builds synteny from the number at the end of the protein ID. That
number is the record's index in the genome's .faa file, which runs through the
whole file, whereas prodigal numbers genes PER CONTIG. Within one contig the
two run together; across a contig boundary they do not. So two consecutive
indices can be genes on different contigs, which are not neighbours at all.

This script resolves every multi-haem protein to its contig and its position
within it, rebuilds the clusters both ways and shows what changes. It writes
15_functional_profile/multiheme_contigs.tsv, which the figure can use instead.

It changes neither the figure nor any file of the test.

Usage
  python3 scripts/check_synteny.py --data-dir DIR
"""
import csv, glob, os, re, sys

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
MARGIN, MINIMUM = 3, 3
SKIP = {"gunc_db", "genomad_db", "dbcan_db", "deepsig", "checkm_db",
         "gtdbtk_db", "kofam"}
OUT_DIR = os.path.join(DATA_DIR, "15_functional_profile", "multiheme_contigs.tsv")


def hemes(s):
    return len(re.findall(r"(?=C..C[HK])", s))


def read_seqs(path):
    out, h, buf = [], None, []
    with open(path, errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                if h is not None:
                    out.append((h, "".join(buf)))
                h, buf = ln[1:].strip(), []
            else:
                buf.append(ln.strip().replace("*", "").replace(" ", ""))
    if h is not None:
        out.append((h, "".join(buf)))
    return out


def fastas():
    out = []
    for root, dirs, arqs in os.walk(DATA_DIR):
        dirs[:] = [d for d in dirs if d not in SKIP and not d.startswith(".")]
        out += [os.path.join(root, a) for a in arqs if a.endswith(".faa")]
    return out


def part(pid):
    m = re.match(r"(GC[AF]_\d+(?:\.\d+)?)\D*?(\d+)$", pid)
    return (m.group(1), int(m.group(2))) if m else ("", -1)


# ----------------------------------------------------------- 1. read the table
tabs = [p for p in sorted(glob.glob(os.path.join(
    DATA_DIR, "15_functional_profile", "multiheme_*.tsv")))
    if "neighbour" not in os.path.basename(p)
    and "contigs" not in os.path.basename(p)]
if not tabs:
    sys.exit("ERROR: could not find 15_functional_profile/multiheme_*.tsv")
rows = []
for p in tabs:
    with open(p) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("protein"):
                rows.append(r)
print("multi-haem proteins in the table: %d" % len(rows))

# ------------------------------------------- 2. resolver contig e posicao
arqs = fastas()
cache = {}
resolvido, falhou = [], []
for r in rows:
    pid = r["protein"].strip()
    acc, idx = part(pid)
    if acc not in cache:
        target = [p for p in arqs
                if os.path.basename(p) in (acc + ".faa",
                                           acc.replace(".", "_") + ".faa")]
        cache[acc] = read_seqs(target[0]) if target else None
    regs = cache[acc]
    if not regs or not (0 <= idx < len(regs)):
        falhou.append(pid)
        continue
    h, sq = regs[idx]
    esperado = (r.get("length") or "").strip()
    if esperado.isdigit() and len(sq) != int(esperado):
        falhou.append(pid + " (comprimento does not match)")
        continue
    tok = h.split()[0]
    contig, _, gene = tok.rpartition("_")
    resolvido.append({"protein": pid, "species": (r.get("species") or "").strip(),
                      "KO": (r.get("KO") or "").strip(), "index": idx,
                      "contig": contig, "gene": int(gene) if gene.isdigit() else -1,
                      "length": len(sq), "CXXCH": hemes(sq)})

print("resolved: %d | not resolved: %d" % (len(resolvido), len(falhou)))
for x in falhou[:8]:
    print("   " + x)

os.makedirs(os.path.dirname(OUT_DIR), exist_ok=True)
with open(OUT_DIR, "w", newline="") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=[
        "protein", "species", "KO", "index", "contig", "gene", "length", "CXXCH"])
    w.writeheader()
    for d in sorted(resolvido, key=lambda d: (d["species"], d["index"])):
        w.writerow(d)
print("gravado:", OUT_DIR)

# -------------------------------------------------- 3. cluster both ways
def agrupa(items, key):
    items = sorted(items, key=key)
    blocks, b = [], []
    for x in items:
        if b and key(x) - key(b[-1]) > MARGIN:
            if len(b) >= MINIMUM:
                blocks.append(b)
            b = []
        b.append(x)
    if len(b) >= MINIMUM:
        blocks.append(b)
    return blocks


porsp = {}
for d in resolvido:
    porsp.setdefault(d["species"], []).append(d)

print("\n=== AGRUPAMENTOS ===")
print("%-28s %10s %10s %s" % ("genome", "by index", "by contig", "cruzam borda"))
tot_a = tot_b = tot_cruza = 0
detail = []
for sp in sorted(porsp):
    items = porsp[sp]
    a = agrupa(items, lambda x: x["index"])
    b = []
    for contig in {x["contig"] for x in items}:
        b += agrupa([x for x in items if x["contig"] == contig],
                    lambda x: x["gene"])
    cruza = [bl for bl in a if len({x["contig"] for x in bl}) > 1]
    tot_a += len(a); tot_b += len(b); tot_cruza += len(cruza)
    print("%-28s %10d %10d %s" % (sp[:28], len(a), len(b),
                                  len(cruza) if cruza else ""))
    for bl in cruza:
        detail.append((sp, bl))

print("\ntotal: %d clusters by index, %d by contig, %d cross a boundary"
      % (tot_a, tot_b, tot_cruza))

if detail:
    print("\n=== THOSE THAT CROSS A CONTIG BOUNDARY ===")
    for sp, bl in detail:
        print("  %s" % sp)
        for x in bl:
            print("    indice %-6d %-26s gene %-5d %s"
                  % (x["index"], x["contig"][:26], x["gene"], x["KO"]))

# ------------------------------------------- 4. as duas afirmacoes da figura
print("\n=== AS AFIRMACOES DO PAINEL b ===")
print("NrfH (K15876) colado em NrfA (K03385):")
for sp in sorted(porsp):
    items = porsp[sp]
    for a in [x for x in items if x["KO"] == "K03385"]:
        neighbour = [x for x in items if x["KO"] == "K15876"
               and x["contig"] == a["contig"] and abs(x["gene"] - a["gene"]) <= 2]
        longe = [x for x in items if x["KO"] == "K15876"
                 and (x["contig"] != a["contig"]
                      or abs(x["gene"] - a["gene"]) > 2)]
        print("  %-28s NrfA %s gene %d -> NrfH adjacente: %s%s"
              % (sp[:28], a["contig"][:22], a["gene"],
                 "yes" if neighbour else "no",
                 "" if neighbour else (" (NrfH exists elsewhere)" if longe else
                                 " (there is no NrfH in this genome)")))

print("\noctahaem (K10535) between NrfB (K04013) and NrfH (K15876):")
for sp in sorted(porsp):
    items = porsp[sp]
    for o in [x for x in items if x["KO"] == "K10535"]:
        neighbour = sorted([x for x in items if x["contig"] == o["contig"]
                      and abs(x["gene"] - o["gene"]) <= 2],
                     key=lambda x: x["gene"])
        print("  %-28s octaheme %s gene %d" % (sp[:28], o["contig"][:22], o["gene"]))
        for x in neighbour:
            print("      gene %-5d %-10s %s" % (x["gene"], x["KO"],
                                                "<- o octaheme"
                                                if x["protein"] == o["protein"]
                                                else ""))

print("\n=== TERMINADO: confere_sintenia.py ===")
