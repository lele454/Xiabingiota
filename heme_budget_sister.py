#!/usr/bin/env python3
"""The phylum's haem budget is high compared with what?

All the multi-haem material in the paper is Xiabingiota alone. The missing
contrast needs no KOfam: CXXCH can be counted straight off the sequence, and
the .faa files of all 22 genomes are already in the data directory. This script
applies the SAME criterion to both phyla and compares the budgets.

It matters because the sister MAKES its own haem (JAFGUZ01 recovered the genes
at E = 1e-146). If the sister uses little and Xiabingiota uses a great deal,
the paper's paradox is real. If it uses just as much, the cytochrome set is
ancestral and only the synthesis was lost.

Usage
  python3 scripts/heme_budget_sister.py --data-dir DIR
"""
import csv, glob, gzip, os, re, sys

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

MIN_HAEMS = 4                       # the same cutoff used in the paper
CXXCH = re.compile(r"(?=(C..CH))")  # lookahead: pega motivos sobrepostos

s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
if not os.path.exists(s1):
    sys.exit("ERROR: could not find Table_S1_genomes.tsv")
phylum, name, mb = {}, {}, {}
with open(s1) as f:
    r = csv.DictReader(f, delimiter="\t")
    campos = r.fieldnames or []
    for line in r:
        a = (line.get("Accession") or "").strip()
        if not a:
            continue
        phylum[a] = (line.get("Phylum") or "").strip()
        name[a] = (line.get("Genome") or "").strip()
        for c in campos:
            cl = c.strip().lower()
            if "size" in cl or cl.endswith("(mb)"):
                try:
                    mb[a] = float((line.get(c) or "").replace(",", "").strip())
                    break
                except ValueError:
                    pass


def acha_faa(acc):
    for pattern in ("**/%s*.faa" % acc, "**/%s*.faa.gz" % acc,
                   "**/%s*.protein.faa" % acc):
        hits = glob.glob(os.path.join(DATA_DIR, pattern), recursive=True)
        if hits:
            return sorted(hits, key=len)[0]
    return None


def conta(path):
    """Return a list of (id, length, n_haems) for proteins with >= MIN_HAEMS."""
    open_maybe_gzip = gzip.open if path.endswith(".gz") else open
    out, pid, buf = [], None, []
    def fecha():
        if pid is None:
            return
        seq = "".join(buf).replace("*", "")
        n = len(CXXCH.findall(seq))
        if n >= MIN_HAEMS:
            out.append((pid, len(seq), n))
    with open_maybe_gzip(path, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                fecha()
                pid, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    fecha()
    return out


def median(v):
    v = sorted(v)
    return float("nan") if not v else (
        v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2)


rows, missing = [], []
for acc in sorted(phylum, key=lambda x: (phylum[x] != "Xiabingiota", name[x])):
    p = acha_faa(acc)
    if p is None:
        missing.append(name[acc])
        continue
    prots = conta(p)
    total = sum(n for _, _, n in prots)
    rows.append({"name": name[acc], "phylum": phylum[acc], "n": len(prots),
                   "haems": total, "largest": max((n for _, _, n in prots), default=0),
                   "mb": mb.get(acc, float("nan"))})

if not rows:
    sys.exit("ERROR: found no .faa at all. Check where the genomes are.")

print("proteomas lidos: %d" % len(rows))
print("\n" + "=" * 80)
print("CYTOCHROMES WITH >= %d CXXCH MOTIFS, THE SAME CRITERION IN BOTH PHYLA" % MIN_HAEMS)
print("%-26s %-15s %6s %7s %7s %6s %8s"
      % ("genome", "phylum", "citocr", "haems", "largest", "Mb", "haems/Mb"))
for l in rows:
    print("%-26s %-15s %6d %7d %7d %6.2f %8.1f"
          % (l["name"][:26], l["phylum"][:15], l["n"], l["haems"], l["largest"],
             l["mb"], l["haems"] / l["mb"] if l["mb"] == l["mb"] else float("nan")))

print("\n" + "=" * 80)
print("SUMMARY")
for f_ in ("Xiabingiota", "Delongbacteria"):
    sub = [l for l in rows if l["phylum"] == f_]
    if not sub:
        continue
    print("\n  %s (%d genomes):" % (f_, len(sub)))
    print("     cytochromes per genome median %6.1f   range %d to %d"
          % (median([l["n"] for l in sub]),
             min(l["n"] for l in sub), max(l["n"] for l in sub)))
    print("     haems per genome      median %6.1f   range %d to %d"
          % (median([l["haems"] for l in sub]),
             min(l["haems"] for l in sub), max(l["haems"] for l in sub)))
    print("     largest cytochrome    median %6.1f   max %d"
          % (median([l["largest"] for l in sub]), max(l["largest"] for l in sub)))
    dens = [l["haems"] / l["mb"] for l in sub if l["mb"] == l["mb"]]
    if dens:
        print("     haems per Mb           median %6.1f" % median(dens))

x = [l for l in rows if l["phylum"] == "Xiabingiota"]
d = [l for l in rows if l["phylum"] == "Delongbacteria"]
if x and d:
    for rot, ch in (("cytochromes", "n"), ("haems", "haems")):
        mx, md = median([l[ch] for l in x]), median([l[ch] for l in d])
        if md > 0:
            print("\n  ratio of the medians, %s: %.2f fold" % (rot, mx / md))
        elif mx > 0:
            print("\n  %s: sister median zero, Xiabingiota %.0f" % (rot, mx))

if missing:
    print("\nWARNING: no .faa, skipped: %s" % ", ".join(missing))

print("\n" + "=" * 80)
print("HOW TO READ")
print("A sister with few cytochromes and Xiabingiota with many: the phylum lost the")
print("synthesis AND expanded the demand. The paper's paradox is real and the title")
print("holds. A sister with just as many: the set is ancestral, and only the synthesis")
print("was lost, and the sentence changes - still a finding, but a different one.")
print("\nMETHOD CAVEAT: CXXCH counts motifs, not confirmed haems; the cutoff of %d"
      % MIN_HAEMS)
print("is the same as the paper's, so the comparison is internal and valid whatever")
print("is the motif bias. The signal peptide is left out because it would require")
print("SignalP nos 22 - os 69%% do artigo continuam so de Xiabingiota ate la.")
print("=== TERMINADO: orcamento_hemo_irmao.py ===")
