#!/usr/bin/env python3
"""Are the sister group's zeros real?

Zero cytochromes in 9 of 11 genomes is too strong a result to accept without
two controls:

1. Is the sister's .faa file complete? If a proteome holds 200 proteins instead
   of 2500, the zero is a truncated file, not biology.

2. Is the zero total, or an effect of the cutoff? If the sister carries many
   proteins with 2 or 3 CXXCH, then it HAS cytochromes, only smaller ones, and
   the cutoff at 4 creates an artificial cliff. If it has nothing at any
   cutoff, the absence is complete. This changes the sentence in the paper:
   "no multi-haem cytochromes" against "smaller cytochromes only".

Usage
  python3 scripts/check_sister_zeros.py --data-dir DIR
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

CUTOFFS = [1, 2, 3, 4, 6, 10]
CXXCH = re.compile(r"(?=(C..CH))")

s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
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


def profile(path):
    open_maybe_gzip = gzip.open if path.endswith(".gz") else open
    n_prot, aa, hist = 0, 0, {}
    pid, buf = None, []
    def fecha():
        nonlocal n_prot, aa
        if pid is None:
            return
        seq = "".join(buf).replace("*", "")
        n_prot += 1
        aa += len(seq)
        n = len(CXXCH.findall(seq))
        if n:
            hist[n] = hist.get(n, 0) + 1
    with open_maybe_gzip(path, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                fecha()
                pid, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    fecha()
    return n_prot, aa, hist


def median(v):
    v = sorted(v)
    return float("nan") if not v else (
        v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2)


dados = []
for acc in sorted(phylum, key=lambda x: (phylum[x] != "Xiabingiota", name[x])):
    p = acha_faa(acc)
    if p is None:
        continue
    n_prot, aa, hist = profile(p)
    dados.append({"name": name[acc], "phylum": phylum[acc], "prot": n_prot,
                  "aa": aa, "hist": hist, "mb": mb.get(acc, float("nan")),
                  "arq": os.path.basename(p)})

# ---------------- controle 1 ----------------
print("\n" + "=" * 86)
print("CONTROL 1: IS THE SISTER'S PROTEOME COMPLETE?")
print("%-26s %-15s %8s %10s %7s %9s"
      % ("genome", "phylum", "proteins", "aminoac.", "Mb", "prot/Mb"))
for d in dados:
    print("%-26s %-15s %8d %10d %7.2f %9.0f"
          % (d["name"][:26], d["phylum"][:15], d["prot"], d["aa"], d["mb"],
             d["prot"] / d["mb"] if d["mb"] == d["mb"] else float("nan")))
for f_ in ("Xiabingiota", "Delongbacteria"):
    sub = [d for d in dados if d["phylum"] == f_]
    if sub:
        print("  %s: median %d proteins, %.0f per Mb"
              % (f_, median([d["prot"] for d in sub]),
                 median([d["prot"] / d["mb"] for d in sub if d["mb"] == d["mb"]])))
print("\nIf proteins/Mb is alike in both phyla, the proteomes are comparable")
print("and the cytochrome zero is not a missing file. Gene density in")
print("a bacterium sits near 900 per Mb; far below that is suspect.")

# ---------------- controle 2 ----------------
print("\n" + "=" * 86)
print("CONTROL 2: IS THE ZERO TOTAL, OR IS IT THE CUTOFF?")
print("%-26s %-15s %s" % ("genome", "phylum",
                          "  ".join(">=%-3d" % c for c in CUTOFFS)))
for d in dados:
    conta = ["%5d" % sum(n for k, n in d["hist"].items() if k >= c) for c in CUTOFFS]
    print("%-26s %-15s %s" % (d["name"][:26], d["phylum"][:15], " ".join(conta)))
print()
for f_ in ("Xiabingiota", "Delongbacteria"):
    sub = [d for d in dados if d["phylum"] == f_]
    if not sub:
        continue
    med = []
    for c in CUTOFFS:
        med.append(median([sum(n for k, n in d["hist"].items() if k >= c)
                            for d in sub]))
    print("  %-16s median per cutoff: %s"
          % (f_, "  ".join("%5.1f" % m for m in med)))

print("\n" + "=" * 86)
print("HOW TO READ")
print("A sister with high counts at >=1 and >=2 but zero at >=4 has cytochromes,")
print("only small ones, and the text should say 'no large multi-haem cytochromes'.")
print("A sister near zero at every cutoff: the absence is complete, and it is worth")
print("writing that the sister group has no multi-haem cytochrome.")
print("\nAn isolated CXXCH turns up by chance in any proteome, so the")
print("the >=1 cutoff is not a measure of cytochromes: it serves only to show that the")
print("the search worked on the sister's proteome. The number that decides is >=4.")
print("=== TERMINADO: confere_zeros_irmao.py ===")
