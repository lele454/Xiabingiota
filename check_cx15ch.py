#!/usr/bin/env python3
"""Is the CX15CH in 24 proteins real, or is the regular expression pairing
neighbours?

CX15CH is the motif of the unusual haem of MccA, an octahaem sulfite reductase.
If it is real, it names the acceptor's chemistry. But in a dense array of
CXXCH, the cysteine of one motif can fall 15 residues from the histidine of
another by chance, and the regular expression counts that as a new motif.

The test: for every CX15CH, see whether both ends already belong to canonical
motifs. Where both are borrowed, it is an artefact. A CX15CH counts as a new
haem only when its cysteine AND its histidine lie outside every CXXCH. The
count is then compared with what chance would give: the same count in the
sequence itself, shuffled 200 times with its composition preserved.

Usage
  python3 scripts/check_cx15ch.py --data-dir DIR
"""
import csv, glob, gzip, os, random, re, sys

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
N_SHUFFLES = 200
CXXCH = re.compile(r"(?=(C..CH))")
CX15CH = re.compile(r"(?=(C.{15}CH))")
random.seed(20261225)


def ocupado(seq):
    """Positions of C and H that already belong to a canonical motif."""
    cys, his = set(), set()
    for m in CXXCH.finditer(seq):
        i = m.start()
        cys.add(i)          # C1
        cys.add(i + 3)      # C2
        his.add(i + 4)      # H
    return cys, his


def independentes(seq):
    """CX15CH whose two ends both lie outside every CXXCH."""
    cys, his = ocupado(seq)
    n = 0
    for m in CX15CH.finditer(seq):
        i = m.start()
        c_ini, c_fim, h = i, i + 16, i + 17
        if c_ini in cys or c_fim in cys or h in his:
            continue
        n += 1
    return n


def read_metadata(acc):
    for p in ("**/%s*.faa" % acc, "**/%s*.faa.gz" % acc):
        h = glob.glob(os.path.join(DATA_DIR, p), recursive=True)
        if h:
            path = sorted(h, key=len)[0]
            break
    else:
        return
    open_maybe_gzip = gzip.open if path.endswith(".gz") else open
    header, buf = None, []
    with open_maybe_gzip(path, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                if header:
                    yield header, "".join(buf).replace("*", "")
                header, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if header:
        yield header, "".join(buf).replace("*", "")


s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
target, name = [], {}
with open(s1) as f:
    for line in csv.DictReader(f, delimiter="\t"):
        a = (line.get("Accession") or "").strip()
        if a and (line.get("Phylum") or "").strip() == "Xiabingiota":
            target.append(a)
            name[a] = (line.get("Genome") or "").strip()

rows = []
for acc in sorted(target, key=lambda x: name[x]):
    for header, seq in read_metadata(acc):
        h = len(CXXCH.findall(seq))
        if h < MIN_HAEMS:
            continue
        bruto = len(CX15CH.findall(seq))
        if not bruto:
            continue
        ind = independentes(seq)
        # nulo: embaralha preservando composicao
        letras = list(seq)
        nulos = []
        for _ in range(N_SHUFFLES):
            random.shuffle(letras)
            nulos.append(independentes("".join(letras)))
        media = sum(nulos) / float(N_SHUFFLES)
        acima = sum(1 for x in nulos if x >= ind)
        rows.append({"genome": name[acc], "prot": header, "aa": len(seq),
                       "hemes": h, "cx15ch_bruto": bruto,
                       "cx15ch_independente": ind,
                       "esperado_acaso": round(media, 2),
                       "p": round((acima + 1) / float(N_SHUFFLES + 1), 4)})

if not rows:
    print("\nNo protein carries CX15CH. Nothing to check.")
    sys.exit(0)

rows.sort(key=lambda r: (-r["cx15ch_independente"], -r["hemes"]))
print("\n" + "=" * 104)
print("CX15CH: RAW AGAINST INDEPENDENT")
print("%-24s %-26s %5s %6s %6s %9s %7s"
      % ("genome", "protein", "hemes", "bruto", "indep", "acaso", "p"))
for r in rows[:30]:
    print("%-24s %-26s %5d %6d %6d %9.2f %7.4f"
          % (r["genome"][:24], r["prot"][-26:], r["hemes"],
             r["cx15ch_bruto"], r["cx15ch_independente"],
             r["esperado_acaso"], r["p"]))
if len(rows) > 30:
    print("... %d more (all of them in the TSV)" % (len(rows) - 30))

tot_b = sum(r["cx15ch_bruto"] for r in rows)
tot_i = sum(r["cx15ch_independente"] for r in rows)
reais = [r for r in rows if r["cx15ch_independente"] > 0 and r["p"] <= 0.05]
print("\n" + "=" * 104)
print("SUMMARY")
print("  proteins with a raw CX15CH: %d" % len(rows))
print("  motivos brutos: %d   independentes de CXXCH: %d  (%.0f%% eram emprestados)"
      % (tot_b, tot_i, 100.0 * (tot_b - tot_i) / tot_b if tot_b else 0))
print("  proteins with an independent motif AND above chance (p <= 0.05): %d"
      % len(reais))
for r in reais[:15]:
    print("     %-24s %s: %d motivo(s), p = %.4f"
          % (r["genome"][:24], r["prot"][-22:], r["cx15ch_independente"], r["p"]))

d = os.path.join(DATA_DIR, "16_heme")
os.makedirs(d, exist_ok=True)
t = os.path.join(d, "cx15ch.tsv")
with open(t, "w", newline="") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("\ngravado: %s" % t)

print("\n" + "=" * 104)
print("HOW TO READ")
print("If nearly every motif is borrowed and no protein beats")
print("acaso, o CX15CH era artefato do arranjo denso e a pista da MccA morre.")
print("If proteins with an independent motif and a low p are left, they are")
print("candidates for an octahaem sulfite reductase, and the 8-haem one with CXXCK in")
print("Nanshea lacustris is first in line: 8 haems plus CXXCK is exactly the")
print("that MccA has.")
print("=== TERMINADO: confere_cx15ch.py ===")
