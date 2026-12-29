#!/usr/bin/env python3
"""Is cutoff 1 of the octahaem test measuring the right residue?

Cutoff 1 asks for "no tyrosine at the site". In the test, the residue of the
seven Xiabingiota proteins comes from a regular expression, while the residue
of the eight references comes from a fixed position known from the literature.
The two measurements had never been compared against each other. This script
does that.

THE CRITERION, fixed before looking at the result: the regular expression is
trustworthy only if it reproduces, in the eight references, the residue the
fixed position gives - that is, Y in the three oxidative enzymes and W or F in
the five reductases. If it is wrong on any of them, the cutoff 1 measurement is
broken and the "4/7 without tyrosine" does not stand, whatever the other
measurement returns.

The script then reads the residue straight off the alignment column where the
references' known sites fall, independently of the regular expression.

It does not rewrite the verdict and touches no file of the test.

Usage
  python3 scripts/check_active_site.py --data-dir DIR
"""
import os, re, sys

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
OUT_DIR = os.path.join(DATA_DIR, "17_octaheme_xiabingiota")
ALN = os.path.join(OUT_DIR, "aligned.faa")
if not os.path.exists(ALN):
    sys.exit("ERROR: could not find " + ALN + "\n      Run the test first.")

# ---- the same as the test's ---------------------------------------------------
OXIDASES = {"HAO_Nitrosomonas", "HOX_Kuenenia", "HDH_Kuenenia"}
REDUCTASES = {"eHao_Nautilia", "eHao_C_curvus", "eHao_C_fetus", "HAOr_Kuenenia",
       "IhOCC_Ignicoccus"}
SITE = {"HAO_Nitrosomonas": 491, "HOX_Kuenenia": 451, "HDH_Kuenenia": 462,
         "HAOr_Kuenenia": 522, "IhOCC_Ignicoccus": 522, "eHao_Nautilia": 464,
         "eHao_C_curvus": 428}
MOTIF = re.compile(r"(?=[GAS].[DN][YW]..([A-Z]))")


def por_regex(s):
    """What the test does with the proteins that have no known position."""
    pos = [m.start() for m in re.finditer(r"(?=C..C[HK])", s)]
    if not pos:
        return "?", None
    m = [(x.group(1), x.start()) for x in MOTIF.finditer(s, pos[-1] + 5)]
    return (m[-1][0], m[-1][1]) if m else ("?", None)


def read_file(p):
    d, h, buf = {}, None, []
    for ln in open(p, errors="replace"):
        if ln.startswith(">"):
            if h: d[h] = "".join(buf)
            h, buf = ln[1:].strip(), []
        else:
            buf.append(ln.strip().replace("*", "").replace(" ", ""))
    if h: d[h] = "".join(buf)
    return d


A = read_file(ALN)
print("Alignment: %d sequences, %d columns" % (len(A), len(next(iter(A.values())))))
refs = [k for k in A if k in OXIDASES or k in REDUCTASES]
targets = sorted(k for k in A if k.startswith("XIAB_"))
print("references in the alignment: %d | Xiabingiota proteins: %d\n"
      % (len(refs), len(targets)))


def sem_gap(s):
    return s.replace("-", "").replace(".", "")


def column_of(aln, pos):
    """The alignment column where position pos falls (1-based, gap-free)."""
    n = 0
    for i, c in enumerate(aln):
        if c not in "-.":
            n += 1
            if n == pos:
                return i
    return None


# ---- validacao 1: a expressao regular acerta as referencias? ---------------
print("=== 1. THE REGULAR EXPRESSION AGAINST THE KNOWN POSITION ===")
print("%-20s %-8s %-8s %-8s %s" % ("referencia", "tipo", "posicao", "regex", ""))
errors = 0
for k in sorted(refs):
    s = sem_gap(A[k])
    tem = k in SITE and SITE[k] <= len(s)
    esperado = s[SITE[k] - 1] if tem else "-"
    obtido, onde = por_regex(s)
    ok = (obtido == esperado) if tem else None
    errors += (ok is False)
    print("%-20s %-8s %-8s %-8s %s"
          % (k, "oxidativa" if k in OXIDASES else "redutase", esperado, obtido,
             "" if ok is not False else "<-- does not match"))
comparadas = sum(1 for k in refs if k in SITE)
print("\nreferences the regular expression gets wrong: %d of %d comparable"
      % (errors, comparadas))
print("VERDICT DA VALIDACAO: " +
      ("the cutoff 1 measurement is not trustworthy" if errors else
       "a expressao regular reproduz as referencias"))

# ---- validation 2: the alignment column ---------------------------------------
print("\n=== 2. WHERE THE KNOWN SITES FALL IN THE ALIGNMENT ===")
cols = {}
for k in sorted(refs):
    if k not in SITE:
        continue
    c = column_of(A[k], SITE[k])
    cols[k] = c
    ctx = A[k][max(0, c - 6):c] + "[" + A[k][c] + "]" + A[k][c + 1:c + 7] if c else ""
    print("%-20s column %-6s %s" % (k, c, ctx))
cons = max(set(cols.values()), key=list(cols.values()).count) if cols else None
iguais = sum(1 for v in cols.values() if v == cons)
print("\nmost common column: %s (%d of %d references)" % (cons, iguais, len(cols)))

if cons is not None and iguais >= 2:
    print("\n=== 3. WHAT EACH ONE HAS IN COLUMN %d ===" % cons)
    for k in sorted(refs):
        r = A[k][cons]
        ctx = A[k][max(0, cons - 6):cons] + "[" + r + "]" + A[k][cons + 1:cons + 7]
        print("%-28s %-3s %s   (%s)"
              % (k, "gap" if r in "-." else r, ctx,
                 "oxidativa" if k in OXIDASES else "redutase"))
    print("")
    conta = {}
    for k in targets:
        r = A[k][cons]
        conta[r] = conta.get(r, 0) + 1
        ctx = A[k][max(0, cons - 6):cons] + "[" + r + "]" + A[k][cons + 1:cons + 7]
        print("%-28s %-3s %s" % (k, "gap" if r in "-." else r, ctx))
    print("\nresumo: " + ", ".join("%s=%d" % (("gap" if r in "-." else r), n)
                                   for r, n in sorted(conta.items())))
    print("tirosina (Y) em %d de %d" % (conta.get("Y", 0), len(targets)))
else:
    print("\nThe references do not agree on a column: the site cannot be read"
          " assim.")

# ---- why three came out '?' ---------------------------------------------------
print("\n=== 4. THE PROTEINS THAT CAME OUT '?' ===")
for k in targets:
    s = sem_gap(A[k])
    r, onde = por_regex(s)
    if r != "?":
        continue
    pos = [m.start() for m in re.finditer(r"(?=C..C[HK])", s)]
    print("%s: %d aa, %d CXXCH motifs, the last at position %s"
          % (k, len(s), len(pos), pos[-1] + 1 if pos else "-"))
    if pos:
        cauda = s[pos[-1] + 5:]
        print("   after the last CXXCH (%d aa): %s" % (len(cauda), cauda[:80]))
        print("   -> no [GAS].[DN][YW].. stretch in there")

print("\n=== TERMINADO: confere_sitio.py ===")
