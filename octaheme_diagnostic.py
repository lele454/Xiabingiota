#!/usr/bin/env python3
"""Where does each protein in the multi-haem table come from?

Computes nothing that goes in the paper: it only works out how the identifiers
such as 'GCA_963663545.1__2687' in multiheme_CAIWAD01.tsv map onto the records
of the FASTA files, and where the genomes sit whose proteins the test did not
find.

The output is deliberately short: paste it back.

Usage
  python3 scripts/octaheme_diagnostic.py --data-dir DIR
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

TARGET_KOS = "K10535"
SKIP = {"gunc_db", "genomad_db", "dbcan_db", "deepsig", "checkm_db",
         "gtdbtk_db", "kofam", "node_modules"}


def iter_fasta(path):
    """[(cabecalho, sequencia)] in file order."""
    out, h, buf = [], None, []
    with open(path, errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                if h is not None:
                    out.append((h, "".join(buf)))
                h, buf = ln[1:].strip(), []
            else:
                buf.append(ln.strip())
    if h is not None:
        out.append((h, "".join(buf)))
    return out


def hemes(s):
    return len(re.findall(r"(?=C..C[HK])", s))


_CAB = {}


def cabecalhos(p):
    """A FASTA file's headers, read in one pass."""
    if p not in _CAB:
        try:
            with open(p, errors="replace") as f:
                _CAB[p] = "".join(ln for ln in f if ln.startswith(">"))
        except OSError:
            _CAB[p] = ""
    return _CAB[p]


def tree(exts):
    out = []
    for root, dirs, arqs in os.walk(DATA_DIR):
        dirs[:] = [d for d in dirs if d not in SKIP and not d.startswith(".")]
        for a in arqs:
            if a.endswith(exts):
                out.append(os.path.join(root, a))
    return sorted(out)


# --------------------------------------------------------------- 1. the table
tabs = [p for p in sorted(glob.glob(os.path.join(
    DATA_DIR, "15_functional_profile", "multiheme_*.tsv")))
    if "neighbour" not in os.path.basename(p)]
if not tabs:
    sys.exit("ERROR: could not find 15_functional_profile/multiheme_*.tsv")

targets, columns = [], []
for p in tabs:
    with open(p) as f:
        r = csv.DictReader(f, delimiter="\t")
        columns = r.fieldnames
        for line in r:
            if (line.get("KO") or "").strip() == TARGET_KOS:
                targets.append((os.path.basename(p), line))

print("\n=== 1. ROWS %s OF THE TABLE ===" % TARGET_KOS)
print("columns:", columns)
for name, line in targets:
    print("  " + " | ".join("%s=%s" % (c, line.get(c, "")) for c in columns))

ids = [l["protein"].strip() for _, l in targets]


def part(pid):
    m = re.match(r"(GC[AF]_\d+(?:\.\d+)?)\D*?(\d+)$", pid)
    return (m.group(1), m.group(2)) if m else ("", "")


# ----------------------------------------------- 2. which FASTA are in the tree
faas = tree((".faa", ".fa", ".fasta"))
print("\n=== 2. FASTA IN THE TREE: %d files ===" % len(faas))
porpasta = {}
for p in faas:
    porpasta.setdefault(os.path.dirname(p), []).append(p)
for d in sorted(porpasta):
    n = len(porpasta[d])
    exemplo = os.path.basename(porpasta[d][0])
    print("  %-62s %3d files  e.g. %s"
          % (os.path.relpath(d, DATA_DIR), n, exemplo[:38]))

# --------------------------------------- 3. each target: where it is and what it is
print("\n=== 3. each protein %s ===" % TARGET_KOS)
print("   (index = the Nth record of the file; number = the N at the end of the"
      " cabecalho)")
for pid in ids:
    acc, as_float = part(pid)
    n = int(as_float) if as_float.isdigit() else 0
    formas = {acc, acc.replace(".", "_"), acc.split(".")[0]} - {""}
    arqs = [p for p in faas if any(f in os.path.basename(p) for f in formas)]
    print("\n  %s" % pid)
    if not arqs:
        # the accession may be inside the file rather than in its name
        inside = []
        for p in faas:
            if any(f in cabecalhos(p) for f in formas):
                inside.append(p)
            if len(inside) >= 3:
                break
        if inside:
            print("    accession appears INSIDE: " +
                  ", ".join(os.path.relpath(x, DATA_DIR) for x in inside))
            arqs = inside
        else:
            print("    no file with that accession in its name or its content")
            continue
    for p in arqs[:2]:
        regs = iter_fasta(p)
        print("    %s  (%d registros)" % (os.path.relpath(p, DATA_DIR), len(regs)))
        if 1 <= n <= len(regs):
            h, s = regs[n - 1]
            print("      indice %-6s %-34s %4d aa  %2d hemes"
                  % (n, h.split()[0][:34], len(s), hemes(s)))
        else:
            print("      index %-6s outside the file" % n)
        achou = False
        for i, (h, s) in enumerate(regs, 1):
            tok = h.split()[0] if h.split() else h
            if re.split(r"[_|.\s]+", tok)[-1] == as_float:
                print("      number %-6s %-34s %4d aa  %2d haems  (record %d)"
                      % (as_float, tok[:34], len(s), hemes(s), i))
                achou = True
                break
        if not achou:
            print("      number %-6s no header ends in it" % as_float)
        multi = [(i, h.split()[0], len(s), hemes(s))
                 for i, (h, s) in enumerate(regs, 1) if 6 <= hemes(s) <= 10]
        print("      proteins with 6 to 10 CXXCH motifs in this file: %d"
              % len(multi))
        for i, h, L, k in multi[:6]:
            print("        registro %-6d %-30s %4d aa  %2d hemes"
                  % (i, h[:30], L, k))

# ----------------------------- 4. what else mentions these IDs in the project
print("\n=== 4. WHAT ELSE CITES THESE IDs ===")
alvo_teste = ids[:3]
textos = tree((".tsv", ".txt", ".csv", ".faa"))
print("  (reading %d files; this may take a minute)" % len(textos))
found = {}
for p in textos:
    if os.path.getsize(p) > 100 * 1024 * 1024:
        continue
    try:
        with open(p, errors="replace") as f:
            conteudo = f.read()
    except OSError:
        continue
    for pid in alvo_teste:
        if pid in conteudo:
            found.setdefault(pid, []).append(os.path.relpath(p, DATA_DIR))
for pid in alvo_teste:
    print("  %s" % pid)
    for x in found.get(pid, [])[:8]:
        print("      " + x)
    if not found.get(pid):
        print("      no file in the data directory holds that exact ID")

print("\n=== TERMINADO: diagnostico_octaheme.py ===")
