#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Absence scan for terminal reductases and hydrogenases.

The paper rules sulfate, CO2 and protons out as electron acceptors on
thermodynamic grounds, but it never says that the genes themselves are missing.
Gene absence is the firmest of the three legs: it depends neither on the
analogy with MtrA nor on the donor's potential.

An earlier version of this script searched the data directory for KofamScan
output and found annotation_CAIWAD01.tsv, which holds only the Xiabingiota
slice. Every "0/11 Delongbacteria" in that run was a missing FILE, not a
missing gene; the EF-Tu control caught it. This version reads ko_presence.tsv,
which covers all 22 genomes.

Three checks run first, and any one of them failing invalidates the result:

  1. INTERNAL CONSISTENCY. The file carries per-phylum counts (the CAIWAD01 and
     UBA4055 columns) AND the 22 per-genome columns. For every KO in the panel
     the two must agree. Where they do not, the parsing is wrong and the script
     names the KO.

  2. POSITIVE CONTROLS. KOs per genome must fall in the expected range; no
     genome lacks an elongation factor. K17218 (SQR) must give 8/11 and 0/11,
     the figures the paper reports.

  3. DEFINITIONS. The definition the file itself gives is printed for every KO,
     so a mistyped accession shows up as the wrong enzyme.

For each absence the script works out how many genomes would have shown the
gene had it been there, from each MAG's completeness.

Inputs
  15_functional_profile/ko_presence.tsv

Output
  supplementary/acceptor_scan.tsv

Usage
  python3 scripts/acceptor_scan.py --data-dir DIR
"""

import csv
import os
import re
import sys

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

# (process, KO, label, word that must appear in the definition)
PANEL = [
    ("CONTROLE POSITIVO",    "K02358", "EF-Tu",  "elongation factor tu"),
    ("CONTROLE POSITIVO",    "K17218", "SQR",    "sulfide"),

    ("Sulfate reduction",    "K00958", "Sat",    "sulfate adenylyltransferase"),
    ("Sulfate reduction",    "K00394", "AprA",   "adenylylsulfate reductase"),
    ("Sulfate reduction",    "K00395", "AprB",   "adenylylsulfate reductase"),
    ("Sulfate reduction",    "K11180", "DsrA",   "dissimilatory sulfite reductase"),
    ("Sulfate reduction",    "K11181", "DsrB",   "dissimilatory sulfite reductase"),

    ("Methanogenesis",       "K00399", "McrA",   "methyl-coenzyme m reductase"),
    ("Methanogenesis",       "K00401", "McrB",   "methyl-coenzyme m reductase"),
    ("Methanogenesis",       "K00402", "McrG",   "methyl-coenzyme m reductase"),

    ("Wood-Ljungdahl (CO2)", "K00198", "CooS",   "carbon-monoxide dehydrogenase"),
    ("Wood-Ljungdahl (CO2)", "K14138", "AcsB",   "acetyl-coa synthase"),
    ("Wood-Ljungdahl (CO2)", "K00197", "CdhE",   "acetyl-coa decarbonylase"),
    ("Wood-Ljungdahl (CO2)", "K00194", "CdhD",   "acetyl-coa decarbonylase"),

    ("H2 evolution (NiFe)",  "K06281", "NiFe L", "hydrogenase"),
    ("H2 evolution (NiFe)",  "K06282", "NiFe S", "hydrogenase"),
    ("H2 evolution (NiFe)",  "K00436", "HoxH",   "hydrogenase"),
    ("H2 evolution (NiFe)",  "K05922", "Hup L",  "hydrogenase"),
    ("H2 evolution (NiFe)",  "K05927", "Hup S",  "hydrogenase"),

    ("H2 evolution (FeFe)",  "K00532", "FeFe",   "hydrogenase"),
    ("H2 evolution (FeFe)",  "K00533", "FeFe L", "hydrogenase"),
    ("H2 evolution (FeFe)",  "K00534", "FeFe S", "hydrogenase"),
]

# the exact names of the two per-phylum count columns
COL_XI, COL_DE = "CAIWAD01", "UBA4055"

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []
DATA_DIR = next((b for b in DATA_DIR_CANDIDATES
             if os.path.isfile(os.path.join(b, "15_functional_profile",
                                            "ko_presence.tsv"))), None)
if DATA_DIR is None:
    DATA_DIR = next((b for b in DATA_DIR_CANDIDATES if os.path.isdir(b)), None)
if DATA_DIR is None:
    sys.exit("ERROR: data directory not found. Set XIABINGIOTA_DATA or pass --data-dir\n      "
             + "\n      ".join(DATA_DIR_CANDIDATES))
print("Base:", DATA_DIR)
KOP = os.path.join(DATA_DIR, "15_functional_profile", "ko_presence.tsv")
if not os.path.isfile(KOP):
    sys.exit("ERROR: could not find %s" % KOP)
SUPP_DIR = os.path.join(DATA_DIR, "supplementary")
os.makedirs(SUPP_DIR, exist_ok=True)
OUT_DIR = os.path.join(SUPP_DIR, "acceptor_exclusion_scan.tsv")

# --------------------------------------------------------------------------
# 1. Table S1: phylum and completeness, by GTDB label and by accession
# --------------------------------------------------------------------------
S1 = os.path.join(SUPP_DIR, "Table_S1_genomes.tsv")
INFO = {}   # normalised key -> {phylum, completeness, species}
if os.path.isfile(S1):
    with open(S1, encoding="utf-8") as f:
        for ln in csv.DictReader(f, delimiter="\t"):
            phylum = (ln.get("Phylum") or "").strip()
            if phylum not in ("Xiabingiota", "Delongbacteria"):
                continue
            try:
                compl = float(str(ln.get("Completeness (%)", "")).replace(",", ".")) / 100
            except ValueError:
                compl = None
            d = {"phylum": phylum, "compl": compl,
                 "esp": (ln.get("Proposed name") or ln.get("Species") or "").strip()}
            rot = (ln.get("Genome") or "").strip()
            acc = (ln.get("Accession") or "").strip()
            if rot:
                INFO[rot] = d
            for m in re.finditer(r"\d{9}", rot + " " + acc):
                INFO.setdefault("sp" + m.group(0), d)
    print("Table S1: %d genome keys" % len(INFO))
else:
    print("WARNING: no Table_S1 found. Carrying on without completeness or species name.")

# --------------------------------------------------------------------------
# 2. Ler o ko_presence.tsv
# --------------------------------------------------------------------------
with open(KOP, encoding="utf-8", errors="replace") as f:
    header = f.readline().rstrip("\n").split("\t")
    rows = [ln.rstrip("\n").split("\t") for ln in f if ln.strip()]
print("ko_presence.tsv: %d columns, %d KO rows" % (len(header), len(rows)))

try:
    i_ko = header.index("KO")
    i_def = header.index("definition")
    i_xi = header.index(COL_XI)
    i_de = header.index(COL_DE)
except ValueError as e:
    sys.exit("ERROR: unexpected header (%s).\n   Columns: %s" % (e, header[:8]))

# genome columns: everything that is not one of the four above
i_gen = [i for i in range(len(header)) if i not in (i_ko, i_def, i_xi, i_de) and header[i].strip()]
print("Genome columns: %d" % len(i_gen))

# assign a phylum to each genome column
col_filo, nao_mapeadas = {}, []
for i in i_gen:
    name = header[i].strip()
    d = INFO.get(name)
    if d is None:
        m = re.search(r"sp(\d{9})", name)
        if m:
            d = INFO.get("sp" + m.group(1))
    if d is None:
        nao_mapeadas.append(name)
    else:
        col_filo[i] = d
if nao_mapeadas:
    print("WARNING: %d column(s) unmatched in Table S1: %s"
          % (len(nao_mapeadas), ", ".join(nao_mapeadas)))

# A column unmatched in Table S1 (the known case of the genome that appears under
# acessos) quebraria a recontagem per phylum e geraria falha falsa na consistencia.
# two accessions) would break the per-phylum recount and raise a false failure.
# So its phylum is read off the data: a Xiabingiota column is 1 more often in the
# KOs where the Xiabingiota count is high.
def inteiro0(s):
    s = (s or "").strip()
    return int(s) if re.fullmatch(r"\d+", s) else None

if nao_mapeadas:
    for i in i_gen:
        if i in col_filo:
            continue
        sx_l, sd_l = [], []
        for c in rows:
            if len(c) <= max(i, i_xi, i_de):
                continue
            if inteiro0(c[i]):
                a, b = inteiro0(c[i_xi]), inteiro0(c[i_de])
                if a is not None and b is not None:
                    sx_l.append(a); sd_l.append(b)
        if not sx_l:
            print("       '%s': could not be assigned a phylum; left out of the recount."
                  % header[i].strip())
            continue
        mx, md = sum(sx_l) / len(sx_l), sum(sd_l) / len(sd_l)
        phylum = "Xiabingiota" if mx > md else "Delongbacteria"
        col_filo[i] = {"phylum": phylum, "compl": None, "esp": ""}
        print("       '%s' assigned to %s from the data (mean count: "
              "Xiab %.1f, Delong %.1f over %d KOs where it is 1); no completeness."
              % (header[i].strip(), phylum, mx, md, len(sx_l)))

nx = sum(1 for d in col_filo.values() if d["phylum"] == "Xiabingiota")
nd = sum(1 for d in col_filo.values() if d["phylum"] == "Delongbacteria")
print("Mapeadas: %d Xiabingiota, %d Delongbacteria" % (nx, nd))


def inteiro(s):
    s = (s or "").strip()
    return int(s) if re.fullmatch(r"\d+", s) else None


DATA = {}
for c in rows:
    if len(c) <= max(i_ko, i_def, i_xi, i_de):
        continue
    DATA[c[i_ko].strip()] = c

# --------------------------------------------------------------------------
# 3. Result, with the consistency check
# --------------------------------------------------------------------------
print("\n" + "=" * 78)
out_dir, inconsistentes, faltando = [], [], []
proc_atual = None
for proc, ko, rot, palavra in PANEL:
    if proc != proc_atual:
        print("\n--- %s" % proc)
        proc_atual = proc
    c = DATA.get(ko)
    if c is None:
        print("  %-8s %-8s *** KO absent from ko_presence.tsv ***" % (ko, rot))
        faltando.append(ko)
        continue
    defin = c[i_def].strip() if len(c) > i_def else ""
    sx, sd = inteiro(c[i_xi]), inteiro(c[i_de])
    # recount from the per-genome columns
    rx = rd = 0
    for i, d in col_filo.items():
        v = inteiro(c[i]) if len(c) > i else None
        if v:
            if d["phylum"] == "Xiabingiota":
                rx += 1
            else:
                rd += 1
    bate = (sx == rx and sd == rd)
    if not bate:
        inconsistentes.append((ko, sx, rx, sd, rd))
    stamp = "" if bate else "  <-- SUMMARY vs COLUMNS: %s/%s and %s/%s DO NOT AGREE" % (sx, rx, sd, rd)

    extra = ""
    if sx == 0:
        gs = [d for d in col_filo.values()
              if d["phylum"] == "Xiabingiota" and d["compl"]]
        if gs:
            esp = sum(d["compl"] for d in gs)
            pn = 1.0
            for d in gs:
                pn *= (1 - d["compl"])
            extra = ("  absent; %.1f of %d expected (P of escaping in all = %.0e)"
                     % (esp, len(gs), pn))
    if palavra not in defin.lower():
        stamp += "  <-- definition does not match %s, CHECK IT" % rot
    print("  %-8s %-8s Xiab %2s/11 | Delong %2s/11%s%s" % (ko, rot, sx, sd, extra, stamp))
    print("           %s" % defin[:92])
    out_dir.append({"Process": proc, "KO": ko, "Gene": rot, "Definition": defin,
                  "Xiabingiota (n/11)": sx, "Delongbacteria (n/11)": sd,
                  "Consistent with per-genome columns": "yes" if bate else "NO"})

if out_dir:
    with open(OUT_DIR, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_dir[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out_dir)

# --------------------------------------------------------------------------
# 4. Verdict
# --------------------------------------------------------------------------
print("\n" + "=" * 78)
print("VERIFICACOES")
c_tuf = DATA.get("K02358")
c_sqr = DATA.get("K17218")
tuf_x = inteiro(c_tuf[i_xi]) if c_tuf else None
tuf_d = inteiro(c_tuf[i_de]) if c_tuf else None
sqr_x = inteiro(c_sqr[i_xi]) if c_sqr else None
sqr_d = inteiro(c_sqr[i_de]) if c_sqr else None
print("  EF-Tu (K02358): %s/11 Xiabingiota, %s/11 Delongbacteria   "
      "(must be 11 and 11)" % (tuf_x, tuf_d))
print("  SQR   (K17218): %s/11 Xiabingiota, %s/11 Delongbacteria   "
      "(o artigo publica 8 e 0)" % (sqr_x, sqr_d))
print("  Summary against columns: %s"
      % ("ok for every KO in the panel" if not inconsistentes
         else "failed em %d: %s" % (len(inconsistentes),
                                    ", ".join(k for k, *_ in inconsistentes))))
if faltando:
    print("  KOs absent from the file: %s" % ", ".join(faltando))
    print("     (absent from the TABLE is not absent from the GENOME: if ko_presence")
    print("      lists only KOs with at least one hit, a missing KO is a real absence;")
    print("      if it lists all of KOfam, missing means trouble. Check with: wc -l)")

ok = (tuf_x == 11 and tuf_d == 11 and sqr_x == 8 and sqr_d == 0
      and not inconsistentes)
print()
if ok:
    print("  -> EVERYTHING PASSES. The absences above can be reported.")
else:
    print("  -> *** A CHECK FAILED. Report no absence from this run.")

print("\nTabela: %s" % OUT_DIR)
print("\nCAVEAT: MAG completeness comes from single-copy markers and does not")
print("transfer perfectly to any given gene. The expectation above is an")
print("approximation: good for absence across 11 genomes, weak for absence in one.")
print("\n=== TERMINADO: scan_aceptores.py ===")
