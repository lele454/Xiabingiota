#!/usr/bin/env python3
"""Close out the supplement: fix Table S3 and make build_supplementary.py include
Table S7.

Two things:

1. Table S3 has a binary 'Signal peptide' column (yes/no). The 'yes' values add
   up to 122, which is 110 Sec/SPI plus 12 Sec/SPII, so the table is already
   post-SignalP and is not wrong. But the SPI against SPII distinction is what
   carries the porin result, and a reader cannot get to the 12 from it. This
   script replaces the column with three values and adds the 5'-partial flag,
   which explains why the text says 172 while the table has 176 rows.

2. build_supplementary.py assembles S7 in code, in a three-row version. There is
   now supplementary/Table_S7_haem_budget.tsv, per genome, across all 22. This
   script edits that tuple so that S7 is copied like the others. It keeps a .bak
   before touching anything.

Run build_supplementary.py once after this.

Usage
  python3 scripts/finalise_supplementary.py --data-dir DIR
"""

import csv
import glob
import os
import re
import shutil
import sys

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []

LABEL = {"SP": "Sec/SPI", "LIPO": "Sec/SPII", "TAT": "Tat/SPI",
          "TATLIPO": "Tat/SPII", "PILIN": "Sec/SPIII", "OTHER": "none"}


def acha_base():
    for a in sys.argv[1:]:
        if os.path.isdir(a):
            return a
    for p in DATA_DIR_CANDIDATES:
        if os.path.isdir(p):
            return p
    sys.exit("ERROR: data directory not found. Pass it with --data-dir.")


def find_first(base, *names):
    for n in names:
        p = os.path.join(base, n)
        if os.path.isfile(p):
            return p
    targets = {os.path.basename(n) for n in names}
    for b, _d, arqs in os.walk(base):
        for a in arqs:
            if a in targets:
                return os.path.join(b, a)
    return None


def le_tsv(path):
    with open(path, newline="", errors="replace") as f:
        header = f.readline()
    sep = max(("\t", ",", ";"), key=header.count)
    with open(path, newline="", errors="replace") as f:
        return [r for r in csv.reader(f, delimiter=sep) if any(c.strip() for c in r)], sep


def main():
    base = acha_base()
    print(f"Directory: {base}\n")

    # ------------------------------------------------ 1. a Table_S3 --------
    p_s3 = None
    for c in glob.glob(os.path.join(base, "**", "Table_S3*.tsv"), recursive=True):
        p_s3 = c
        break
    p_pred = find_first(base, "signalp_out/prediction_results.txt", "prediction_results.txt")
    p_alvos = find_first(base, "signalp_in/targets.tsv", "targets.tsv")
    if not (p_s3 and p_pred and p_alvos):
        missing = [n for n, v in (("Table_S3*.tsv", p_s3),
                                ("prediction_results.txt", p_pred),
                                ("targets.tsv", p_alvos)) if not v]
        sys.exit("ERROR: falta " + ", ".join(missing))

    kind = {}
    with open(p_pred, errors="replace") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) >= 2:
                kind[c[0].split()[0]] = LABEL.get(c[1], c[1])

    parcial = {}
    linhas_a, _ = le_tsv(p_alvos)
    cab_a = [x.strip() for x in linhas_a[0]]
    i_id = next((i for i, x in enumerate(cab_a)
                 if re.fullmatch(r"protein|proteina|id", x, re.I)), None)
    i_sem = next((i for i, x in enumerate(cab_a)
                  if re.fullmatch(r"sem_n_term", x, re.I)), None)
    if i_id is None or i_sem is None:
        sys.exit(f"ERROR: {p_alvos} with no protein or no_n_term column. Columns: {cab_a}")
    for r in linhas_a[1:]:
        if len(r) > max(i_id, i_sem):
            parcial[r[i_id].strip()] = (r[i_sem].strip().lower()
                                        in ("1", "true", "yes", "yes", "t"))

    rows, sep = le_tsv(p_s3)
    # S3 has a title and a blank line before the header
    k = next((i for i, r in enumerate(rows[:5])
              if any(re.fullmatch(r"protein", x.strip(), re.I) for x in r)), None)
    if k is None:
        sys.exit(f"ERROR: could not find the header holding 'Protein' in {p_s3}")
    header = [x.strip() for x in rows[k]]
    i_p = next(i for i, x in enumerate(header) if re.fullmatch(r"protein", x, re.I))
    i_s = next((i for i, x in enumerate(header)
                if re.search(r"signal", x, re.I)), None)
    if i_s is None:
        sys.exit(f"ERROR: {p_s3} has no signal-peptide column. Columns: {header}")

    new = list(rows)
    new[k] = header[:i_s] + ["Signal peptide", "5' partial"] + header[i_s + 1:]
    sem_tipo = 0
    for j in range(k + 1, len(new)):
        r = list(new[j])
        if len(r) <= max(i_p, i_s):
            continue
        pid = r[i_p].strip()
        t = kind.get(pid)
        if t is None:
            sem_tipo += 1
            t = r[i_s]
        pc = parcial.get(pid)
        new[j] = r[:i_s] + [t, "yes" if pc else "no"] + r[i_s + 1:]

    if sem_tipo:
        print(f"  WARNING: {sem_tipo} proteins of S3 with no SignalP prediction;"
              " the old value was kept for those.")

    shutil.copy2(p_s3, p_s3 + ".bak")
    with open(p_s3, "w", newline="") as f:
        csv.writer(f, delimiter=sep).writerows(new)
    print(f"  S3 reescrita: {os.path.relpath(p_s3, base)}  (copia em .bak)")

    conta = {}
    for j in range(k + 1, len(new)):
        if len(new[j]) > i_s:
            conta[new[j][i_s]] = conta.get(new[j][i_s], 0) + 1
    print("     " + " | ".join(f"{a}: {b}" for a, b in sorted(conta.items(),
                                                              key=lambda x: -x[1])))
    n_par = sum(1 for j in range(k + 1, len(new))
                if len(new[j]) > i_s + 1 and new[j][i_s + 1] == "yes")
    print(f"     5'-parciais: {n_par}  (usable rows: {len(new) - k - 1 - n_par})")

    # ------------------------------------------------ 2. o monta_suplementar
    p_ms = find_first(base, "monta_suplementar.py") or \
        find_first(os.path.expanduser("~/Downloads/xiabingiota"), "monta_suplementar.py")
    if not p_ms:
        print("\n  Could not find build_supplementary.py. Change by hand the line")
        print('    for n in ("S1", "S2", "S3", "S4", "S5", "S6"):')
        print('  so that "S7" is included.')
    else:
        txt = open(p_ms).read()
        old = 'for n in ("S1", "S2", "S3", "S4", "S5", "S6"):'
        if old in txt:
            shutil.copy2(p_ms, p_ms + ".bak")
            open(p_ms, "w").write(txt.replace(
                old, 'for n in ("S1", "S2", "S3", "S4", "S5", "S6", "S7"):'))
            print(f"\n  {os.path.basename(p_ms)}: S7 is copied from now on"
                  " do TSV (copia em .bak)")
        elif '"S7"' in txt:
            print(f"\n  {os.path.basename(p_ms)}: ja inclui a S7.")
        else:
            print(f"\n  {os.path.basename(p_ms)}: could not find the expected row."
                  " Change it by hand to include \"S7\" in the tuple.")

    s7 = os.path.join(base, "supplementary", "Table_S7_haem_budget.tsv")
    print(f"\n  Table_S7_haem_budget.tsv: {'existe' if os.path.isfile(s7) else 'DOES NOT EXIST, run count_cxxch.py first'}")
    print("\n  Agora rode:  python3 scripts/finalise_supplementary.py --data-dir DIR")
    print("\n=== TERMINADO: fecha_suplementar.py ===")


if __name__ == "__main__":
    main()
