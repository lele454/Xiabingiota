#!/usr/bin/env python3
"""Build Table S7 (the haem budget) genome by genome across all 22, and say where
each figure came from.

Why this is separate from build_supplementary.py: the S7 routine there produces
three rows (median and range), while the text cites S7 for per-genome claims -
"nine of the eleven carry none", "one genome reaches 9 cytochromes, 86 motifs
and 28 haems in a single protein". Those need one row per genome.

The script looks for any per-protein table carrying a protein identifier, a
genome and a motif count, groups by genome and checks the coverage. Where all
22 are covered it writes supplementary/Table_S7_haem_budget.tsv. Where only one
phylum is covered it says what is missing and writes NO half table.

After running it, change this line in build_supplementary.py

    for n in ("S1", "S2", "S3", "S4", "S5", "S6"):

to

    for n in ("S1", "S2", "S3", "S4", "S5", "S6", "S7"):

so that it copies this table like the others instead of assembling its own.

Usage
  python3 scripts/build_table_s7.py --data-dir DIR
"""

import csv
import glob
import os
import re
import statistics
import sys

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []

MIN_MOTIFS = 4          # the paper's criterion for a multi-haem cytochrome
RX_XIA = re.compile(r"xiabingiota|CAIWAD01", re.I)
RX_DEL = re.compile(r"delongbacteria|UBA4055", re.I)
# genus prefixes, as they appear in the species labels
PREF_XIA = re.compile(r"^(BS150m|CAIWAD01|CAYFPS01|CAZMSD01|G963663545|"
                      r"JACKCN01|JAUIFJ01)", re.I)


def acha_base():
    for a in sys.argv[1:]:
        if os.path.isdir(a):
            return a
    for p in DATA_DIR_CANDIDATES:
        if os.path.isdir(p):
            return p
    sys.exit("ERROR: data directory not found. Pass it with --data-dir.")


def le_tsv(path):
    try:
        with open(path, newline="", errors="replace") as f:
            header = f.readline()
        if not header:
            return []
        sep = max(("\t", ",", ";"), key=header.count)
        with open(path, newline="", errors="replace") as f:
            return [r for r in csv.reader(f, delimiter=sep)
                    if any(c.strip() for c in r)]
    except (OSError, csv.Error):
        return []


def col(header, *patterns):
    for p in patterns:
        rx = re.compile(p, re.I)
        for i, c in enumerate(header):
            if rx.search(c.strip()):
                return i
    return None


def col_num(header, rows, *patterns, minimum=4):
    """Match the pattern AND check the column is numeric with plausible values."""
    for p in patterns:
        rx = re.compile(p, re.I)
        for i, c in enumerate(header):
            if not rx.search(c.strip()):
                continue
            nums = []
            for r in rows[:300]:
                if len(r) <= i:
                    continue
                try:
                    nums.append(float(r[i]))
                except ValueError:
                    pass
            if len(nums) >= 10 and max(nums) >= minimum:
                return i
    return None


def norm(g):
    g = str(g).strip().replace("-", "_")
    return re.sub(r"\.\d+$", "", g)


def genoma_de(pid):
    return pid.split("__")[0] if "__" in pid else pid


def filo_de(line, i_filo, i_esp, gen):
    """Decide the phylum by explicit column, by species label, or None."""
    if i_filo is not None and len(line) > i_filo:
        v = line[i_filo]
        if RX_XIA.search(v):
            return "xia"
        if RX_DEL.search(v):
            return "del"
    if i_esp is not None and len(line) > i_esp:
        v = line[i_esp].strip()
        if PREF_XIA.match(v):
            return "xia"
        if v:
            return "del"
    return None


def main():
    base = acha_base()
    print(f"Directory: {base}\n")
    print("Looking for per-protein tables with a motif count...\n")

    found = []
    vistos = set()
    order = (glob.glob(os.path.join(base, "**", "*multihem*"), recursive=True)
             + glob.glob(os.path.join(base, "**", "*cytochrome*"), recursive=True)
             + glob.glob(os.path.join(base, "**", "*cytochrome*"), recursive=True)
             + glob.glob(os.path.join(base, "**", "*.tsv"), recursive=True)
             + glob.glob(os.path.join(base, "**", "*.csv"), recursive=True))
    for c in order:
        if c in vistos or not c.lower().endswith((".tsv", ".csv")):
            continue
        vistos.add(c)
        rows = le_tsv(c)
        if len(rows) < 10:
            continue
        header = [x.strip() for x in rows[0]]
        dados = rows[1:]
        i_id = col(header, r"^(protein|proteina|prot|id)$")
        if i_id is None:
            continue
        am = [r[i_id] for r in dados[:40] if len(r) > i_id and r[i_id]]
        if not am or sum(1 for v in am if "__" in v) < 0.5 * len(am):
            continue
        i_mot = col_num(header, dados, r"^(cxxch|motifs?|motivos|hemes|hemos|"
                                    r"n_hemes|haems?)", r"cxxch|motiv|hem|haem")
        if i_mot is None:
            continue
        i_filo = col(header, r"^(phylum|filo)$")
        i_esp = col(header, r"^(species|especie|genome|genoma)$")
        gens = {norm(genoma_de(r[i_id])) for r in dados if len(r) > i_id}
        found.append({"f": c, "cab": header, "dados": dados, "i_id": i_id,
                        "i_mot": i_mot, "i_filo": i_filo, "i_esp": i_esp,
                        "gens": gens})
        print(f"  {os.path.relpath(c, base)}")
        print(f"     {len(dados)} rows, {len(gens)} genomes, "
              f"motifs in column {header[i_mot]!r}")

    if not found:
        sys.exit("\nERROR: no per-protein table with a motif count.")

    # ---- pool everything found, without duplicating a protein --------------
    protein = {}
    for a in found:
        for r in a["dados"]:
            if len(r) <= max(a["i_id"], a["i_mot"]):
                continue
            pid = r[a["i_id"]].strip()
            if not pid or pid in protein:
                continue
            try:
                m = int(float(r[a["i_mot"]]))
            except ValueError:
                continue
            g = norm(genoma_de(pid))
            protein[pid] = {"g": g, "m": m,
                         "phylum": filo_de(r, a["i_filo"], a["i_esp"], g)}

    genomes = sorted({p["g"] for p in protein.values()})
    xia = sorted({p["g"] for p in protein.values() if p["phylum"] == "xia"})
    dele = sorted({p["g"] for p in protein.values() if p["phylum"] == "del"})
    print(f"\n  Distinct proteins: {len(protein)} | genomes: {len(genomes)}")
    print(f"  Atribuidos a Xiabingiota: {len(xia)} | a Delongbacteria: {len(dele)}")

    if len(genomes) < 22 or len(xia) < 11 or len(dele) < 11:
        print("\n" + "=" * 78)
        print("STOPPING WITHOUT WRITING")
        print("=" * 78)
        print("  S7 covers the 22 genomes of both phyla, and what was found covers")
        print(f"  {len(genomes)} genomes ({len(xia)} Xiabingiota, {len(dele)} Delongbacteria).")
        print("  Half a table would be worse than none: the text cites S7 precisely")
        print("  to say that nine of the sister phylum's eleven genomes have no")
        print("  no cytochrome at all, and that zero has to be in the table.")
        print("\n  Genomes covered:")
        for g in genomes:
            f = next((p["phylum"] for p in protein.values() if p["g"] == g), None)
            print(f"    {g}  {f or '(phylum not identified)'}")
        print("\n  Say which file holds the Delongbacteria cytochromes,")
        print("  or whether their zero count was never tabulated per protein.")
        sys.exit(1)

    # ---- build the table ---------------------------------------------------
    rows = [["Genome", "Phylum", "Multihaem cytochromes",
               "Haem-binding motifs", "Largest cytochrome (haems)"]]
    summary = {"xia": [], "del": []}
    for g in genomes:
        ps = [p for p in protein.values() if p["g"] == g and p["m"] >= MIN_MOTIFS]
        phylum = next((p["phylum"] for p in protein.values() if p["g"] == g), None)
        n, tot = len(ps), sum(p["m"] for p in ps)
        largest = max((p["m"] for p in ps), default=0)
        rot = "Xiabingiota" if phylum == "xia" else "Delongbacteria"
        rows.append([g, rot, str(n), str(tot), str(largest)])
        if phylum in summary:
            summary[phylum].append((n, tot, largest))

    sup = os.path.join(base, "supplementary")
    os.makedirs(sup, exist_ok=True)
    target = os.path.join(sup, "Table_S7_haem_budget.tsv")
    with open(target, "w", newline="") as f:
        csv.writer(f, delimiter="\t").writerows(rows)
    print(f"\n  Escrito: {target}")

    print("\n" + "=" * 78)
    print("CHECK AGAINST THE TEXT")
    print("=" * 78)
    for k, rot in (("xia", "Xiabingiota"), ("del", "Delongbacteria")):
        v = summary[k]
        if not v:
            continue
        ns = [x[0] for x in v]
        ts = [x[1] for x in v]
        ms = [x[2] for x in v]
        print(f"  {rot} (n={len(v)}):")
        print(f"    cytochromes median {statistics.median(ns):g}  "
              f"faixa {min(ns)}-{max(ns)}")
        print(f"    motivos     mediana {statistics.median(ts):g}  "
              f"faixa {min(ts)}-{max(ts)}")
        print(f"    largest cyt  median {statistics.median(ms):g}  "
              f"faixa {min(ms)}-{max(ms)}")
        print(f"    genomes with zero cytochromes: {sum(1 for x in ns if x == 0)}")
    print("\n  The text claims: Xiabingiota median 18 cytochromes and 170 motifs;")
    print("  Delongbacteria zero in 9 of 11, and one genome with 9 cytochromes,")
    print("  86 motifs and 28 haems in the largest protein. Compare above.")
    print("\n=== TERMINADO: monta_s7.py ===")


if __name__ == "__main__":
    main()
