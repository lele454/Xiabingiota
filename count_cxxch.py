#!/usr/bin/env python3
"""Recount the CXXCH motifs across all 22 proteomes and build Table S7.

Why recount: no per-protein table in the data directory covers Delongbacteria.
The scan of all 22 proteomes was run - the Methods say so, and the text cites
figures for the sister phylum - but its output was never kept as a file.
Recounting from the proteome is safer than hunting for where the number went,
and it doubles as an independent check on what the text claims.

Uses the paper's own criteria: CXXCH counted with overlap (by lookahead), a
multi-haem cytochrome from 4 motifs upwards, and a haem count equal to the
number of motifs.

Outputs
  supplementary/Table_S7_haem_budget.tsv   one row per genome, all 22
  supplementary/multiheme_all_22.tsv       one row per cytochrome, all 22

Usage
  python3 scripts/count_cxxch.py --data-dir DIR
"""

import csv
import glob
import gzip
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

MIN_MOTIFS = 4
CXXCH = re.compile(r"(?=C..CH)")          # overlapping, as in the paper
RX_XIA = re.compile(r"xiabingiota|CAIWAD01", re.I)
RX_DEL = re.compile(r"delongbacteria|UBA4055", re.I)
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


def norm(g):
    g = str(g).strip().replace("-", "_")
    return re.sub(r"\.\d+$", "", g)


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


def mapa_filo(base):
    """{genome: 'Xiabingiota'|'Delongbacteria'} from Table_S1."""
    for c in glob.glob(os.path.join(base, "**", "Table_S1*.tsv"),
                       recursive=True):
        rows = le_tsv(c)
        if len(rows) < 5:
            continue
        for k, header in enumerate(rows[:4]):
            header = [x.strip() for x in header]
            # the genome column is chosen by CONTENT: Table_S1 holds
            # "Genome" holds the species label and "Accession" the GCA, and
            # matching by name picked the wrong one
            ig = None
            for i, _x in enumerate(header):
                vals = [r[i] for r in rows[k + 1:k + 40]
                        if len(r) > i and r[i].strip()]
                if vals and sum(1 for v in vals
                                if re.match(r"GC[AF][_-]\d", v.strip())) >= 0.8 * len(vals):
                    ig = i
                    break
            if_ = next((i for i, x in enumerate(header)
                        if re.fullmatch(r"phylum|filo", x, re.I)), None)
            if ig is None or if_ is None:
                continue
            m = {}
            for r in rows[k + 1:]:
                if len(r) <= max(ig, if_):
                    continue
                g, v = norm(r[ig]), r[if_]
                if not g.startswith(("GCA", "GCF")):
                    continue
                if RX_XIA.search(v):
                    m[g] = "Xiabingiota"
                elif RX_DEL.search(v):
                    m[g] = "Delongbacteria"
            if len(m) >= 20:
                print(f"  phylum read from {os.path.relpath(c, base)} ({len(m)} genomes)")
                return m
    return {}


def abre(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", errors="replace")
    return open(path, errors="replace")


def read_fasta(path):
    seqs, name, buf = [], None, []
    with abre(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs.append((name, "".join(buf)))
                name, buf = line[1:].split()[0] if len(line) > 1 else "", []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs.append((name, "".join(buf)))
    return seqs


def main():
    base = acha_base()
    print(f"Directory: {base}\n")

    phyla = mapa_filo(base)
    if not phyla:
        print("  WARNING: no Table_S1 with a phylum column; assigning")
        print("  by the genus prefix in the file name, which is less safe.")

    faas = []
    for pattern in ("**/*.faa", "**/*.faa.gz", "**/*.fa", "**/*.fasta"):
        faas += glob.glob(os.path.join(base, pattern), recursive=True)
    # one file per genome: the accession has to be in the name
    porgen = {}
    for f in sorted(set(faas)):
        m = re.search(r"(GC[AF][_-]\d{9})", os.path.basename(f))
        if not m:
            continue
        g = norm(m.group(1))
        # prefer the largest file, in case there are subsets
        if g not in porgen or os.path.getsize(f) > os.path.getsize(porgen[g]):
            porgen[g] = f

    if phyla:
        antes = len(porgen)
        porgen = {g: f for g, f in porgen.items() if g in phyla}
        if antes != len(porgen):
            print(f"\n  {antes} proteomes in the data directory; kept the {len(porgen)} da"
                  " Table_S1, and the rest was ignored (other projects in the same tree).")
    else:
        print("\n  WARNING: without Table_S1 the 22 cannot be told from the rest"
              " proteomas do HD.")

    print(f"\n  Proteomas achados: {len(porgen)} genomes")
    if len(porgen) < 22:
        print("\n" + "=" * 78)
        print("STOPPING WITHOUT WRITING")
        print("=" * 78)
        print(f"  All 22 proteomes are needed; found {len(porgen)}.")
        print("  Looked for *.faa, *.faa.gz, *.fa and *.fasta whose name holds the")
        print("  acesso GCA_xxxxxxxxx. Achados:")
        for g in sorted(porgen):
            print(f"    {g}  {os.path.relpath(porgen[g], base)}")
        print("\n  If the proteomes are in another directory, pass it as an argument.")
        sys.exit(1)

    linhas_prot = [["Protein", "Phylum", "Genome", "Length (aa)",
                    "CXXCH motifs"]]
    porgen_res = {}
    for g in sorted(porgen):
        phylum = phyla.get(g)
        if phylum is None:
            # without Table_S1 there is no way to know: do not guess a phylum
            phylum = "unassigned"
        cit = []
        n_prot = 0
        for name, seq in read_fasta(porgen[g]):
            n_prot += 1
            n = len(CXXCH.findall(seq))
            if n >= MIN_MOTIFS:
                cit.append((name, len(seq), n))
                linhas_prot.append([name, phylum, g, str(len(seq)), str(n)])
        porgen_res[g] = {"phylum": phylum, "n_prot": n_prot,
                         "cit": len(cit), "mot": sum(c[2] for c in cit),
                         "largest": max((c[2] for c in cit), default=0)}
        print(f"    {g:<16} {phylum:<15} {n_prot:>5} proteins  "
              f"{len(cit):>3} cytochromes  {sum(c[2] for c in cit):>4} motivos")

    sup = os.path.join(base, "supplementary")
    os.makedirs(sup, exist_ok=True)

    alvo_p = os.path.join(sup, "multiheme_all_22.tsv")
    with open(alvo_p, "w", newline="") as f:
        csv.writer(f, delimiter="\t").writerows(linhas_prot)

    linhas_s7 = [["Genome", "Phylum", "Multihaem cytochromes",
                  "Haem-binding motifs", "Largest cytochrome (haems)"]]
    for g in sorted(porgen_res, key=lambda x: (porgen_res[x]["phylum"], x)):
        r = porgen_res[g]
        linhas_s7.append([g, r["phylum"], str(r["cit"]), str(r["mot"]),
                          str(r["largest"])])
    alvo_s7 = os.path.join(sup, "Table_S7_haem_budget.tsv")
    with open(alvo_s7, "w", newline="") as f:
        csv.writer(f, delimiter="\t").writerows(linhas_s7)

    print(f"\n  Escrito: {alvo_s7}")
    print(f"  Escrito: {alvo_p} ({len(linhas_prot) - 1} cytochromes across the 22)")

    print("\n" + "=" * 78)
    print("CHECK AGAINST THE TEXT")
    print("=" * 78)
    for phylum in ("Xiabingiota", "Delongbacteria"):
        v = [r for r in porgen_res.values() if r["phylum"] == phylum]
        if not v:
            continue
        ns = [x["cit"] for x in v]
        ts = [x["mot"] for x in v]
        ms = [x["largest"] for x in v]
        print(f"  {phylum} (n={len(v)}):")
        print(f"    cytochromes median {statistics.median(ns):g}  faixa {min(ns)}-{max(ns)}")
        print(f"    motivos     mediana {statistics.median(ts):g}  faixa {min(ts)}-{max(ts)}")
        print(f"    largest cyt  median {statistics.median(ms):g}  faixa {min(ms)}-{max(ms)}")
        print(f"    genomes with zero cytochromes: {sum(1 for x in ns if x == 0)}")
    print("""
  The text claims:
    Xiabingiota    median 18 cytochromes, 170 motifs; cytochromes 8-23,
                   motifs 68-237; largest cytochrome median 25, up to 40
    Delongbacteria zero in 9 of 11; one genome with 9 cytochromes, 86 motifs
                   and 28 haems in its largest protein
  Any discrepancy is to be settled now, not in review.""")
    print("\n=== TERMINADO: conta_cxxch.py ===")


if __name__ == "__main__":
    main()
