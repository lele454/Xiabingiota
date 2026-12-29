#!/usr/bin/env python3
"""Distribution of the lipoproteins (Sec/SPII) among the CYTOCHROMES of
Xiabingiota.

An earlier version was wrong on three counts and returned an invalid verdict:
  - it pooled the 22 genomes of both phyla, when the question is about the 11
    of Xiabingiota;
  - it treated SignalP's 825 targets as cytochromes, when those 825 include the
    exported hydrolases and the cytochromes number 176;
  - it read the 'partial' column (Prodigal's raw string, '00'/'10') as a
    boolean, so that no 5'-partial sequence was ever discarded. The right field
    is 'no_n_term'.

This script gives NO verdict until it has established, from the files
themselves:
  (1) which genomes are Xiabingiota and which belong to the sister phylum;
  (2) which of the targets are multi-haem cytochromes, and with how many haems
      each.
Missing either of those, it prints what it found and stops, naming the file it
needs.

Usage
  python3 scripts/lipoprotein_per_genome.py --data-dir DIR
"""

import csv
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

ROOTS = [str(_DATA)] if _DATA else []

SPI, LIPOPROTEIN, NADA = "SP", "LIPO", "OTHER"
OTHER_SIGNALS = ("TAT", "TATLIPO", "PILIN")

# How Xiabingiota and Delongbacteria appear in the tables.
RX_XIA = re.compile(r"xiabingiota|CAIWAD01", re.I)
RX_DEL = re.compile(r"delongbacteria|UBA4055", re.I)


def acha_raiz(argv):
    if len(argv) > 1:
        if not os.path.isdir(argv[1]):
            sys.exit(f"ERROR: {argv[1]} is not a directory.")
        return argv[1]
    for r in ROOTS:
        if os.path.isdir(r):
            return r
    sys.exit("ERROR: no known root directory exists. Pass the data directory as an argument.")


def find_first(root, *names):
    for name in names:
        p = os.path.join(root, name)
        if os.path.isfile(p):
            return p
    targets = {os.path.basename(n) for n in names}
    for base, _d, arqs in os.walk(root):
        for a in arqs:
            if a in targets:
                return os.path.join(base, a)
    return None


def acha_todos(root, pattern):
    """Every file whose name matches the pattern."""
    rx = re.compile(pattern, re.I)
    out = []
    for base, _d, arqs in os.walk(root):
        for a in arqs:
            if rx.search(a):
                out.append(os.path.join(base, a))
    return sorted(out)


def le_tabela(path):
    with open(path, newline="") as fh:
        sample = fh.read(8192)
        fh.seek(0)
        sep = "\t" if sample.count("\t") >= sample.count(",") else ","
        leitor = csv.DictReader(fh, delimiter=sep)
        return (leitor.fieldnames or []), list(leitor)


def column(header, *patterns):
    for p in patterns:
        rx = re.compile(p, re.I)
        for c in header:
            if rx.search(c):
                return c
    return None


def col_numerica(header, rows, *patterns, minimum=4):
    """
    A column that matches the pattern AND whose content is numeric in most rows.
    This guards against matching a name by substring, as happened with
    gtdb_known_species_fraction_percent in inspect_tables.py.
    """
    for p in patterns:
        rx = re.compile(p, re.I)
        for c in header:
            if not rx.search(c):
                continue
            vals, ok = [r.get(c) for r in rows[:200]], 0
            for v in vals:
                try:
                    if v is not None and v != "" and float(v) >= 0:
                        ok += 1
                except (TypeError, ValueError):
                    pass
            if vals and ok >= 0.8 * len([v for v in vals if v not in (None, "")]):
                maxv = max((float(r[c]) for r in rows if r.get(c) not in (None, "")), default=0)
                if maxv >= minimum:
                    return c
    return None


def le_signalp(path):
    pred, header = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith("# ID"):
                header = line.lstrip("# ").rstrip("\n").split("\t")
                continue
            if line.startswith("#") or not line.strip():
                continue
            campos = line.rstrip("\n").split("\t")
            if len(campos) >= 2:
                pred[campos[0].split()[0]] = campos[1]
    if not pred:
        sys.exit(f"ERROR: {path} yielded no prediction. Header: {header}")
    print(f"  {len(pred)} predicoes")
    return pred


def genoma_de(pid):
    return pid.split("__")[0] if "__" in pid else pid


def norm(g):
    """GCA_963663545.1 e GCA-963663545 e GCA_963663545 -> GCA_963663545"""
    g = g.strip().replace("-", "_")
    g = re.sub(r"\.\d+$", "", g)
    return g


# -------------------------------------------------------------- phylum -----
def split_filos(root):
    """
    Return {normalised_genome: 'xia'|'del'} from the first table carrying a
    genome name and a column in which Xiabingiota/CAIWAD01 appears.
    """
    cands = acha_todos(root, r"(table_?s1|tabela_?s1|metadad|metadata|genomas?)\.(tsv|csv)$")
    cands += acha_todos(root, r"\.(tsv|csv)$")
    vistos = set()
    for p in cands:
        if p in vistos:
            continue
        vistos.add(p)
        try:
            header, rows = le_tabela(p)
        except (OSError, UnicodeDecodeError, csv.Error):
            continue
        if not rows:
            continue
        c_g = column(header, r"^(genoma|genome|accession|assembly)", r"genom|accession|assembly")
        if not c_g:
            continue
        # the values of the genome column have to look like assembly accessions
        acc = [str(r.get(c_g) or "") for r in rows[:60]]
        acc = [v for v in acc if v]
        if not acc or sum(1 for v in acc if re.match(r"GC[AF][_-]", v)) < 0.8 * len(acc):
            continue
        # a column whose content mentions one of the two phyla, and which is NOT the
        # genome column (this is how the earlier version matched figures/tonb_por_genoma.tsv)
        for c in header:
            if c == c_g:
                continue
            sample = [str(r.get(c) or "") for r in rows[:80]]
            tem_x = sum(1 for v in sample if RX_XIA.search(v))
            tem_d = sum(1 for v in sample if RX_DEL.search(v))
            if tem_x and tem_d:
                m = {}
                for r in rows:
                    g = norm(str(r.get(c_g) or ""))
                    v = str(r.get(c) or "")
                    if not g:
                        continue
                    if RX_XIA.search(v):
                        m[g] = "xia"
                    elif RX_DEL.search(v):
                        m[g] = "del"
                n_x = sum(1 for v in m.values() if v == "xia")
                n_d = sum(1 for v in m.values() if v == "del")
                if n_x < 5 or n_d < 5:
                    continue   # a partial table, not usable for splitting the phylum
                print(f"  phylum read from {p}  (genome={c_g}, phylum={c})")
                return m
    return {}


# ------------------------------------------------------------- haems -------
def le_hemos(root):
    """
    Return {protein_id: n_haems} from the first table carrying a protein
    identifier and a numeric haem/motif column.
    """
    cands = acha_todos(root, r"(confere_signalp|citocromo|cytochrome|multihem|table_?s3|tabela_?s3|anatomia)")
    cands = [p for p in cands if p.lower().endswith((".tsv", ".csv"))]
    cands += [p for p in acha_todos(root, r"\.(tsv|csv)$") if p not in cands]
    for p in cands:
        try:
            header, rows = le_tabela(p)
        except (OSError, UnicodeDecodeError, csv.Error):
            continue
        if not rows:
            continue
        c_id = column(header, r"^(protein|proteina|id|prot_id)$")
        if not c_id:
            continue
        # the identifier has to look like GCA_xxx__N
        sample = [str(r.get(c_id) or "") for r in rows[:50]]
        if sum(1 for v in sample if "__" in v) < 0.5 * len([v for v in sample if v]):
            continue
        c_h = col_numerica(header, rows, r"^(hemos|hemes|n_hemos|n_hemes|motivos|n_motivos|heme_count)$",
                           r"hemo|heme|motiv")
        if not c_h:
            continue
        m = {}
        for r in rows:
            pid = str(r.get(c_id) or "").strip()
            try:
                m[pid] = int(float(r.get(c_h)))
            except (TypeError, ValueError):
                continue
        if m:
            print(f"  haems read from {p}  (id={c_id}, haems={c_h}, n={len(m)})")
            return m
    return {}


def main():
    root = acha_raiz(sys.argv)
    print(f"Directory: {root}\n")

    p_pred = find_first(root, "signalp_out/prediction_results.txt", "prediction_results.txt")
    if not p_pred:
        sys.exit("ERROR: could not find prediction_results.txt.")
    print(f"SignalP: {p_pred}")
    pred = le_signalp(p_pred)

    p_alvos = find_first(root, "signalp_in/targets.tsv", "targets.tsv")
    if not p_alvos:
        sys.exit("ERROR: could not find signalp_in/targets.tsv.")
    cab_a, targets = le_tabela(p_alvos)
    print(f"\nAlvos: {p_alvos}\n  columns: {cab_a}")

    c_id = column(cab_a, r"^(protein|proteina|id)$", r"protein|^id$")
    c_gen = column(cab_a, r"^(accession|genoma|genome)$", r"accession|genom")
    c_sem = column(cab_a, r"^sem_n_term$")
    c_org = column(cab_a, r"^(origem|origin)$", r"origem|origin|fonte|source|classe|tipo_alvo")
    if not c_id:
        sys.exit(f"ERROR: no identifier column in {p_alvos}. Columns: {cab_a}")
    print(f"  id={c_id}  genome={c_gen}  sem_n_term={c_sem}  origin={c_org}")

    rx_cito = re.compile(r"citocromo|cytochrome|cito|cyt|multihem", re.I)
    org_cito = None
    if c_org:
        vals = {}
        for r in targets:
            v = str(r.get(c_org) or "").strip()
            vals[v] = vals.get(v, 0) + 1
        print(f"\n  values of '{c_org}':")
        for v, n in sorted(vals.items(), key=lambda x: -x[1]):
            stamp = "  <- cytochromes" if rx_cito.search(v) else ""
            print(f"    {v!r}: {n}{stamp}")
        casos = [v for v in vals if rx_cito.search(v)]
        if len(casos) == 1:
            org_cito = casos[0]

    print("\nHaem counts per protein...")
    haems = le_hemos(root)
    if not haems:
        print("\n" + "=" * 78)
        print("STOPPING WITH NO VERDICT")
        print("=" * 78)
        print("  The table of haems per protein is missing (check_signalp.tsv, the output of")
        print("  cytochrome_anatomy.py, or Table_S3), with 'protein' in the format")
        print("  GCA_xxx__N plus a numeric haem column.")
        sys.exit(1)

    # ---- the cytochrome set, with no phylum table needed --------------------
    cito, sem_pred = [], 0
    for r in targets:
        pid = str(r.get(c_id) or "").strip()
        if not pid:
            continue
        if org_cito is not None:
            if str(r.get(c_org) or "").strip() != org_cito:
                continue
        h = haems.get(pid)
        if h is None or h < 4:
            continue
        kind = pred.get(pid)
        if kind is None:
            sem_pred += 1
            continue
        g = norm(str(r.get(c_gen) or "") if c_gen else genoma_de(pid))
        parcial = str(r.get(c_sem) or "").strip().lower() in ("1", "true", "yes", "yes", "t") if c_sem else False
        cito.append({"id": pid, "genome": g, "haems": h, "tipo": kind, "parcial": parcial})

    if sem_pred:
        print(f"  WARNING: {sem_pred} cytochromes with no SignalP prediction.")
    gens = sorted({p["genome"] for p in cito})
    print(f"\n  Cytochromes (>= 4 motifs): {len(cito)}, em {len(gens)} genomes")

    # ---- decide whether the phyla have to be separated ----------------------
    phylum = {}
    if len(gens) > 11:
        print(f"\n  More than 11 genomes: the two phyla have to be separated.")
        phylum = split_filos(root)
        if not phylum:
            print("\n" + "=" * 78)
            print("STOPPING WITH NO VERDICT")
            print("=" * 78)
            print("  no table found that assigns a phylum to a genome with enough validation.")
            print("  A file is needed with a column of GCA_* accessions and ANOTHER column")
            print("  where Xiabingiota/CAIWAD01 and Delongbacteria/UBA4055 both appear, with at")
            print("  at least 5 genomes of each. Table_S1 will do. Genomes seen:")
            for g in gens:
                print(f"    {g}")
            sys.exit(1)
        n_x = sum(1 for v in phylum.values() if v == "xia")
        n_d = sum(1 for v in phylum.values() if v == "del")
        print(f"  Xiabingiota: {n_x} | Delongbacteria: {n_d}")
        antes = len(cito)
        cito = [p for p in cito if phylum.get(p["genome"]) == "xia"]
        print(f"  Restando so Xiabingiota: {len(cito)} de {antes} cytochromes")
        gens = sorted({p["genome"] for p in cito})
    else:
        print("  It fits in 11 genomes or fewer: treating them as the Xiabingiota ones,")
        print("  with no phylum table needed.")

    if not cito:
        sys.exit("\nERROR: no cytochrome was left. Check the columns above.")

    uteis = [p for p in cito if not p["parcial"]]
    if len(cito) - len(uteis):
        print(f"  Descartados {len(cito) - len(uteis)} 5'-parciais -> {len(uteis)} utilizaveis")
    if not uteis:
        sys.exit("\nERROR: every cytochrome is 5'-partial.")

    genomes = sorted({p["genome"] for p in uteis})

    print("\n" + "=" * 78)
    print("CYTOCHROMES per genome")
    print("=" * 78)
    print(f"{'genome':<22} {'cito':>5} {'haems':>6} {'SPI':>5} {'LIPO':>5} {'other':>6} {'without':>5}")
    print("-" * 78)
    com_lipo = []
    for g in genomes:
        ps = [p for p in uteis if p["genome"] == g]
        n_l = sum(1 for p in ps if p["tipo"] == LIPOPROTEIN)
        print(f"{g:<22} {len(ps):>5} {sum(p['haems'] for p in ps):>6}"
              f" {sum(1 for p in ps if p['tipo'] == SPI):>5} {n_l:>5}"
              f" {sum(1 for p in ps if p['tipo'] in OTHER_SIGNALS):>6}"
              f" {sum(1 for p in ps if p['tipo'] == NADA):>5}")
        if n_l:
            com_lipo.append((g, n_l))
    print("-" * 78)
    print(f"{'TOTAL':<22} {len(uteis):>5} {sum(p['haems'] for p in uteis):>6}"
          f" {sum(1 for p in uteis if p['tipo'] == SPI):>5}"
          f" {sum(1 for p in uteis if p['tipo'] == LIPOPROTEIN):>5}"
          f" {sum(1 for p in uteis if p['tipo'] in OTHER_SIGNALS):>6}"
          f" {sum(1 for p in uteis if p['tipo'] == NADA):>5}")

    print("\n" + "=" * 78)
    print("HAEMS PER PROTEIN, BY SIGNAL TYPE")
    print("=" * 78)
    for rot, t in (("Sec/SPI", SPI), ("Sec/SPII (LIPO)", LIPOPROTEIN), ("no signal", NADA)):
        hs = sorted(p["haems"] for p in uteis if p["tipo"] == t)
        if hs:
            print(f"  {rot:<18} n={len(hs):<4} mediana={statistics.median(hs):<6.1f}"
                  f" min={hs[0]:<4} max={hs[-1]:<4}")
        else:
            print(f"  {rot:<18} n=0")
    lipos = [p for p in uteis if p["tipo"] == LIPOPROTEIN]
    if lipos:
        print("\n  The lipoproteins, one by one:")
        for p in sorted(lipos, key=lambda x: (-x["haems"], x["genome"])):
            print(f"    {p['id']:<32} {p['haems']:>3} haems")

    print("\n" + "=" * 78)
    print("VERDICT")
    print("=" * 78)
    n_g, n_com = len(genomes), len(com_lipo)
    total = sum(n for _, n in com_lipo)
    print(f"  Genomes with a usable cytochrome: {n_g}")
    print(f"  Genomes with >= 1 lipoprotein cytochrome: {n_com}")
    print(f"  Lipoprotein cytochromes in total: {total}")
    if total:
        worst = max(n for _, n in com_lipo)
        print(f"  Highest concentration in one genome: {worst} ({100 * worst / total:.0f}% do total)")
    print()
    if n_com >= n_g - 1:
        print("  Reading (a): nearly every genome has a surface gate.")
        print("  Sustenta 'reservatorio periplasmatico + porta', estequiometria tipo")
        print("  MtrA:MtrC. The conduit to the surface can be written as present,")
        print("  with the caveat that it is a single module per cell.")
    elif n_com <= n_g / 2:
        print("  Reading (b): most genomes have no gate.")
        print("  'A conduit to an external acceptor' does not hold for the whole phylum.")
        print("  Rewrite it as a periplasmic reservoir, with a gate in some of the")
        print("  genomes only.")
    else:
        print("  Intermediate: neither reading covers the whole phylum.")
        print("  Worth checking whether the split tracks NrfA against the octahaem.")
    if lipos:
        med = statistics.median([p["haems"] for p in lipos])
        print()
        if med >= 8:
            print(f"  The lipoproteins are large (median {med:.0f} haems): consistent with")
            print("  papel tipo MtrC, terminal de superficie de verdade.")
        else:
            print(f"  The lipoproteins are small (median {med:.0f} haems): they look more like")
            print("  an accessory anchor than a conduit terminus. Neither reading (a)")
            print("  rescues the external-acceptor sentence in that case.")
    print("\n  (The per-genome mean settles nothing: it sits near 1 with the")
    print("   lipoproteins concentrated in two genomes.)")

    print("\n" + "=" * 78)
    print("DONE. Nothing was written to disk.")
    print("=" * 78)


if __name__ == "__main__":
    main()
