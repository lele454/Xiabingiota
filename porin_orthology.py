#!/usr/bin/env python3
"""Are the decahaem lipoproteins of Xiabingiota a conserved family?

If they are orthologous to each other, the surface gate is a module of the
phylum and can be written about as one. If they are unrelated proteins that
happen to carry 8 to 11 haems and a lipobox, it is a coincidence of size and
nothing should be called a module.

It does three things:
  1. extracts the lipoproteins (Sec/SPII) among the cytochromes of the 11
     genomes, separating the decahaem ones (8 to 11 haems) from the small ones;
  2. runs phmmer all against all, for homology;
  3. runs MAFFT on the decahaem set and computes pairwise identity from the
     alignment.

Writes into lipo_ortologia/ inside the data directory. Each tool's command line
is printed before it runs.

Usage
  python3 scripts/porin_orthology.py --data-dir DIR
"""

import csv
import os
import re
import shutil
import statistics
import subprocess
import sys

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

ROOTS = [str(_DATA)] if _DATA else []

LIPOPROTEIN = "LIPO"
DECA_MIN, DECA_MAX = 8, 11
OUT_DIR = "lipo_ortologia"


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


def le_tabela(path):
    with open(path, newline="") as fh:
        am = fh.read(8192)
        fh.seek(0)
        sep = "\t" if am.count("\t") >= am.count(",") else ","
        leitor = csv.DictReader(fh, delimiter=sep)
        return (leitor.fieldnames or []), list(leitor)


def column(header, *patterns):
    for p in patterns:
        rx = re.compile(p, re.I)
        for c in header:
            if rx.search(c):
                return c
    return None


def le_signalp(path):
    pred = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            campos = line.rstrip("\n").split("\t")
            if len(campos) >= 2:
                pred[campos[0].split()[0]] = campos[1]
    return pred


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def roda(cmd, descricao):
    print(f"\n  $ {' '.join(cmd)}")
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    except FileNotFoundError:
        print(f"  {cmd[0]} is not no PATH: pulando {descricao}.")
        return None
    except subprocess.TimeoutExpired:
        print(f"  {cmd[0]} passed de 30 min: abortado.")
        return None
    if r.returncode != 0:
        print(f"  {cmd[0]} failed (codigo {r.returncode}):")
        print("  " + (r.stderr or r.stdout or "").strip()[:600])
        return None
    return r


def main():
    root = acha_raiz(sys.argv)
    print(f"Directory: {root}")

    p_pred = find_first(root, "signalp_out/prediction_results.txt", "prediction_results.txt")
    p_alvos = find_first(root, "signalp_in/targets.tsv", "targets.tsv")
    p_faa = find_first(root, "signalp_in/targets.faa", "targets.faa")
    if not (p_pred and p_alvos and p_faa):
        sys.exit("ERROR: prediction_results.txt, targets.tsv and targets.faa are all needed.")
    pred = le_signalp(p_pred)
    cab_a, targets = le_tabela(p_alvos)
    seqs = read_fasta(p_faa)
    print(f"  predicoes: {len(pred)} | targets: {len(targets)} | sequencias: {len(seqs)}")

    # haems per protein
    p_hem = find_first(root, "signalp_out/confere_signalp.tsv", "confere_signalp.tsv")
    if not p_hem:
        sys.exit("ERROR: could not find check_signalp.tsv (haems per protein).")
    cab_h, linhas_h = le_tabela(p_hem)
    c_hid = column(cab_h, r"^(protein|proteina|id)$")
    c_hh = column(cab_h, r"^(hemes|hemos|n_hemes|n_hemos|motivos)$", r"hemo|heme|motiv")
    if not (c_hid and c_hh):
        sys.exit(f"ERROR: {p_hem} with no protein/haem column. Columns: {cab_h}")
    haems = {}
    for r in linhas_h:
        try:
            haems[str(r.get(c_hid)).strip()] = int(float(r.get(c_hh)))
        except (TypeError, ValueError):
            continue
    print(f"  haems: {p_hem} ({c_hid}/{c_hh}, n={len(haems)})")

    c_id = column(cab_a, r"^(protein|proteina|id)$")
    c_gen = column(cab_a, r"^(accession|genoma|genome)$")
    c_sem = column(cab_a, r"^sem_n_term$")
    c_org = column(cab_a, r"^(origem|origin)$")
    rx_cito = re.compile(r"citocromo|cytochrome|cito|cyt|multihem", re.I)

    lipos = []
    for r in targets:
        pid = str(r.get(c_id) or "").strip()
        if not pid or pred.get(pid) != LIPOPROTEIN:
            continue
        if c_org and not rx_cito.search(str(r.get(c_org) or "")):
            continue
        if c_sem and str(r.get(c_sem) or "").strip().lower() in ("1", "true", "yes", "yes", "t"):
            continue
        h = haems.get(pid)
        if h is None or h < 4:
            continue
        s = seqs.get(pid)
        if s is None:
            print(f"  WARNING: {pid} is not em {os.path.basename(p_faa)}")
            continue
        lipos.append({"id": pid, "genome": str(r.get(c_gen) or "").strip(),
                      "haems": h, "seq": s})

    if not lipos:
        sys.exit("ERROR: no lipoprotein cytochrome found.")

    deca = [p for p in lipos if DECA_MIN <= p["haems"] <= DECA_MAX]
    peq = [p for p in lipos if p not in deca]
    print(f"\n  Cytochrome lipoproteins: {len(lipos)}"
          f"  (decahaem {DECA_MIN}-{DECA_MAX}: {len(deca)} | demais: {len(peq)})")
    for p in sorted(lipos, key=lambda x: -x["haems"]):
        stamp = "deca" if p in deca else "    "
        print(f"    {stamp}  {p['id']:<32} {p['haems']:>3} haems  {len(p['seq']):>5} aa")

    if len({p["genome"] for p in deca}) < 2:
        sys.exit("\nERROR: decahaem proteins in fewer than two genomes: no family can be claimed.")

    # ---- files -------------------------------------------------------------
    folder = os.path.join(root, OUT_DIR)
    os.makedirs(folder, exist_ok=True)
    f_todas = os.path.join(folder, "lipo_todas.faa")
    f_deca = os.path.join(folder, "lipo_deca.faa")
    for path, conj in ((f_todas, lipos), (f_deca, deca)):
        with open(path, "w") as fh:
            for p in conj:
                fh.write(f">{p['id']} haems={p['haems']}\n")
                for i in range(0, len(p["seq"]), 60):
                    fh.write(p["seq"][i:i + 60] + "\n")
    print(f"\n  Escrito: {f_todas}")
    print(f"  Escrito: {f_deca}")

    # ---- 1. phmmer all against all -----------------------------------------
    print("\n" + "=" * 80)
    print("1. HOMOLOGY (phmmer, all against all)")
    print("=" * 80)
    tbl = os.path.join(folder, "phmmer_todas.tbl")
    r = roda(["phmmer", "--max", "-E", "1000", "--tblout", tbl, f_todas, f_todas],
             "the homology search")
    pairs = {}
    if r and os.path.isfile(tbl):
        with open(tbl) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                c = line.split()
                if len(c) < 6:
                    continue
                target, consulta, ev = c[0], c[2], c[4]
                if target == consulta:
                    continue
                try:
                    pairs[(consulta, target)] = float(ev)
                except ValueError:
                    continue
        ids = [p["id"] for p in sorted(lipos, key=lambda x: -x["haems"])]
        print(f"\n  Pairs with a hit: {len(pairs)} de {len(ids) * (len(ids) - 1)} possiveis")
        print("\n  Smallest E-value of each reciprocal pair (decahaem in CAPITALS):")
        rec = []
        for i, a in enumerate(ids):
            for b in ids[i + 1:]:
                e1, e2 = pairs.get((a, b)), pairs.get((b, a))
                if e1 is not None and e2 is not None:
                    rec.append((max(e1, e2), a, b))
        rec.sort()
        for ev, a, b in rec[:30]:
            da = "D" if any(p["id"] == a and p in deca for p in lipos) else "p"
            db = "D" if any(p["id"] == b and p in deca for p in lipos) else "p"
            print(f"    {ev:>10.2g}  {da} {a:<30} {db} {b}")
        if len(rec) > 30:
            print(f"    ... more {len(rec) - 30} pares")

        # coverage among the decahaem set
        ids_d = [p["id"] for p in deca]
        n_poss = len(ids_d) * (len(ids_d) - 1) // 2
        n_rec = sum(1 for ev, a, b in rec if a in ids_d and b in ids_d and ev < 1e-10)
        print(f"\n  Reciprocal pairs among the decahaem set at E < 1e-10: {n_rec} de {n_poss}")
    else:
        print("\n  Without phmmer, run by hand:")
        print(f"    phmmer --max -E 1000 --tblout {tbl} {f_todas} {f_todas}")
        n_rec = n_poss = 0

    # ---- 2. MAFFT + identidade ---------------------------------------------
    print("\n" + "=" * 80)
    print("2. PAIRWISE IDENTITY (MAFFT on the decahaem set)")
    print("=" * 80)
    aln = os.path.join(folder, "lipo_deca.aln")
    ident = []
    exe = shutil.which("mafft")
    if exe and len(deca) >= 2:
        r = roda(["mafft", "--auto", "--quiet", f_deca], "o alinhamento")
        if r:
            with open(aln, "w") as fh:
                fh.write(r.stdout)
            print(f"  Escrito: {aln}")
            A = read_fasta(aln)
            names = list(A)
            for i, a in enumerate(names):
                for b in names[i + 1:]:
                    sa, sb = A[a], A[b]
                    pares_al = [(x, y) for x, y in zip(sa, sb) if x != "-" and y != "-"]
                    if len(pares_al) < 30:
                        continue
                    pid = 100.0 * sum(1 for x, y in pares_al if x.upper() == y.upper()) / len(pares_al)
                    ident.append((pid, a, b, len(pares_al)))
            ident.sort(reverse=True)
            print(f"\n  {'identidade':>10}  {'col.':>5}  par")
            for pid, a, b, n in ident:
                print(f"  {pid:>9.1f}%  {n:>5}  {a} / {b}")
    else:
        print("  mafft absent, or fewer than two decahaem proteins. Run by hand:")
        print(f"    mafft --auto {f_deca} > {aln}")

    # ---- verdict -----------------------------------------------------------
    print("\n" + "=" * 80)
    print("VERDICT")
    print("=" * 80)
    if ident:
        meds = [p for p, _a, _b, _n in ident]
        print(f"  Identity among the decahaem set: median {statistics.median(meds):.1f}%"
              f" (min {min(meds):.1f}%, max {max(meds):.1f}%)")
    if n_poss:
        frac = n_rec / n_poss
        print(f"  Strong reciprocal homology: {n_rec}/{n_poss} pares ({100 * frac:.0f}%)")
        print()
        if frac >= 0.8:
            print("  A single conserved family. The surface gate can be written about")
            print("  as a module of the phylum, present in 8 of the 11 genomes.")
        elif frac >= 0.4:
            print("  Partial homology: there is more than one group among the decahaem set. Look at the")
            print("  list of pairs above and see whether the groups track the phylogeny")
            print("  before calling anything a module.")
        else:
            print("  are not a family. Eight to eleven haems plus a lipobox is a coincidence")
            print("  of size, and 'conserved surface module' must NOT be written.")
            print("  The convergence in size is still a fact, but it is a different fact.")
    if ident and statistics.median([p for p, _a, _b, _n in ident]) < 25:
        print("\n  A median identity below 25% is the twilight zone: even with")
        print("  a good E-value, confirm the kinship by domain structure before")
        print("  afirmar ortologia.")

    print("\n" + "=" * 80)
    print(f"DONE. Files in {folder}")
    print("=" * 80)


if __name__ == "__main__":
    main()
