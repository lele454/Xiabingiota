#!/usr/bin/env python3
"""Sequence clues to the orientation of the decahaem lipoprotein (family A), and
preparation of the structural comparison.

It does three things:
  1. locates each lipoprotein's lipidated cysteine and prints residues +2, +3
     and +4, with the lipobox and the signal peptide;
  2. writes the N-terminal regions to a FASTA file for alignment, and says
     whether the +2 residue is conserved across the six;
  3. prints the commands for the structural comparison against MtrC (6QYC) and
     the Mtr complex (6R2Q), for when the Boltz run finishes.

MIND THE WEIGHT OF THIS EVIDENCE. The +2 rule was established in Escherichia
coli and governs retention in the inner membrane against dispatch to the outer
one; it does NOT distinguish a periplasm-facing surface from a solvent-exposed
one, and it does not transfer well outside the enterobacteria. What this script
produces is weak evidence, to be reported with that caveat and never to carry a
conclusion. The strong clue is the structural one, in step 3.

Usage
  python3 scripts/porin_topology.py --data-dir DIR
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

ROOTS = [str(_DATA)] if _DATA else []
OUT_DIR = "topologia_porta"
LIPOPROTEIN = "LIPO"
DECA_MIN, DECA_MAX = 8, 11

# References of known localisation, for the structural comparison.
REFS = [
    ("6QYC", "MtrC of Shewanella baltica: decahaem, lipoprotein, EXPOSED"),
    ("6R2Q", "the Mtr complex: MtrA, a PERIPLASMIC decahaem inside the MtrB barrel"),
]


def acha_raiz(argv):
    for a in argv[1:]:
        if not a.startswith("--"):
            if not os.path.isdir(a):
                sys.exit(f"ERROR: {a} is not a directory.")
            return a
    for r in ROOTS:
        if os.path.isdir(r):
            return r
    sys.exit("ERROR: no known root. Pass the data directory as an argument.")


def find_first(root, *names):
    for n in names:
        p = os.path.join(root, n)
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


def le_signalp(path):
    """{id: (tipo, texto_bruto_do_CS)}"""
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) >= 2:
                out[c[0].split()[0]] = (c[1], c[-1] if len(c) > 2 else "")
    return out


def pos_corte(cs_txt):
    """
    'CS pos: 17-18. LSAGC...' -> 17 (the last residue before the cut, 1-based).
    Returns None when it cannot be read.
    """
    m = re.search(r"CS pos:\s*(\d+)-(\d+)", cs_txt or "")
    return int(m.group(1)) if m else None


def main():
    root = acha_raiz(sys.argv)
    print(f"Directory: {root}\n")

    p_pred = find_first(root, "signalp_out/prediction_results.txt", "prediction_results.txt")
    p_faa = find_first(root, "signalp_in/targets.faa", "targets.faa")
    p_hem = find_first(root, "signalp_out/confere_signalp.tsv", "confere_signalp.tsv")
    if not (p_pred and p_faa and p_hem):
        sys.exit("ERROR: prediction_results.txt, targets.faa and check_signalp.tsv are all needed.")
    pred = le_signalp(p_pred)
    seqs = read_fasta(p_faa)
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
    print(f"  signalp: {p_pred} ({len(pred)})")
    print(f"  sequencias: {p_faa} ({len(seqs)})")
    print(f"  haems: {p_hem} ({len(haems)})")

    # targets: cytochrome lipoproteins in the decahaem window
    targets = []
    for pid, (kind, cs) in pred.items():
        if kind != LIPOPROTEIN:
            continue
        h = haems.get(pid)
        if h is None or not (DECA_MIN <= h <= DECA_MAX):
            continue
        s = seqs.get(pid)
        if s is None:
            print(f"  WARNING: {pid} with no sequence in {os.path.basename(p_faa)}")
            continue
        targets.append({"id": pid, "haems": h, "seq": s, "cs": cs})
    if not targets:
        sys.exit("\nERROR: no decahaem lipoprotein found.")
    targets.sort(key=lambda x: x["id"])
    print(f"\n  Decahaem lipoproteins ({DECA_MIN}-{DECA_MAX} haems): {len(targets)}")

    # ---- 1. cisteina lipidada e os residuos seguintes ----------------------
    print("\n" + "=" * 84)
    print("1. REGIAO DE ENDERECAMENTO APOS A CISTEINA LIPIDADA")
    print("=" * 84)
    print("  Consenso LES de Bacteroidetes (Lauber et al. 2016, mBio): K-(D/E)2 ou")
    print("  Q-A-(D/E)2, just after Cys+1. What matters, by their account, is the")
    print("  composicao, a posicao e a CARGA NEGATIVA GLOBAL da regiao.")
    print("  Xiabingiota is not Bacteroidetes, so this is an analogy to test, not")
    print("  evidence. E. coli's +2 rule is a different matter: it governs inner")
    print("  inner against outer, not the face.\n")
    print(f"{'protein':<30}{'haems':>6}{'lipobox':>9}  {'+2..+8':<9}{'carga':>6}{'  acidos':<9}")
    print("-" * 84)
    ACIDO, BASICO = set("DE"), set("KR")
    groups = {}
    for a in targets:
        p = pos_corte(a["cs"])
        if p is None:
            print(f"{a['id']:<30}{a['haems']:>6}  (did not read 'CS pos' of {a['cs'][:34]!r})")
            continue
        seq, idx = a["seq"], p
        if idx >= len(seq):
            print(f"{a['id']:<30}{a['haems']:>6}  (cut past the end of the sequence)")
            continue
        res_cys = seq[idx]
        if res_cys != "C":
            print(f"{a['id']:<30}{a['haems']:>6}  (posicao {p+1} e {res_cys}, not Cys)")
            continue
        lipobox = seq[max(0, idx - 4):idx + 1]
        cauda = seq[idx + 1: idx + 8]            # +2 ate +8
        carga = sum(-1 for c in cauda if c in ACIDO) + sum(1 for c in cauda if c in BASICO)
        n_ac = sum(1 for c in cauda if c in ACIDO)
        print(f"{a['id']:<30}{a['haems']:>6}{lipobox:>9}  {cauda:<9}{carga:>+6}{n_ac:>6}")
        a.update({"cutoff": p, "cauda": cauda, "carga": carga})
        groups.setdefault(cauda[:2], []).append(a["id"])

    comc = [a for a in targets if "cauda" in a]
    if comc:
        print(f"\n  Groups by the +2/+3 pair:")
        for k, v in sorted(groups.items(), key=lambda x: -len(x[1])):
            print(f"    {k}-  {len(v)} protein(s)")
        cargas = [a["carga"] for a in comc]
        print(f"\n  Carga de +2 a +8: de {min(cargas):+d} a {max(cargas):+d}")
        neg = [a for a in comc if a["carga"] < 0]
        print(f"  With a negative net charge: {len(neg)} de {len(comc)}")
        print()
        if len(neg) == len(comc):
            print("  All negative. The region has the property that the LES of")
            print("  Bacteroidetes requires. That does NOT demonstrate exposure: it only says the")
            print("  hypothesis deserves a bench test, and that is how it should be written.")
        elif neg:
            print("  Partly negative, partly not. If the split tracks the families of the")
            print("  phmmer, it is a signal; if it cuts across, it is noise.")
        else:
            print("  none negative. The region does not resemble the LES; nothing here")
            print("  suggests export to the surface by that route.")

    # ---- 2. N-termini for alignment ----------------------------------------
    folder = os.path.join(root, OUT_DIR)
    os.makedirs(folder, exist_ok=True)
    f_nt = os.path.join(folder, "nterminais.faa")
    n = 0
    with open(f_nt, "w") as fh:
        for a in targets:
            if "cutoff" not in a:
                continue
            trecho = a["seq"][:a["cutoff"] + 40]
            fh.write(f">{a['id']} cutoff={a['cutoff']} haems={a['haems']}\n{trecho}\n")
            n += 1
    print(f"\n  Escrito: {f_nt} ({n} sequences, signal + 40 mature residues)")
    print(f"    mafft --auto \"{f_nt}\" > \"{os.path.join(folder, 'nterminais.aln')}\"")

    # ---- 3. comparacao estrutural ------------------------------------------
    print("\n" + "=" * 84)
    print("3. STRUCTURAL COMPARISON (the clue that counts)")
    print("=" * 84)
    print("""
  MtrC and MtrA are both decahaem and have OPPOSITE localisations, so
  structural similarity to one or the other really is informative:
""")
    for pdb, desc in REFS:
        print(f"    {pdb}  {desc}")
    saida_boltz = os.path.join(root, "boltz_familia_a", "out")
    tem = os.path.isdir(saida_boltz)
    print(f"\n  Boltz output in {saida_boltz}: {'encontrada' if tem else 'ainda does not exist'}")
    print("""
  Once there are models, with Foldseek:

    conda install -c conda-forge -c bioconda foldseek    # or the GitHub binary
    foldseek databases PDB pdb_db tmp
    foldseek easy-search MODEL.cif pdb_db hits.m8 tmp --format-output \\
        "query,target,fident,alntmscore,evalue"

  Look for 6QYC and 6R2Q among the hits and compare their alntmscore. Closer to
  MtrC favours surface exposure; closer to MtrA inside the barrel favours a
  periplasmic face. Neither settles the question, which only the bench can
  settle, but it breaks the tie that the sequence cannot break.

  Look at the domain architecture too: MtrC has four domains with the haems in
  a staggered cross, presenting a broad surface for external contact; MtrA is
  an essentially linear wire. That difference is visible by eye in the model,
  before any score.
""")
    print("=" * 84)
    print(f"DONE. Files in {folder}")
    print("=" * 84)


if __name__ == "__main__":
    main()
