#!/usr/bin/env python3
"""Build the Boltz-2 input for the decahaem lipoproteins of family A.

NOT RUN HERE: it writes the YAML files and prints the commands, for you to run
on a machine with a GPU. The part that builds the YAML has been tested; the
prediction itself has never been run here.

What it does that a hand-written YAML would not: it finds the CXXCH motifs in
the sequence and emits the covalent thioether bond restraints between each
cysteine and the corresponding haem's vinyl carbons. Without those, Boltz treats
the nine haems as free ligands and they do not end up where they belong.

Usage
  python3 scripts/family_a_boltz.py --data-dir DIR [--id PROTEIN]
"""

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
OUT_DIR = "boltz_familia_a"

# Family A, from the phmmer clustering (all 15 pairs at E <= 1e-99).
FAMILY_A = [
    "GCA_020634015.1__1315", "GCA_030429345.1__80", "GCA_030685015.1__359",
    "GCA_041675285.1__2125", "GCA_903876255.1__171", "GCA_964345075.1__1044",
]

# Vinyl carbons of the haem (CCD: HEM) that form the thioether with the cysteines
# do CXXCH. A convencao usual liga a primeira Cys ao CAB e a segunda ao CAC;
# if the model comes out with the geometry swapped, swap these two names.
VINIL_1, VINIL_2 = "CAB", "CAC"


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


def motivos_cxxch(seq):
    """1-based positions of the two cysteines of each CXXCH, with overlap."""
    out = []
    for m in re.finditer(r"(?=C..CH)", seq):
        i = m.start()
        out.append((i + 1, i + 4))      # Cys1, Cys2 em base 1
    return out


def cadeia_id(n):
    """A, B, ... Z, AA, AB, ..."""
    s = ""
    n += 1
    while n:
        n, r = divmod(n - 1, 26)
        s = chr(65 + r) + s
    return s


def monta_yaml(pid, seq, cys):
    L = ["version: 1", "sequences:",
         "  - protein:", "      id: A", f"      sequence: {seq}"]
    for k in range(len(cys)):
        L += ["  - ligand:", f"      id: {cadeia_id(k + 1)}", "      ccd: HEM"]
    L.append("constraints:")
    for k, (c1, c2) in enumerate(cys):
        cid = cadeia_id(k + 1)
        for pos, vinil in ((c1, VINIL_1), (c2, VINIL_2)):
            L += ["  - bond:",
                  f"      atom1: [A, {pos}, SG]",
                  f"      atom2: [{cid}, 1, {vinil}]"]
    return "\n".join(L) + "\n"


def main():
    root = acha_raiz(sys.argv)
    escolhido = None
    for i, a in enumerate(sys.argv):
        if a == "--id" and i + 1 < len(sys.argv):
            escolhido = sys.argv[i + 1]

    p_faa = find_first(root, "lipo_ortologia/lipo_deca.faa", "lipo_deca.faa",
                 "signalp_in/targets.faa", "targets.faa")
    if not p_faa:
        sys.exit("ERROR: could not find lipo_deca.faa. Run porin_orthology.py first.")
    seqs = read_fasta(p_faa)
    print(f"Sequencias: {p_faa} ({len(seqs)})")

    targets = [escolhido] if escolhido else [p for p in FAMILY_A if p in seqs]
    if escolhido and escolhido not in seqs:
        sys.exit(f"ERROR: {escolhido} is not em {p_faa}.")
    if not targets:
        print("\nWARNING: no family A id is in that file. Available:")
        for k in seqs:
            print(f"    {k}")
        sys.exit("Pass one with --id.")

    folder = os.path.join(root, OUT_DIR)
    os.makedirs(folder, exist_ok=True)
    escritos = []
    for pid in targets:
        seq = seqs[pid]
        cys = motivos_cxxch(seq)
        print(f"\n{pid}: {len(seq)} aa, {len(cys)} motivos CXXCH")
        if not cys:
            print("  no CXXCH motif: skipping")
            continue
        if len(cys) > 12:
            print(f"  WARNING: {len(cys)} haems goes past what has been validated for")
            print("  a prediction with cofactor. Treat the result as exploratory.")
        name = os.path.join(folder, pid.replace(".", "_") + ".yaml")
        with open(name, "w") as fh:
            fh.write(monta_yaml(pid, seq, cys))
        escritos.append(name)
        print(f"  escrito: {name}")

    if not escritos:
        sys.exit("\nNada escrito.")

    print("\n" + "=" * 76)
    print("HOW TO RUN (on a machine with an NVIDIA GPU; none of this was run here)")
    print("=" * 76)
    print("""
  Install once, in an environment of its own:

    python3 -m venv ~/boltz-env
    ~/boltz-env/bin/pip install boltz==2.1.1

  The weights (several GB) are downloaded on first use. Boltz-2 comes from the
  Boltz authors (MIT); check the licence before using it in published work.

  Prediction, one file at a time:
""")
    for n in escritos:
        print(f"    ~/boltz-env/bin/boltz predict {n} \\")
        print(f"        --use_msa_server --out_dir {os.path.join(root, OUT_DIR, 'out')}")
    print("""
  --use_msa_server sends the SEQUENCE to ColabFold's public MSA server. If you
  would rather it did not, build the MSA locally and pass the a3m with --msa,
  without that option.

  Then, in the model:
    - Fe-Fe distances between consecutive haems; below about 15 A supports
      hopping conduction along the chain;
    - the residues coordinating each Fe: two histidines would confirm
      bis-histidine, which so far is only inferred from composition;
    - structural comparison with MtrC (PDB 6QYC) and with the Mtr complex
      (PDB 6R2Q), by Foldseek or DALI.
""")
    print("=" * 76)
    print(f"FIM. {len(escritos)} file(s) in {folder}")
    print("=" * 76)


if __name__ == "__main__":
    main()
