#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Prepare the regeneration of the paper's figures. It does two things:

  1. Replaces the genus Idupisca with Nanshea in nomes.tsv and in
     Table_S1_genomes.tsv. The species names are not inside the scripts: every
     one of them comes from nomes.tsv, so the change is made in one file and
     all five figures come out corrected.

  2. Sends the tables the figures write to supplementary/ instead of figures/.
     The figures themselves stay in figures/.

        Figure_1_data.tsv       figure_tree.py
        Figure_2_data.tsv       figure_metabolism.py
        Figure_3_clusters.tsv   figure_multiheme.py
        Figure_4_data.tsv       figure_conduit.py
        Figure_5_samples.tsv    figure_geography.py

     The caches (biosample_cache.json, genome_stats.tsv) and the input file
     ambiente_por_amostra.tsv stay in figures/, because they are not tables of
     the paper and moving them would break the reads.

By default it only shows what it would do. To write, pass --apply; every file
it changes gets a .bak beside it.

Usage
  python3 scripts/prepare_figures.py --data-dir DIR
  python3 scripts/prepare_figures.py --data-dir DIR --apply
"""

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

VELHO, NOVO = "Idupisca", "Nanshea"

# (script file, stretch to look for, new stretch)
PATCHES = [
    ("figura1_metabolismo.py",
     'TABLE_PATH = os.path.join(FIG_DIR, "Figure_2_data.tsv")',
     'TABLE_PATH = os.path.join(SUPP_DIR, "Figure_2_data.tsv")'),
    ("figura2_arvore.py",
     'os.path.join(out_dir, "Figure_1_data.tsv")',
     'os.path.join(SUP, "Figure_1_data.tsv")'),
    ("figura4_multiheme.py",
     'TABLE_PATH = os.path.join(FIG_DIR, "Figure_3_clusters.tsv")',
     'TABLE_PATH = os.path.join(SUPP_DIR, "Figure_3_clusters.tsv")'),
    ("figura5_conduite.py",
     't = os.path.join(FIG, "Figure_4_data.tsv")',
     't = os.path.join(SUP, "Figure_4_data.tsv")'),
    ("figura5_distribuicao.py",
     'SAMPLES = os.path.join(FIG_DIR, "Figure_5_samples.tsv")',
     'SAMPLES = os.path.join(SUPP_DIR, "Figure_5_samples.tsv")'),
]

# where to insert the SUPP_DIR definition in each script: right after the line that creates
# the figures directory. In figure_tree.py the variable is called out_dir.
ANCHORS = [
    ('os.makedirs(FIG, exist_ok=True)',
     'os.makedirs(FIG, exist_ok=True)\n'
     'SUP = os.path.join(BASE, "supplementary")\n'
     'os.makedirs(SUP, exist_ok=True)'),
    ('os.makedirs(out_dir, exist_ok=True)',
     'os.makedirs(out_dir, exist_ok=True)\n'
     '    SUP = os.path.join(a.base, "supplementary")\n'
     '    os.makedirs(SUP, exist_ok=True)'),
]


def acha_base(argv):
    cands = str(_DATA) if _DATA else ""
    for b in cands:
        if os.path.isdir(os.path.join(b, "15_functional_profile")):
            return b
    for b in cands:
        if os.path.isdir(b):
            return b
    return None


def acha_scripts(argv):
    """The directory holding the five figure scripts."""
    names = {p[0] for p in PATCHES}
    cands = [a for a in argv if os.path.isdir(a)] + [
        os.path.expanduser("~/Downloads/xiabingiota"),
        os.path.expanduser("~/Downloads"),
        os.path.dirname(os.path.abspath(__file__)),
        os.getcwd()]
    best, n_melhor = None, 0
    for d in cands:
        if not os.path.isdir(d):
            continue
        n = sum(1 for x in names if os.path.exists(os.path.join(d, x)))
        if n > n_melhor:
            best, n_melhor = d, n
    return best, n_melhor


def troca_nomes(path, apply_style):
    """Swap the genus in the file; returns (n_rows_changed, examples)."""
    if not os.path.exists(path):
        return None, []
    with open(path, encoding="utf-8", errors="replace") as f:
        rows = f.readlines()
    # \b at both ends: it does not catch Nansheaceae or part of another word
    pad = re.compile(r"\b%s\b" % re.escape(VELHO))
    novas, mudou, exemplos = [], 0, []
    for ln in rows:
        nv = pad.sub(NOVO, ln)
        if nv != ln:
            mudou += 1
            if len(exemplos) < 4:
                exemplos.append((ln.rstrip("\n"), nv.rstrip("\n")))
        novas.append(nv)
    if mudou and apply_style:
        shutil.copy2(path, path + ".bak")
        with open(path, "w", encoding="utf-8") as f:
            f.writelines(novas)
    return mudou, exemplos


def patch_script(path, old, new, apply_style):
    """Apply a one-line patch and make sure SUPP_DIR is defined."""
    with open(path, encoding="utf-8", errors="replace") as f:
        txt = f.read()
    state = []
    if new in txt:
        state.append("output already points at supplementary")
    elif old not in txt:
        return "could not find the table stretch -- check by hand"
    else:
        if txt.count(old) > 1:
            return "the stretch appears %d times; leaving it alone" % txt.count(old)
        txt = txt.replace(old, new)
        state.append("table -> supplementary/")

    if re.search(r"^\s*SUP\s*=", txt, re.M):
        state.append("SUP ja definido")
    else:
        for anc, sub in ANCHORS:
            if anc in txt:
                txt = txt.replace(anc, sub, 1)
                state.append("SUP definido")
                break
        else:
            return "could not find where to define SUPP_DIR -- check by hand"

    if apply_style:
        shutil.copy2(path, path + ".bak")
        with open(path, "w", encoding="utf-8") as f:
            f.write(txt)
    return "; ".join(state)


def main():
    argv = sys.argv[1:]
    apply_style = "--aplicar" in argv
    argv = [a for a in argv if a != "--aplicar"]

    base = acha_base(argv)
    if base is None:
        sys.exit("ERROR: data directory not found. Set XIABINGIOTA_DATA or pass --data-dir\n"
                 "      Or pass the data directory as an argument.")
    scripts, n = acha_scripts(argv)
    print("Projeto : %s" % base)
    print("Scripts : %s (%d of the 5 found)" % (scripts, n))
    print("Modo    : %s\n" % ("WRITING (.bak of every file changed)"
                              if apply_style else "so mostrando -- use --aplicar"))

    sup = os.path.join(base, "supplementary")
    if not os.path.isdir(sup):
        print("supplementary/ does not exist%s" % ("; vou criar" if apply_style else ""))
        if apply_style:
            os.makedirs(sup, exist_ok=True)

    # ---- 1. the genus name ---------------------------------------------
    print("\n=== 1. %s -> %s ===" % (VELHO, NOVO))
    targets = [os.path.join(base, "nomes.tsv"),
             os.path.join(sup, "nomes.tsv"),
             os.path.join(sup, "Table_S1_genomes.tsv")]
    achou_algum = False
    for p in targets:
        n_mud, exemplos = troca_nomes(p, apply_style)
        if n_mud is None:
            print("  %-46s does not exist" % os.path.basename(p))
            continue
        achou_algum = True
        print("  %-46s %d row(s)" % (os.path.relpath(p, base), n_mud))
        for old, new in exemplos:
            print("       - %s" % old[:74])
            print("       + %s" % new[:74])
    if not achou_algum:
        print("  WARNING: found neither nomes.tsv nor Table_S1_genomes.tsv.")
        print("         Without nomes.tsv the figures come out with the GTDB labels.")

    # ---- 2. the table outputs ------------------------------------------
    print("\n=== 2. tables -> supplementary/ ===")
    if scripts is None or n == 0:
        print("  WARNING: could not find the figure scripts; pass the directory as")
        print("         argument, for example --data-dir /path/to/data")
    else:
        for name, old, new in PATCHES:
            p = os.path.join(scripts, name)
            if not os.path.exists(p):
                print("  %-26s absent" % name)
                continue
            print("  %-26s %s" % (name, patch_script(p, old, new, apply_style)))

    # ---- 3. what to run afterwards -------------------------------------
    print("\n=== 3. after that, regenerate the figures ===")
    d = scripts or "~/Downloads/xiabingiota"
    for name, _, _ in PATCHES:
        print("  python3 %s" % os.path.join(d, name))
    print("\nFiguras  -> %s" % os.path.join(base, "figures"))
    print("Tables   -> %s" % sup)
    if not apply_style:
        print("\nNothing was written. Run it again with --apply.")
    print("\n=== TERMINADO: prepara_figuras.py ===")


if __name__ == "__main__":
    main()
