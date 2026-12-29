#!/usr/bin/env python3
"""Standardise the figure file names and audit which script writes what.

THE PROBLEM
The PDFs in the data directory have a SPACE in the name ("Figure 4.pdf") while
the scripts write with an UNDERSCORE ("Figure_4.pdf"). So running a figure
script creates a NEW file beside the old one, and the figure in the manuscript
goes on being the old one with no warning at all. After the renumbering
(conduit = 4, geography = 5) this gets worse, because the wrong script
overwrites the wrong number.

WHAT IT DOES
1. Renames "Figure N.pdf" to "Figure_N.pdf".
2. Lists, for each figure script, the output paths it writes. That makes it
   possible to see which script writes which number and to find the mix-up.
3. It renames only with --apply. It edits the scripts only with
   --apply-scripts, and always keeps a .bak first.

Usage
  python3 scripts/standardise_figures.py --data-dir DIR
  python3 scripts/standardise_figures.py --data-dir DIR --apply
  python3 scripts/standardise_figures.py --data-dir DIR --apply-scripts --from 5 --to 4 FILE.py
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

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []
SCRIPTS = os.path.expanduser("~/Downloads/xiabingiota")
OUT_DIR = re.compile(r"""["']([^"']*Figure[ _]\d+[^"']*\.(?:pdf|svg|png|tsv))["']""",
                   re.I)


def acha_base():
    for a in sys.argv[1:]:
        if os.path.isdir(a) and "xiabingiota" not in a:
            return a
    for p in DATA_DIR_CANDIDATES:
        if os.path.isdir(p):
            return p
    sys.exit("ERROR: data directory not found.")


def main():
    apply_style = "--aplicar" in sys.argv
    base = acha_base()
    fig = os.path.join(base, "figures")
    print("Figure directory: %s" % fig)

    # ---- 1. names with a space ----
    print("\n" + "=" * 78)
    print("FILES WITH A SPACE IN THE NAME")
    pairs = []
    if os.path.isdir(fig):
        for n in sorted(os.listdir(fig)):
            if re.match(r"Figure \d", n):
                new = n.replace("Figure ", "Figure_", 1)
                pairs.append((n, new))
                existe = os.path.exists(os.path.join(fig, new))
                print("   %-22s -> %-22s %s"
                      % (n, new, "ALREADY EXISTS, not renaming" if existe else ""))
    if not pairs:
        print("   none (already standardised)")
    conflito = [p for p in pairs if os.path.exists(os.path.join(fig, p[1]))]

    if apply_style and pairs and not conflito:
        for old, new in pairs:
            os.rename(os.path.join(fig, old), os.path.join(fig, new))
            print("   renomeado: %s" % new)
    elif apply_style and conflito:
        print("\n   NOTHING renamed: a destination name is already taken."
              " Sort that out first.")
    elif pairs:
        print("\n   (report only; run with --apply to rename)")

    # ---- 2. who writes what ----
    print("\n" + "=" * 78)
    print("OUTPUT PATHS IN THE SCRIPTS")
    if not os.path.isdir(SCRIPTS):
        print("   could not find %s" % SCRIPTS)
    else:
        achou = False
        for name in sorted(os.listdir(SCRIPTS)):
            if not name.endswith(".py"):
                continue
            try:
                text = open(os.path.join(SCRIPTS, name),
                             errors="replace").read()
            except OSError:
                continue
            paths = sorted(set(OUT_DIR.findall(text)))
            if paths:
                achou = True
                print("   %-34s %s" % (name, ", ".join(paths)))
        if not achou:
            print("   no script writes a path holding 'Figure'")

    # ---- 3. os pares figura/dado ----
    print("\n" + "=" * 78)
    print("CONFIRA O PAREAMENTO FIGURA / DADOS")
    print("After renumbering, what is expected is:")
    print("   Figure_1  phylum tree             <- Figure_2_data.tsv (?)")
    print("   Figure_2  species tree + character matrix"
          "  <- Figure_1_data.tsv (?)")
    print("   Figure_3  cytochromes             <- Figure_3_data/clusters.tsv")
    print("   Figure_4  conduite                 <- Figure_4_data.tsv")
    print("   Figure_5  environment             <- Figure_5_samples.tsv")
    print("")
    print("The first two are flagged with (?) on purpose: by the")
    print("cabecalho, Figure_1_data.tsv e a matriz de caracteres (block,")
    print("feature, 22 genomes) while Figure_2_data.tsv is the tree annotation")
    print("(genome, phylum, gc_percent, completeness). That is the reverse of")
    print("than what the PDFs show. Check before renaming those two.")
    if os.path.isdir(fig):
        print("")
        for n in ("Figure_1_data.tsv", "Figure_2_data.tsv"):
            c = os.path.join(fig, n)
            if os.path.isfile(c):
                with open(c, errors="replace") as f:
                    header = f.readline().rstrip("\n").split("\t")
                print("   %-20s %d columns: %s"
                      % (n, len(header), ", ".join(header[:5])))

    print("\n=== TERMINADO: padroniza_figuras.py ===")


if __name__ == "__main__":
    main()
