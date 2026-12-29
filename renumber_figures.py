#!/usr/bin/env python3
"""Renumber the figure outputs inside the scripts.

WHY THIS FILE EXISTS
standardise_figures.py promises --apply-scripts --from --to in its docstring,
but that feature was never written: there is no .bak, no substitution and no
write to any .py file. Running that command prints the report and exits without
changing anything, which is what happened. This script does the work.

WHAT IT DOES
It rewrites, inside quoted literals, every figure file name carrying the source
number, preserving the suffix: Figure_1.pdf becomes Figure_2.pdf and
Figure_1_data.tsv becomes Figure_2_data.tsv in the same pass. It also accepts
"Figure 1.pdf", with a space, and always writes with an underscore.

THE SWAP IS THE DANGEROUS CASE
Swapping 1 for 2 across two different files is simple. Inside ONE file that
cites both numbers, one substitution after the other collapses both onto the
same value. So --swap does both directions in a single pass, through an
intermediate marker, and never in sequence.

By default it only shows what it would do. With --apply it writes, keeping a
.bak.

Usage
  python3 scripts/renumber_figures.py --from 1 --to 2 figure_metabolism.py
  python3 scripts/renumber_figures.py --swap 1 2 first.py second.py
  python3 scripts/renumber_figures.py --swap 1 2 first.py second.py --apply
"""
import os, re, shutil, sys

args = sys.argv[1:]
APPLY = "--aplicar" in args
STAMP = "\x00FIGNUM\x00"


def tira(name, n):
    """Remove the option and its n values, returning them."""
    if name not in args:
        return None
    i = args.index(name)
    vals = args[i + 1:i + 1 + n]
    del args[i:i + 1 + n]
    return vals


troca = tira("--troca", 2)
de_para = (tira("--de", 1), tira("--to", 1))
paths = [a for a in args if not a.startswith("--")]

if troca:
    pairs = [(troca[0], troca[1]), (troca[1], troca[0])]
elif de_para[0] and de_para[1]:
    pairs = [(de_para[0][0], de_para[1][0])]
else:
    sys.exit("ERROR: use --from N --to M, or --swap A B. See the docstring.")
for a, b in pairs:
    if not (a.isdigit() and b.isdigit()):
        sys.exit("ERROR: the figure numbers have to be integers.")
if not paths:
    sys.exit("ERROR: no .py file given.")

print("Renumeracao: " + ", ".join("%s -> %s" % p for p in pairs))
print("Modo: " + ("APPLYING (with .bak)" if APPLY else "so relatorio"))

total = 0
for path in paths:
    if not os.path.isfile(path):
        print("\n%s\n   not found" % path)
        continue
    with open(path, encoding="utf-8", errors="surrogateescape") as f:
        text = original = f.read()

    # phase 1: source -> marker, so that a swap does not collapse
    found = []
    for i, (a, b) in enumerate(pairs):
        pattern = re.compile(r'(["\'][^"\']*Figure)[ _](%s)(?=[._])' % re.escape(a))

        def sub(m, i=i, a=a, b=b):
            found.append((m.group(0), a, b))
            return "%s%s%d%s" % (m.group(1), STAMP, i, STAMP)
        text = pattern.sub(sub, text)
    # phase 2: marker -> destination
    for i, (a, b) in enumerate(pairs):
        text = text.replace("%s%d%s" % (STAMP, i, STAMP), "_" + b)

    print("\n%s" % path)
    if not found:
        print("   no occurrence of the numbers asked for")
        continue
    vistos = {}
    for bruto, a, b in found:
        vistos.setdefault((a, b), 0)
        vistos[(a, b)] += 1
    for (a, b), n in sorted(vistos.items()):
        print("   Figure_%s -> Figure_%s   em %d literal(is)" % (a, b, n))
    # show the rows that change
    for ln_v, ln_n in zip(original.splitlines(), text.splitlines()):
        if ln_v != ln_n:
            print("     - %s" % ln_v.strip()[:88])
            print("     + %s" % ln_n.strip()[:88])
    total += len(found)
    if APPLY:
        bak = path + ".bak"
        if not os.path.exists(bak):
            shutil.copy2(path, bak)
            print("   backup: %s" % bak)
        else:
            print("   backup ja existe, mantido: %s" % bak)
        with open(path, "w", encoding="utf-8", errors="surrogateescape") as f:
            f.write(text)
        print("   GRAVADO")

print("\n" + "=" * 70)
print("%d literal(is) %s." % (total, "alterado(s)" if APPLY else "a alterar"))
if not APPLY and total:
    print("Run again with --apply to write.")
print("FINISHED.")
