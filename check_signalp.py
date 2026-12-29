#!/usr/bin/env python3
"""Read SignalP 6 output and recompute everything that rested on the heuristic.

RECOMPUTES
1. The fraction of haem motifs in proteins carrying a signal peptide, now over
   the set WITH an N-terminus (the 5'-partial sequences leave the denominator).
2. The loci that combine a type I signal with a lipobox, by SignalP.
3. The agreement matrix between the sequence heuristic and SignalP.

Where agreement is high, the Methods can cite SignalP 6 and the topology caveat
leaves the Limits section. Where it is not, we find that out now.

Usage
  python3 scripts/check_signalp.py --data-dir DIR
"""
import glob
import os
import sys
from collections import defaultdict

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []

# SignalP 6 -> classe usada no artigo
ENZYME_CLASS = {"OTHER": "none", "SP": "tipo I", "TAT": "tipo I",
          "LIPO": "lipobox", "TATLIPO": "lipobox", "PILIN": "pilina"}
# regra de sequencia -> the same escala
RULE = {"-": "none", "": "none", "I": "tipo I", "II (lipobox)": "lipobox",
         "II": "lipobox", "no": "none", "yes": "tipo I"}


def acha_base():
    for a in sys.argv[1:]:
        if os.path.isdir(a):
            return a
    for p in DATA_DIR_CANDIDATES:
        if os.path.isdir(p):
            return p
    sys.exit("ERROR: data directory not found.")


def le_tabela(path):
    with open(path, errors="replace") as f:
        header = [c.strip() for c in f.readline().rstrip("\n").split("\t")]
        return header, [ln.rstrip("\n").split("\t") for ln in f if ln.strip()]


def col(header, *names):
    baixo = [c.lower() for c in header]
    for n in names:
        if n in baixo:
            return baixo.index(n)
    for n in names:
        for i, c in enumerate(baixo):
            if n in c:
                return i
    return None


def main():
    base = acha_base()
    print("Directory: %s" % base)

    f_alvos = os.path.join(base, "signalp_in", "targets.tsv")
    if not os.path.isfile(f_alvos):
        sys.exit("ERROR: could not find %s. Run prepare_signalp.py first."
                 % f_alvos)
    header, rows = le_tabela(f_alvos)
    i_p = col(header, "protein")
    i_sn = col(header, "sem_n_term")
    i_or = col(header, "origin")
    targets = {r[i_p]: {"sem_n": r[i_sn] == "yes", "origin": r[i_or]}
             for r in rows if len(r) > max(i_p, i_sn, i_or)}
    print("targets: %d (%d with no N-terminus)"
          % (len(targets), sum(1 for v in targets.values() if v["sem_n"])))

    # SignalP output
    cands = glob.glob(os.path.join(base, "**", "prediction_results.txt"),
                      recursive=True)
    if not cands:
        sys.exit("ERROR: could not find prediction_results.txt. Run SignalP"
                 " first:\n  signalp6 --fastafile %s --organism other"
                 " --mode fast --format none --output_dir %s"
                 % (os.path.join(base, "signalp_in", "targets.faa"),
                    os.path.join(base, "signalp_out")))
    f_pred = sorted(cands, key=os.path.getmtime)[-1]
    print("predicoes: %s" % os.path.relpath(f_pred, base))
    pred = {}
    with open(f_pred, errors="replace") as f:
        for ln in f:
            if ln.startswith("#") or not ln.strip():
                continue
            c = ln.rstrip("\n").split("\t")
            if len(c) >= 2:
                pred[c[0].strip().split()[0]] = c[1].strip()
    print("predicted proteins: %d" % len(pred))
    missing = [p for p in targets if p not in pred]
    if missing:
        print("WARNING: %d targets with no prediction: %s"
              % (len(missing), ", ".join(sorted(missing)[:5])))

    # haems and rule, from wherever they are
    haems, regra, group, genome = {}, {}, {}, {}
    for name, cps in (("clusters_citocromos.tsv",
                       ("hemes", "signal", "group", "genome", "acesso", "idx")),
                      ("Table_S3_multiheme.tsv",
                       ("cxxch", "signal peptide", None, "genome", None, None))):
        for c in glob.glob(os.path.join(base, "**", name), recursive=True):
            cb, ls = le_tabela(c)
            i_h = col(cb, cps[0])
            i_s = col(cb, cps[1])
            i_g = col(cb, cps[2]) if cps[2] else None
            i_gen = col(cb, cps[3]) if cps[3] else None
            i_acc = col(cb, cps[4]) if cps[4] else None
            i_idx = col(cb, cps[5]) if cps[5] else None
            i_prot = col(cb, "protein", "prot")
            used = 0
            for r in ls:
                if i_acc is not None and i_idx is not None \
                        and len(r) > max(i_acc, i_idx):
                    pid = "%s__%s" % (r[i_acc].strip(), r[i_idx].strip())
                elif i_prot is not None and len(r) > i_prot:
                    pid = r[i_prot].strip()
                else:
                    continue
                if pid not in targets:
                    continue
                used += 1
                if i_h is not None and len(r) > i_h:
                    try:
                        haems[pid] = int(float(r[i_h]))
                    except ValueError:
                        pass
                if i_s is not None and len(r) > i_s and pid not in regra:
                    regra[pid] = RULE.get(r[i_s].strip().lower(),
                                           RULE.get(r[i_s].strip(), "?"))
                if i_g is not None and len(r) > i_g:
                    group[pid] = r[i_g].strip()
                if i_gen is not None and len(r) > i_gen:
                    genome[pid] = r[i_gen].strip()
            if used:
                print("   %s: %d targets" % (os.path.relpath(c, base), used))

    # ---- 1. fraction of motifs in proteins with a signal ----
    print("\n" + "=" * 80)
    print("HAEM MOTIFS IN PROTEINS WITH A SIGNAL PEPTIDE")
    for label, filtro in (("all targets", lambda p: True),
                           ("with an N-terminus only",
                            lambda p: not targets[p]["sem_n"])):
        tot = com = 0
        for p, h in haems.items():
            if not filtro(p) or p not in pred:
                continue
            tot += h
            if ENZYME_CLASS.get(pred[p], "none") != "none":
                com += h
        if tot:
            print("   %-20s %5d de %5d motivos (%.0f%%)"
                  % (label, com, tot, 100.0 * com / tot))
        else:
            print("   %-20s no motifs counted" % label)
    print("   (the figure to report is the lower one: the upper holds proteins")
    print("    truncated at the N-terminus, where no signal can be called)")

    # ---- 2. loci with type I + lipobox ----
    print("\n" + "=" * 80)
    print("LOCI COMBINING TYPE I WITH A LIPOBOX (by SignalP)")
    if not group:
        print("   no group column: cytochrome_clusters.tsv was not found")
    else:
        por_locus = defaultdict(set)
        gen_locus = {}
        for p, g in group.items():
            if p in pred:
                k = (genome.get(p, "?"), g)
                por_locus[k].add(ENZYME_CLASS.get(pred[p], "none"))
                gen_locus[k] = genome.get(p, "?")
        good = [k for k, v in por_locus.items()
                if "tipo I" in v and "lipobox" in v]
        print("   loci avaliados: %d" % len(por_locus))
        print("   with type I AND lipobox: %d, in %d genomes"
              % (len(good), len({gen_locus[k] for k in good})))
        for k in sorted(good)[:12]:
            print("      %s  locus %s" % (k[0][:40], k[1]))

    # ---- 3. concordancia ----
    print("\n" + "=" * 80)
    print("SEQUENCE HEURISTIC AGAINST SIGNALP")
    classes = ["none", "tipo I", "lipobox", "pilina"]
    m = defaultdict(int)
    n = 0
    for p in targets:
        if p in pred and p in regra and regra[p] in classes:
            m[(regra[p], ENZYME_CLASS.get(pred[p], "none"))] += 1
            n += 1
    if not n:
        print("   no protein with both calls; nothing to compare")
    else:
        print("   %-12s %s" % ("regra \\ SP", "  ".join("%9s" % c
                                                        for c in classes)))
        for r in classes:
            print("   %-12s %s" % (r, "  ".join("%9d" % m[(r, c)]
                                                for c in classes)))
        hit = sum(m[(c, c)] for c in classes)
        print("\n   concordancia: %d de %d (%.0f%%)"
              % (hit, n, 100.0 * hit / n))
        if hit / n >= 0.9:
            print("   >> High. The heuristic supported what the paper said; swap in")
            print("      the citation to SignalP 6 and drop the caveat from Limits.")
        else:
            print("   >> Low. The paper's figures have to be those of the")
            print("      SignalP, not the heuristic's. See where it goes wrong above.")

    out_dir = os.path.join(base, "signalp_out", "confere_signalp.tsv")
    os.makedirs(os.path.dirname(out_dir), exist_ok=True)
    with open(out_dir, "w") as g:
        g.write("protein\torigem\tsem_n_term\themes\tregra\tsignalp\tlocus\n")
        for p in sorted(targets):
            g.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\n"
                    % (p, targets[p]["origin"],
                       "yes" if targets[p]["sem_n"] else "no",
                       haems.get(p, ""), regra.get(p, ""),
                       ENZYME_CLASS.get(pred.get(p, ""), ""), group.get(p, "")))
    print("\ngravado: %s" % out_dir)
    print("=== TERMINADO: confere_signalp.py ===")


if __name__ == "__main__":
    main()
