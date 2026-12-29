#!/usr/bin/env python3
"""Build the input FASTA for SignalP 6 and flag the proteins with no N-terminus.

WHY
The proteins come from MAGs. A gene that begins at the end of a contig has no
N-terminus, and no predictor can call a signal peptide on it: it enters as a
negative through truncation, not through biology. Prodigal records this in the
header as partial=10 or partial=11 (the first digit is the 5' end). The 69%
figure as it stands has those proteins in the denominator, so the number is
biased downwards.

WHAT IT DOES
Pools the multi-haem cytochromes of both phyla and the exported enzymes,
extracts the sequences from the .faa files by record index, reads the partial=
field of each header and writes:

    signalp_in/targets.faa   SignalP input, header = protein id
    signalp_in/targets.tsv   protein, accession, index, partial, no_n_term,
                             length, source

Usage
  python3 scripts/prepare_signalp.py --data-dir DIR

Then:
  signalp6 --fastafile signalp_in/targets.faa --organism other \
           --mode fast --format none --output_dir signalp_out
"""
import glob
import gzip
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

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []
PROTEIN_ID = re.compile(r"^(GC[AF]_\d+\.\d+)__(\d+)$")


def acha_base():
    for a in sys.argv[1:]:
        if os.path.isdir(a):
            return a
    for p in DATA_DIR_CANDIDATES:
        if os.path.isdir(p):
            return p
    sys.exit("ERROR: data directory not found.")


def open_maybe_gzip(p):
    return gzip.open(p, "rt", errors="replace") if p.endswith(".gz") \
        else open(p, errors="replace")


def le_col(path, names):
    """Read a table and return (index of the column asked for, rows)."""
    with open_maybe_gzip(path) as f:
        header = [c.strip() for c in f.readline().rstrip("\n").split("\t")]
        baixo = [c.lower() for c in header]
        i = None
        for n in names:
            if n in baixo:
                i = baixo.index(n)
                break
        if i is None:
            return None, []
        return i, [ln.rstrip("\n").split("\t") for ln in f if ln.strip()]


def coleta(base):
    """protein id -> origin"""
    targets = {}
    sources = [
        ("cytochrome", os.path.join(base, "supplementary",
                                   "Table_S3_multiheme.tsv"), ("protein",)),
        ("cytochrome", os.path.join(base, "15_functional_profile",
                                   "multiheme_CAIWAD01.tsv"), ("protein",)),
        ("exportada", os.path.join(base, "15_functional_profile",
                                   "exported_degradation.tsv"), ("protein",)),
    ]
    sources += [("sister cytochrome", c, ("protein", "prot"))
               for c in glob.glob(os.path.join(base, "**",
                                               "*multiheme*UBA4055*.tsv"),
                                  recursive=True)]
    sources += [("sister cytochrome", c, ("protein", "prot"))
               for c in glob.glob(os.path.join(base, "**",
                                               "multiheme_families.tsv"),
                                  recursive=True)]
    for origem, path, names in sources:
        if not os.path.isfile(path):
            continue
        i, rows = le_col(path, names)
        if i is None:
            print("   %s: no protein column, skipped"
                  % os.path.relpath(path, base))
            continue
        n = 0
        for r in rows:
            if len(r) <= i:
                continue
            pid = r[i].strip()
            if PROTEIN_ID.match(pid):
                targets.setdefault(pid, origem)
                n += 1
        print("   %-46s %5d ids (%s)" % (os.path.relpath(path, base), n,
                                         origem))
    return targets


def main():
    base = acha_base()
    print("Directory: %s" % base)
    print("\ncollecting protein ids:")
    targets = coleta(base)
    if not targets:
        sys.exit("ERROR: none id no formato GCA_xxxxx.y__N encontrado.")
    print("target proteins in total: %d" % len(targets))

    por_acc = {}
    for pid in targets:
        m = PROTEIN_ID.match(pid)
        por_acc.setdefault(m.group(1), {})[int(m.group(2))] = pid
    print("genomes: %d" % len(por_acc))

    out_dir = os.path.join(base, "signalp_in")
    os.makedirs(out_dir, exist_ok=True)
    faa_out = os.path.join(out_dir, "targets.faa")
    tsv_out = os.path.join(out_dir, "targets.tsv")

    escritas, sem_faa, sem_n = 0, [], 0
    nao_achados = []
    with open(faa_out, "w") as g, open(tsv_out, "w") as t:
        t.write("protein\taccession\tindex\tpartial\tsem_n_term\taa\torigem\n")
        for acc, idxs in sorted(por_acc.items()):
            cam = None
            for pad in ("**/%s*.faa" % acc, "**/%s*.faa.gz" % acc):
                h = glob.glob(os.path.join(base, pad), recursive=True)
                if h:
                    cam = sorted(h, key=len)[0]
                    break
            if cam is None:
                sem_faa.append(acc)
                continue
            with open_maybe_gzip(cam) as f:
                idx = -1
                header = None
                seq = []
                pendentes = dict(idxs)

                def despeja():
                    """Write the current record if it is a target."""
                    nonlocal sem_n, escritas
                    if header is None or idx not in pendentes:
                        return
                    pid = pendentes.pop(idx)
                    m = re.search(r"partial=(\d\d)", header)
                    partial = m.group(1) if m else "??"
                    sn = partial[:1] == "1"
                    if sn:
                        sem_n += 1
                    s_aa = "".join(seq)
                    g.write(">%s\n" % pid)
                    for k in range(0, len(s_aa), 60):
                        g.write(s_aa[k:k + 60] + "\n")
                    t.write("%s\t%s\t%d\t%s\t%s\t%d\t%s\n"
                            % (pid, acc, idx, partial,
                               "yes" if sn else "no", len(s_aa), targets[pid]))
                    escritas += 1

                for ln in f:
                    if ln.startswith(">"):
                        despeja()
                        idx += 1
                        header = ln.rstrip("\n")
                        seq = []
                    else:
                        seq.append(ln.strip())
                despeja()
                if pendentes:
                    nao_achados.extend(pendentes.values())

    print("\nsequences written: %d of %d targets" % (escritas, len(targets)))
    if sem_faa:
        print("WARNING: no .faa for %d genomes: %s"
              % (len(sem_faa), ", ".join(sem_faa[:5])))
    if nao_achados:
        print("WARNING: %d targets not found by index in the .faa (index outside"
              " of the file, or a .faa of another version): %s"
              % (len(nao_achados), ", ".join(sorted(nao_achados)[:5])))
    print("with no N-terminus (5' partial): %d (%.0f%% of those written)"
          % (sem_n, 100.0 * sem_n / escritas if escritas else 0))
    print("\ngravado: %s" % faa_out)
    print("gravado: %s" % tsv_out)
    print("\nnow run:")
    print("  signalp6 --fastafile %s --organism other \\" % faa_out)
    print("           --mode fast --format none --output_dir %s"
          % os.path.join(base, "signalp_out"))
    print("=== TERMINADO: prepara_signalp.py ===")


if __name__ == "__main__":
    main()
