#!/usr/bin/env python3
"""Are the "candidates" from the sensitive search really tetrapyrrole enzymes?

The broad-profile search found hits for hemE (1 genome), hemA (2) and ahbD
(11 of 11). Before writing anything about that, one has to know what each of
those proteins already is according to the project's own annotation. A profile
built from a few sequences captures the DOMAIN, not the enzyme: three AhbD
sequences, AhbD being a radical SAM enzyme, make a profile that hits any
radical SAM enzyme in any genome - and every genome has dozens.

The script:
  1. reads the .tbl files of 18_heme_estrutural and pools the hits from the
     phylum's genomes;
  2. translates the header (contig_gene) into the project's protein ID
     (GCA__index), by the record's index in the .faa file, which is how the
     annotation names it;
  3. shows what the annotation already calls that protein;
  4. puts the phylum's score beside the positive control's score, because a
     weak hit against a profile that scores high on the control is noise.

It changes nothing.

Usage
  python3 scripts/check_candidates.py --data-dir DIR
"""
import glob, os, re, sys

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_DIR_CANDIDATES = [str(_DATA)] if _DATA else []
DATA_DIR = next((b for b in DATA_DIR_CANDIDATES if os.path.isdir(b)), None)
if DATA_DIR is None:
    sys.exit("ERROR: data directory not found. Set XIABINGIOTA_DATA or pass --data-dir")
OUT_DIR = os.path.join(DATA_DIR, "18_heme_estrutural")
if not os.path.isdir(OUT_DIR):
    sys.exit("ERROR: could not find %s\n      Run heme_structural_search.py first." % OUT_DIR)
CONTROL = "GCA_016938275.1"
THRESHOLD = 1e-5


def filo_dos_genomas():
    f = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
    out = {}
    if os.path.exists(f):
        for i, ln in enumerate(open(f)):
            c = ln.rstrip("\n").split("\t")
            if i == 0:
                ia, ip = c.index("Accession"), c.index("Phylum")
            elif len(c) > max(ia, ip):
                out[c[ia].strip()] = c[ip].strip()
    return out


def hits(tbl):
    out = []
    for ln in open(tbl):
        if ln.startswith("#") or not ln.strip():
            continue
        c = ln.split()
        if len(c) >= 6:
            try:
                out.append((c[0], float(c[4]), float(c[5])))
            except ValueError:
                pass
    return out


def indice_no_faa(faa, header):
    """0-based position of the record, which is the number used in the project IDs."""
    i = 0
    with open(faa, errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                if ln[1:].split()[0] == header:
                    return i
                i += 1
    return None


def proteomas():
    out = {}
    for root, dirs, arqs in os.walk(DATA_DIR):
        dirs[:] = [d for d in dirs if not d.startswith(".")
                   and d not in ("gunc_db", "genomad_db", "dbcan_db")]
        for a in arqs:
            m = re.match(r"(GC[AF]_\d+\.\d+)\.faa$", a)
            if m and ("03_proteins" in root or m.group(1) not in out):
                out[m.group(1)] = os.path.join(root, a)
    return out


def anotacao():
    """{protein_id: (KO, definition)} from the project's annotation tables."""
    out = {}
    for p in sorted(glob.glob(os.path.join(
            DATA_DIR, "15_functional_profile", "annotation_*.tsv"))):
        with open(p, errors="replace") as f:
            header = [c.strip().lower() for c in f.readline().rstrip("\n").split("\t")]
            def col(*n):
                for x in n:
                    if x in header:
                        return header.index(x)
                return None
            ip, ik, idf = col("protein", "id"), col("ko"), col("definition", "ko definition")
            if ip is None:
                continue
            for ln in f:
                c = ln.rstrip("\n").split("\t")
                if len(c) > ip and c[ip].strip():
                    out[c[ip].strip()] = (
                        c[ik].strip() if ik is not None and len(c) > ik else "",
                        c[idf].strip() if idf is not None and len(c) > idf else "")
    return out


quem = filo_dos_genomas()
xi = {a for a, f in quem.items() if f == "Xiabingiota"}
protein = proteomas()
anot = anotacao()
print("phylum genomes: %d | proteomes: %d | annotated proteins: %d"
      % (len(xi), len(protein), len(anot)))
if not anot:
    print("WARNING: could not find 15_functional_profile/annotation_*.tsv;")
    print("       without it only the scores can be shown, not what the protein is.")

enzymes = sorted({os.path.basename(p).split("__")[0]
                  for p in glob.glob(os.path.join(OUT_DIR, "*__GC*.tbl"))})
print("\nenzymes searched: %s\n" % ", ".join(enzymes))

for enz in enzymes:
    ctrl = os.path.join(OUT_DIR, "%s__%s.tbl" % (enz, CONTROL))
    sc_ctrl = max((h[2] for h in hits(ctrl)), default=None) if os.path.exists(ctrl) else None
    cands = []
    for tbl in sorted(glob.glob(os.path.join(OUT_DIR, "%s__GC*.tbl" % enz))):
        acc = os.path.basename(tbl)[len(enz) + 2:-4]
        if acc not in xi:
            continue
        for target, ev, sc in hits(tbl):
            if ev <= THRESHOLD:
                cands.append((acc, target, ev, sc))
    if not cands:
        continue
    print("=" * 72)
    print("%s: %d candidate(s) in the phylum | best control score: %s"
          % (enz, len(cands), "%.1f" % sc_ctrl if sc_ctrl else "?"))
    for acc, target, ev, sc in sorted(cands, key=lambda x: x[2]):
        faa = protein.get(acc)
        pid, ja = "?", ("", "")
        if faa:
            i = indice_no_faa(faa, target)
            if i is not None:
                pid = "%s__%d" % (acc, i)
                ja = anot.get(pid, ("", ""))
        frac = (sc / sc_ctrl) if sc_ctrl else float("nan")
        print("  %-22s %-26s E=%-9.1g score=%-6.1f  %.0f%% do controle"
              % (acc, target, ev, sc, 100 * frac))
        print("     id do projeto: %s" % pid)
        print("     the annotation calls it: %s"
              % (" | ".join(x for x in ja if x) or "(no annotation for this id)"))
    if sc_ctrl:
        fracs = [sc / sc_ctrl for _, _, _, sc in cands]
        if max(fracs) < 0.4:
            print("  -> all below 40%% of the control: this smells of a domain "
                  "shared, not the enzyme.")
        else:
            print("  -> there is a hit comparable to the control; this one deserves a reciprocal BLAST.")
    print("")

print("=" * 72)
print("A REMINDER about the AhbABCD route: it starts from siroheme. Siroheme comes from")
print("uroporphyrinogen III, which needs hemB, hemC and hemD. If those three")
print("are absent, the route has no substrate, however often AhbD turns up.")
print("Check module M00846 (siroheme) in Table S2 before considering")
print("the alternative route as present.")
print("=== TERMINADO: confere_candidatos.py ===")
