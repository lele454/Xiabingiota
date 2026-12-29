#!/usr/bin/env python3
"""What redox potential can these cytochromes hold? The axial ligation says.

CXXCH supplies the haem iron's proximal histidine. What governs the midpoint
potential is the distal ligand, the sixth coordination:

  bis-His  -> low potential. In MtrA, the bis-His decahaem of Shewanella, the
              haems titrate between -375 and -200 mV, the range typical of
              bis-His haem (Pitts et al. 2003, 10.1074/jbc.m302582200).
  His/Met  -> higher potential than the bis-His haems beside it in the same
              protein.
  His/Lys  -> a catalytic haem rather than a conducting one (CXXCK, the NrfA
              type).

The ligand budget can be counted off the sequence. A pure bis-His protein with
n haems needs about 2n histidines: n proximal ones in the motifs and n distal.
A histidine count near n rather than 2n means the distal ligands are something
else.

The script also measures the charge environment, because an excess of acidic
residues lowers the potential, and counts aromatics, which take part in
electron hopping.

Inputs
  15_functional_profile/multiheme_*.tsv, 03_proteins/*.faa

Output
  supplementary/axial_ligation.tsv

Usage
  python3 scripts/axial_ligation.py --data-dir DIR
"""
import csv, glob, gzip, os, re, sys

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
print("Base:", DATA_DIR)

MIN_HAEMS = 4
LOCAL_WINDOW = 40                 # window in which to look for a distal histidine near the motif
CXXCH = re.compile(r"(?=(C..CH))")
CXXCK = re.compile(r"(?=(C..CK))")

s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
if not os.path.exists(s1):
    sys.exit("ERROR: could not find Table_S1_genomes.tsv")
target, name = [], {}
with open(s1) as f:
    for line in csv.DictReader(f, delimiter="\t"):
        a = (line.get("Accession") or "").strip()
        if a and (line.get("Phylum") or "").strip() == "Xiabingiota":
            target.append(a)
            name[a] = (line.get("Genome") or "").strip()

# annotation by index, to mark NrfA and the octahaem as an internal reference
ko_idx = {}
for p in sorted(glob.glob(os.path.join(DATA_DIR, "15_functional_profile",
                                       "annotation_*.tsv"))):
    with open(p, errors="replace") as f:
        header = [c.strip().lower() for c in f.readline().rstrip("\n").split("\t")]
        ip = header.index("protein") if "protein" in header else 0
        ik = header.index("ko") if "ko" in header else None
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            if len(c) <= ip:
                continue
            m = re.match(r"(GC[AF]_\d+\.\d+)__(\d+)$", c[ip].strip())
            if m and ik is not None and len(c) > ik:
                ko_idx[(m.group(1), int(m.group(2)))] = c[ik].strip()


def read_metadata(acc):
    for p in ("**/%s*.faa" % acc, "**/%s*.faa.gz" % acc):
        h = glob.glob(os.path.join(DATA_DIR, p), recursive=True)
        if h:
            path = sorted(h, key=len)[0]
            break
    else:
        return
    open_maybe_gzip = gzip.open if path.endswith(".gz") else open
    idx, header, buf = -1, None, []
    with open_maybe_gzip(path, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                if header:
                    yield idx, header, "".join(buf).replace("*", "")
                idx += 1
                header, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if header:
        yield idx, header, "".join(buf).replace("*", "")


rows = []
for acc in sorted(target, key=lambda x: name[x]):
    for idx, header, seq in read_metadata(acc):
        pos = [m.start() for m in CXXCH.finditer(seq)]
        n = len(pos)
        if n < MIN_HAEMS:
            continue
        his_motivo = set(i + 4 for i in pos)          # the proximal histidine of each motif
        his_todas = [i for i, c in enumerate(seq) if c == "H"]
        his_livres = [i for i in his_todas if i not in his_motivo]
        # a free histidine inside some motif's window
        local = 0
        for i in pos:
            if any(abs(h - i) <= LOCAL_WINDOW for h in his_livres):
                local += 1
        met = seq.count("M")
        acid = seq.count("D") + seq.count("E")
        base_ = seq.count("K") + seq.count("R")
        arom = seq.count("Y") + seq.count("W") + seq.count("F")
        rows.append({
            "genome": name[acc], "prot": header, "aa": len(seq), "hemes": n,
            "ko": ko_idx.get((acc, idx), "") or "-",
            "his_total": len(his_todas),
            "his_por_heme": round(len(his_todas) / float(n), 2),
            "his_livres": len(his_livres),
            "hemes_com_his_local": local,
            "frac_his_local": round(local / float(n), 2),
            "met": met, "met_por_heme": round(met / float(n), 2),
            "CXXCK": len(CXXCK.findall(seq)),
            "acidos": acid, "basicos": base_,
            "carga_liq": base_ - acid,
            "carga_por_heme": round((base_ - acid) / float(n), 2),
            "aromaticos": arom})

if not rows:
    sys.exit("ERROR: no cytochrome found.")
rows.sort(key=lambda r: -r["hemes"])

print("\n" + "=" * 118)
print("AXIAL LIGAND BUDGET  (pure bis-His expects his_per_haem near 2.0)")
print("%-22s %-24s %5s %8s %7s %8s %8s %8s %6s"
      % ("genome", "protein", "hemes", "His/heme", "%local", "Met/heme",
         "carga/h", "KO", "CXXCK"))
for r in rows[:28]:
    print("%-22s %-24s %5d %8.2f %6.0f%% %8.2f %8.1f %8s %6d"
          % (r["genome"][:22], r["prot"][-24:], r["hemes"], r["his_por_heme"],
             100 * r["frac_his_local"], r["met_por_heme"], r["carga_por_heme"],
             r["ko"][:8], r["CXXCK"]))
if len(rows) > 28:
    print("... %d more (all of them in the TSV)" % (len(rows) - 28))


def med(v):
    v = sorted(v)
    return float("nan") if not v else (
        v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2)


def block(rot, sub):
    if not sub:
        return
    print("\n  %s (n = %d):" % (rot, len(sub)))
    print("     His per haem    median %.2f   range %.2f to %.2f"
          % (med([r["his_por_heme"] for r in sub]),
             min(r["his_por_heme"] for r in sub),
             max(r["his_por_heme"] for r in sub)))
    print("     free His near a motif, median %.0f%% of the haems"
          % (100 * med([r["frac_his_local"] for r in sub])))
    print("     Met per haem    median %.2f" % med([r["met_por_heme"] for r in sub]))
    print("     net charge per haem, median %.1f"
          % med([r["carga_por_heme"] for r in sub]))


print("\n" + "=" * 118)
print("SUMMARY BY CLASS")
block("giants, 20 haems or more", [r for r in rows if r["hemes"] >= 20])
block("intermediarios, 10 a 19", [r for r in rows if 10 <= r["hemes"] < 20])
block("pequenos, 4 a 9", [r for r in rows if r["hemes"] < 10])
block("INTERNAL REFERENCE: NrfA (K03385)",
      [r for r in rows if r["ko"] == "K03385"])
block("INTERNAL REFERENCE: octahaem (K10535)",
      [r for r in rows if r["ko"] == "K10535"])

d = os.path.join(DATA_DIR, "16_heme")
os.makedirs(d, exist_ok=True)
t = os.path.join(d, "ligacao_axial.tsv")
with open(t, "w", newline="") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("\ngravado: %s" % t)

print("\n" + "=" * 118)
print("HOW TO READ")
print("His per haem near 2.0 with low Met per haem: bis-His at nearly every")
print("haem, and the potential range is MtrA's, -400 to -100 mV. That window")
print("delivers electrons to an acceptor of HIGHER potential - Fe(III) and")
print("Mn(IV) oxides, humics, an external partner - and does NOT reach sulfate,")
print("CO2 or protons, which lie below it. That really does narrow the acceptor list.")
print("\nHis per haem near 1.0: the distal ligands are not histidines. Met per haem")
print("above 1 opens high-potential His/Met haem, and changes the conclusion.")
print("\nMETHOD CAVEAT: a global histidine count does not prove coordination - that")
print("takes a structure or spectroscopy. This bounds the hypothesis, it does not")
print("confirm it, and the number goes into the paper as residue composition, never")
print("as a measured potential. The %local column is weaker still: in a multi-haem")
print("cytochrome the distal ligand usually comes from elsewhere in the chain.")
print("=== TERMINADO: ligacao_axial.py ===")
