#!/usr/bin/env python3
"""How many histidines per haem, really? The slope, not the ratio.

Histidines per haem falls from 3.50 in the small proteins to 2.16 in the
giants. That is not a different ligation: it is overhead. Every protein carries
structural histidines that bind no haem, and in a five-haem protein that
constant inflates the ratio.

The honest model is His_total = a*n + background, where 'a' is the ligation
stoichiometry and 'background' comes from the proteome's own composition. An
'a' near 2 means bis-His; near 1, a distal ligand that is not a histidine.

The background is not a guess: it comes from the frequency of His and Met in
the proteins of the same genome that are NOT cytochromes, multiplied by each
cytochrome's length. The excess over that background is what is regressed
against the number of haems.

Confidence interval by bootstrap, with no scipy.

Usage
  python3 scripts/ligand_slope.py --data-dir DIR
"""
import csv, glob, gzip, os, random, re, sys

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
N_BOOT = 2000
CXXCH = re.compile(r"(?=(C..CH))")
random.seed(20261225)

s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
target, name = [], {}
with open(s1) as f:
    for line in csv.DictReader(f, delimiter="\t"):
        a = (line.get("Accession") or "").strip()
        if a and (line.get("Phylum") or "").strip() == "Xiabingiota":
            target.append(a)
            name[a] = (line.get("Genome") or "").strip()


def read_metadata(acc):
    for p in ("**/%s*.faa" % acc, "**/%s*.faa.gz" % acc):
        h = glob.glob(os.path.join(DATA_DIR, p), recursive=True)
        if h:
            path = sorted(h, key=len)[0]
            break
    else:
        return
    open_maybe_gzip = gzip.open if path.endswith(".gz") else open
    header, buf = None, []
    with open_maybe_gzip(path, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                if header:
                    yield header, "".join(buf).replace("*", "")
                header, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if header:
        yield header, "".join(buf).replace("*", "")


# --- background and cytochromes, per genome ----------------------------
cit = []
fundo_h = fundo_m = fundo_aa = 0
for acc in sorted(target, key=lambda x: name[x]):
    for header, seq in read_metadata(acc):
        n = len(CXXCH.findall(seq))
        if n >= MIN_HAEMS:
            cit.append({"genome": name[acc], "prot": header, "aa": len(seq),
                        "hemes": n, "his": seq.count("H"), "met": seq.count("M")})
        else:
            fundo_h += seq.count("H")
            fundo_m += seq.count("M")
            fundo_aa += len(seq)

if not cit or not fundo_aa:
    sys.exit("ERROR: no cytochrome or no background protein.")
fh = fundo_h / float(fundo_aa)
fm = fundo_m / float(fundo_aa)
print("background (non-cytochrome proteins, %d aa): His %.4f/residue, Met %.4f/residue"
      % (fundo_aa, fh, fm))
print("cytochromes: %d" % len(cit))

for r in cit:
    r["his_fundo"] = fh * r["aa"]
    r["met_fundo"] = fm * r["aa"]
    r["his_exc"] = r["his"] - r["his_fundo"]
    r["met_exc"] = r["met"] - r["met_fundo"]


def ols(xs, ys):
    """Slope and intercept by least squares."""
    k = len(xs)
    mx = sum(xs) / float(k)
    my = sum(ys) / float(k)
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx == 0:
        return float("nan"), float("nan")
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    a = sxy / sxx
    return a, my - a * mx


def boot(xs, ys, n=N_BOOT):
    k = len(xs)
    out = []
    for _ in range(n):
        idx = [random.randrange(k) for _ in range(k)]
        a, _b = ols([xs[i] for i in idx], [ys[i] for i in idx])
        if a == a:
            out.append(a)
    out.sort()
    lo = out[int(0.025 * len(out))]
    hi = out[int(0.975 * len(out)) - 1]
    return lo, hi


def relata(rot, ys_key, esperado_bis, sub):
    xs = [r["hemes"] for r in sub]
    ys = [r[ys_key] for r in sub]
    a, b = ols(xs, ys)
    lo, hi = boot(xs, ys)
    print("\n  %s (n = %d)" % (rot, len(sub)))
    print("     slope: %.2f per haem   95%% CI %.2f to %.2f" % (a, lo, hi))
    print("     intercept: %.1f  (structural overhead above the background)" % b)
    if esperado_bis is not None:
        dentro_2 = lo <= 2.0 <= hi
        dentro_1 = lo <= 1.0 <= hi
        dentro_0 = lo <= 0.0 <= hi
        print("     consistent with 2.0 (bis-His): %s | with 1.0: %s | with 0: %s"
              % ("yes" if dentro_2 else "no",
                 "yes" if dentro_1 else "no",
                 "yes" if dentro_0 else "no"))
    return a, lo, hi


print("\n" + "=" * 92)
print("EXCESS HISTIDINE AGAINST HAEM COUNT")
print("(the CXXCH motif already supplies 1 His per haem; bis-His needs the second,")
print(" so a slope of 2 = bis-His throughout, a slope of 1 = the proximal one alone)")
relata("all cytochromes", "his_exc", True, cit)
relata("giants, 20 haems or more", "his_exc", True,
       [r for r in cit if r["hemes"] >= 20])
relata("pequenos, 4 a 9", "his_exc", True, [r for r in cit if r["hemes"] < 10])

print("\n" + "=" * 92)
print("EXCESS METHIONINE AGAINST HAEM COUNT")
print("(if Met were the distal ligand it would scale with haem number;")
print(" a slope near 0 says it is not)")
relata("all cytochromes", "met_exc", True, cit)
relata("giants, 20 haems or more", "met_exc", True,
       [r for r in cit if r["hemes"] >= 20])

# --- residuos: quem foge da reta ---------------------------------------
xs = [r["hemes"] for r in cit]
ys = [r["his_exc"] for r in cit]
a, b = ols(xs, ys)
for r in cit:
    r["his_esperado"] = a * r["hemes"] + b
    r["residuo"] = r["his_exc"] - r["his_esperado"]
des = sorted(cit, key=lambda r: r["residuo"])
print("\n" + "=" * 92)
print("QUEM FOGE DA RETA (candidatos a ligacao diferente)")
print("  FEWER histidines than expected (the distal ligand may not be His):")
for r in des[:6]:
    print("     %-24s %-24s %3d haems, %+.1f His"
          % (r["genome"][:24], r["prot"][-24:], r["hemes"], r["residuo"]))
print("  MORE histidines than expected:")
for r in des[-6:]:
    print("     %-24s %-24s %3d haems, %+.1f His"
          % (r["genome"][:24], r["prot"][-24:], r["hemes"], r["residuo"]))

d = os.path.join(DATA_DIR, "16_heme")
os.makedirs(d, exist_ok=True)
t = os.path.join(d, "inclinacao_ligante.tsv")
with open(t, "w", newline="") as f:
    campos = ["genome", "prot", "aa", "hemes", "his", "met", "his_fundo",
              "met_fundo", "his_exc", "met_exc", "his_esperado", "residuo"]
    w = csv.DictWriter(f, delimiter="\t", fieldnames=campos, extrasaction="ignore")
    w.writeheader()
    for r in cit:
        w.writerow({k: (round(v, 2) if isinstance(v, float) else v)
                    for k, v in r.items()})
print("\ngravado: %s" % t)

print("\n" + "=" * 92)
print("HOW TO READ")
print("A slope whose 95%% CI brackets 2, with a Met slope around 0:")
print("bis-His at practically every haem, and the potential range is that of")
print("MtrA. The His/haem ratio per class does NOT show this because the overhead")
print("structural overhead inflates the small proteins; the slope is immune to that.")
print("\nWARNING: composition is not coordination. This shows that the budget of")
print("histidine CAN ACCOMMODATE bis-His at every haem, not that the haems are")
print("assim ligados. A frase do artigo e sobre composicao de residuo.")
print("=== TERMINADO: inclinacao_ligante.py ===")
