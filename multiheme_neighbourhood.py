#!/usr/bin/env python3
"""Are the large multi-haem cytochromes wires? And if they are, what do they point
at?

74% of the phylum's haem budget sits in proteins with no KO, and the ten
largest (20 to 40 haems) carry no annotation at all. This script looks, in the
files already in the data directory, for the three things that tell the
hypotheses apart:

  1. A NEIGHBOURING PORIN. A porin-cytochrome module (the MtrAB type) is the
     signature of conduction across the outer membrane. The porin usually has
     NO KO, so the script does not search by word alone: it flags as a
     candidate every KO-less neighbour of the right size (500 to 900 residues)
     sitting beside a large cytochrome.

  2. INTERNAL REPEATS. Cytochromes that polymerise into nanowires (OmcS, OmcZ)
     are built from short repeats. The script compares each large protein with
     itself offset by 40 to 200 residues and reports the best identity. A
     protein with no repeat stays near chance (about 5 to 8%); a real repeat
     goes above 25%.

  3. WHO IT LIVES WITH. If the large cytochromes sit in the same cluster as the
     oxidases, electrons are coming in; if they sit with dehydrogenases, they
     are going out. The script lists the neighbouring KOs and counts each kind.

Nothing here proves function. What the script does is say whether the evidence
exists before the sentence goes into the discussion.

Usage
  python3 scripts/multiheme_neighbourhood.py --data-dir DIR
  python3 scripts/multiheme_neighbourhood.py --data-dir DIR --haems 8 --window 7
"""
import argparse, csv, glob, os, re, sys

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
OUT_DIR = os.path.join(DATA_DIR, "figures", "multiheme_vizinhanca.tsv")
os.makedirs(os.path.dirname(OUT_DIR), exist_ok=True)

# words that give away an outer-membrane porin in the annotation
PORIN = (r"outer membrane|porin|beta-barrel|\bomp[a-z]?\b|tonb-dependent|"
          r"lptd|bama|surface antigen")
# and those that are assembly machinery, present in every genome: they do not count
ASSEMBLY = r"\blptd\b|\bbama\b|assembly|insertase|translocase|secretion"
OXIDASE = r"oxidase|cytochrome c oxidase|cytochrome bd|cytochrome o"
DEHYDROGENASE = r"dehydrogenase|hydrogenase|reductase"


def ler_faa(path):
    """[(cabecalho, sequencia)] in file order."""
    out, h, buf = [], None, []
    with open(path, errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                if h is not None:
                    out.append((h, "".join(buf)))
                h, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip().replace("*", "").replace(" ", ""))
    if h is not None:
        out.append((h, "".join(buf)))
    return out


def hemes(s):
    return len(re.findall(r"(?=C..C[HK])", s))


def _auto(s, kmin, kmax, step):
    best = (0.0, 0)
    n = len(s)
    for k in range(kmin, min(kmax, n // 2) + 1, step):
        a, b = s[:n - k], s[k:]
        pairs = [(x, y) for x, y in zip(a, b) if x != "X" and y != "X"]
        if len(pairs) < 50:
            continue
        ident = sum(1 for x, y in pairs if x == y) / float(len(pairs))
        if ident > best[0]:
            best = (ident, k)
    return best


def repeticao(s, kmin=40, kmax=200, step=5, sorteios=20):
    """Internal repeat, with the CXXCH motifs masked and a baseline of its
    own.

    The CXXCH motifs are themselves periodic: without masking, any multi-haem
    cytochrome looks repetitive because of them alone. And "chance" depends on
    the protein's length and composition, so instead of a guessed threshold the
    script shuffles the sequence itself and measures the same maximum in it.
    Returns (identity, period, baseline).
    """
    import random as _r
    mascarada = list(s)
    for m in re.finditer(r"(?=C..C[HK])", s):
        for i in range(m.start(), min(m.start() + 5, len(s))):
            mascarada[i] = "X"
    mascarada = "".join(mascarada)
    obs, per = _auto(mascarada, kmin, kmax, step)
    letras = [c for c in mascarada if c != "X"]
    rng = _r.Random(0)
    base = []
    for _ in range(sorteios):
        rng.shuffle(letras)
        it = iter(letras)
        emb = "".join("X" if c == "X" else next(it) for c in mascarada)
        base.append(_auto(emb, kmin, kmax, step)[0])
    return obs, per, (sum(base) / len(base) if base else 0.0)


def espacos(s):
    p = [m.start() for m in re.finditer(r"(?=C..C[HK])", s)]
    return [p[i + 1] - p[i] for i in range(len(p) - 1)]


def cv_esperado(n, L, reps=600, semente=0):
    """The spacing CV if the n motifs fell at random along a length L.
    For random placement the intervals are near-exponential and the CV sits near
    1; a wire arrangement falls far below that."""
    import random as _r
    if n < 4 or L < n + 10:
        return float("nan")
    rr = _r.Random(semente)
    acc = []
    for _ in range(reps):
        pos = sorted(rr.sample(range(L - 5), n))
        g = [pos[i + 1] - pos[i] for i in range(n - 1)]
        m = sum(g) / float(len(g))
        if m <= 0:
            continue
        dp = (sum((x - m) ** 2 for x in g) / (len(g) - 1)) ** 0.5
        acc.append(dp / m)
    return sum(acc) / len(acc) if acc else float("nan")


def cv(v):
    """Coefficient of variation. The MEAN spacing is just length/n_haems, which
    says nothing; what marks a wire arrangement out is its REGULARITY."""
    if len(v) < 3:
        return float("nan")
    m = sum(v) / float(len(v))
    if m <= 0:
        return float("nan")
    dp = (sum((x - m) ** 2 for x in v) / (len(v) - 1)) ** 0.5
    return dp / m


def anotacao():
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
            ip, ik = col("protein", "id"), col("ko")
            idf = col("definition", "ko definition")
            if ip is None:
                continue
            for ln in f:
                c = ln.rstrip("\n").split("\t")
                if len(c) > ip and c[ip].strip():
                    out[c[ip].strip()] = (
                        c[ik].strip() if ik is not None and len(c) > ik else "",
                        c[idf].strip() if idf is not None and len(c) > idf else "")
    return out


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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hemes", type=int, default=10,
                    help="minimum CXXCH for a protein to count as 'large'")
    ap.add_argument("--janela", type=int, default=5, help="genes on each side")
    a, _ = ap.parse_known_args()

    f_mh = os.path.join(DATA_DIR, "15_functional_profile", "multiheme_contigs.tsv")
    if not os.path.exists(f_mh):
        sys.exit("ERROR: could not find %s\n      Run check_synteny.py first."
                 % f_mh)
    mh = list(csv.DictReader(open(f_mh), delimiter="\t"))
    print("multi-haem proteins: %d" % len(mh))
    anot = anotacao()
    protein = proteomas()
    print("annotated proteins: %d | proteomes: %d" % (len(anot), len(protein)))

    # per-genome map: index -> (contig, gene, length, sequence)
    cache = {}
    def mapping(acc):
        if acc not in cache:
            faa = protein.get(acc)
            if not faa:
                cache[acc] = None
            else:
                regs = ler_faa(faa)
                m = {}
                for i, (h, s) in enumerate(regs):
                    contig, _, gene = h.rpartition("_")
                    m[i] = (contig, int(gene) if gene.isdigit() else -1, len(s), s)
                # indice reverso: (contig, gene) -> indice
                rev = {(c, g): i for i, (c, g, _, _) in m.items()}
                cache[acc] = (m, rev)
        return cache[acc]

    grandes = [r for r in mh if int(r["CXXCH"] or 0) >= a.hemes]
    print("cytochromes with >= %d haems: %d\n" % (a.hemes, len(grandes)))

    rows, summary = [], []
    for r in sorted(grandes, key=lambda x: -int(x["CXXCH"])):
        acc = re.match(r"(GC[AF]_\d+\.\d+)", r["protein"]).group(1)
        mm = mapping(acc)
        if not mm:
            continue
        m, rev = mm
        idx = int(r["index"])
        contig, gene = r["contig"], int(r["gene"])
        seq = m.get(idx, (None, None, None, ""))[3]
        ident, per, base = repeticao(seq) if seq else (0.0, 0, 0.0)
        esp = espacos(seq)
        neighbour = []
        for d in range(-a.janela, a.janela + 1):
            j = rev.get((contig, gene + d))
            if j is None or d == 0:
                continue
            c2, g2, L2, _ = m[j]
            ko, df = anot.get("%s__%d" % (acc, j), ("", ""))
            neighbour.append((d, g2, L2, ko, df))
            rows.append({"cytochrome": r["protein"], "genome": r["species"],
                           "hemes_citocromo": r["CXXCH"], "contig": contig,
                           "desloc": d, "gene_vizinho": g2,
                           "tamanho_vizinho": L2, "KO_vizinho": ko,
                           "definicao_vizinho": df})
        mh_genes = {(rr["contig"], int(rr["gene"])) for rr in mh
                    if re.match(r"(GC[AF]_\d+\.\d+)", rr["protein"]).group(1) == acc}
        porinas = [v for v in neighbour if (not v[3]) and 500 <= v[2] <= 900
                   and (contig, v[1]) not in mh_genes]
        nomeadas = [v for v in neighbour if v[3] and re.search(PORIN, v[4], re.I)
                    and not re.search(ASSEMBLY, v[4], re.I)]
        oxi = [v for v in neighbour if v[3] and re.search(OXIDASE, v[4], re.I)]
        deh = [v for v in neighbour if v[3] and re.search(DEHYDROGENASE, v[4], re.I)]
        summary.append((r, ident, per, esp, neighbour, porinas, nomeadas, oxi, deh, base))

    print("=" * 78)
    print("1. INTERNAL REPEAT  (CXXCH masked; baseline = the protein's own "
          "sequencia embaralhada)")
    print("   (the MEAN spacing is just length/n_haems and says nothing; what "
          "distingue um\n    arranjo de fio e a regularidade, o CV)")
    print("%-22s %-9s %5s %7s %7s %6s %6s %7s"
          % ("genome", "protein", "hemes", "ident%", "base%", "espaco", "CV",
             "CV acaso"))
    for r, ident, per, esp, neighbour, po, no, ox, de, base in summary:
        med = sorted(esp)[len(esp) // 2] if esp else 0
        stamp = ""
        if base > 0 and ident > max(2.0 * base, base + 0.08):
            stamp = "  <-- repetitiva"
        c = cv(esp)
        ce = cv_esperado(int(r["CXXCH"]), int(r["length"]))
        if c == c and ce == ce and c < 0.6 * ce:
            stamp += "  <-- regular"
        print("%-22s %-9s %5s %6.1f%% %6.1f%% %5d aa %5.2f %6.2f%s"
              % (r["species"][:22], r["protein"].split("__")[1], r["CXXCH"],
                 100 * ident, 100 * base, med, c, ce, stamp))
    n_reg = sum(1 for r, i_, p_, e_, v_, po, no, ox, de, b_ in summary
                if (cv(e_) == cv(e_)) and
                (cv_esperado(int(r["CXXCH"]), int(r["length"])) ==
                 cv_esperado(int(r["CXXCH"]), int(r["length"]))) and
                cv(e_) < 0.6 * cv_esperado(int(r["CXXCH"]), int(r["length"])))
    print("\n   %d of %d with spacing far more regular than chance."
          % (n_reg, len(summary)))

    # ------------------------------------------------------------------
    # CONTROL: is "no KO and 500-900 aa" common in these genomes? Without comparing
    # against the background rate, finding a candidate beside a cytochrome says
    # nothing - it is only how frequent those proteins are genome-wide.
    import random as _rnd
    # the cytochromes themselves are large and KO-less: unless they are excluded, a
    # a multi-haem cluster would count itself as a porin and invent
    # enriquecimento do nada
    mh_idx = {(re.match(r"(GC[AF]_\d+\.\d+)", r["protein"]).group(1),
               int(r["index"])) for r in mh}

    def e_candidata(acc, j, L):
        if (acc, j) in mh_idx:
            return False
        return (not anot.get("%s__%d" % (acc, j), ("", ""))[0]) and 500 <= L <= 900

    fundo_n = fundo_tot = 0
    janelas_nulas = []
    rnd = _rnd.Random(0)
    genomas_usados = sorted({re.match(r"(GC[AF]_\d+\.\d+)", r["protein"]).group(1)
                             for r in grandes})
    for acc in genomas_usados:
        mm = mapping(acc)
        if not mm:
            continue
        m, rev = mm
        for j, (c, g, L, _) in m.items():
            fundo_tot += 1
            fundo_n += e_candidata(acc, j, L)
    taxa = fundo_n / float(max(1, fundo_tot))

    # The cytochromes sit in clusters (2604, 2605, 2607, 2608 in JACKCN01), and
    # janelas vizinhas contam the same gene varias vezes. Um nulo de centros
    # independent draws would not reproduce that and would inflate the observed. So the null
    # slide the WHOLE SET of positions of each contig by one offset
    # drawn at random, preserving the spacing between them.
    targets = {}
    for r in grandes:
        acc = re.match(r"(GC[AF]_\d+\.\d+)", r["protein"]).group(1)
        targets.setdefault((acc, r["contig"]), []).append(int(r["gene"]))

    def conta(posicoes):
        vistos, n = set(), 0
        for (acc, contig), gs in posicoes.items():
            mm = mapping(acc)
            if not mm:
                continue
            m, rev = mm
            for g in gs:
                for d in range(-a.janela, a.janela + 1):
                    if d == 0:
                        continue
                    j = rev.get((contig, g + d))
                    if j is not None and e_candidata(acc, j, m[j][2]):
                        n += 1
                        vistos.add((acc, j))
        return n, len(vistos)

    for _ in range(1000):
        desl = {}
        for (acc, contig), gs in targets.items():
            mm = mapping(acc)
            if not mm:
                continue
            genes = sorted(g for (c, g) in mm[1] if c == contig)
            if not genes:
                continue
            off = rnd.randrange(len(genes))
            lo, n_g = genes[0], len(genes)
            desl[(acc, contig)] = [lo + ((g - lo + off) % n_g) for g in gs]
        janelas_nulas.append(conta(desl)[0])
    obs_cand, obs_distintas = conta(targets)
    esperado = sum(janelas_nulas) / float(len(janelas_nulas))
    maiores = sum(1 for v in janelas_nulas if v >= obs_cand)
    pval = (1 + maiores) / float(len(janelas_nulas) + 1)

    print("\n" + "=" * 78)
    print("2. A NEIGHBOURING PORIN  (candidate = no KO, 500-900 aa, within %d genes)"
          % a.janela)
    # Paired control: large KO-less proteins that are not multi-haem
    # show the same enrichment? If they do, the signal is "a large gene with no
    # annotation lives near a large gene with no annotation", not porin-cytochrome.
    mh_pos = {(re.match(r"(GC[AF]_\d+\.\d+)", r["protein"]).group(1),
               r["contig"], int(r["gene"])) for r in mh}
    pareado = []
    for _ in range(300):
        pos = {}
        for (acc, contig), gs in targets.items():
            mm = mapping(acc)
            if not mm:
                continue
            m, rev = mm
            pool = [g for (c, g) in rev if c == contig
                    and (acc, contig, g) not in mh_pos
                    and m[rev[(c, g)]][2] >= 500]
            if len(pool) < len(gs):
                continue
            pos[(acc, contig)] = rnd.sample(pool, len(gs))
        if pos:
            pareado.append(conta(pos)[0])
    med_par = sum(pareado) / float(len(pareado)) if pareado else float("nan")

    print("\nCONTROL before looking at the list:")
    print("   KO-less proteins of 500-900 aa, across the 11 genomes: %d of %d (%.1f%%)"
          % (fundo_n, fundo_tot, 100 * taxa))
    print("   candidates observed beside the cytochromes: %d" % obs_cand)
    print("   expected in random windows of the same size: %.1f" % esperado)
    print("   enriquecimento: %.2fx   p = %s"
          % (obs_cand / esperado if esperado else float("nan"),
             ("< %.3f" % (1.0 / 1001)) if pval <= 1.0 / 1001 else "%.3f" % pval))
    if pareado:
        maiores_p = sum(1 for v in pareado if v >= obs_cand)
        p_par = (1 + maiores_p) / float(len(pareado) + 1)
        print("   distinct genes (repeats not counted): %d" % obs_distintas)
        print("   PAIRED CONTROL - large KO-less proteins that are not "
              "multi-heme:")
        print("      esperadas: %.1f   enriquecimento: %.2fx   p = %.3f"
              % (med_par, obs_cand / med_par if med_par else float("nan"), p_par))
        if p_par > 0.05:
            print("      -> the same signal appears in any large KO-less gene.")
            print("         is not porin-cytochrome: it is a cluster of genes "
                  "large and unannotated.")
    if pval > 0.05:
        print("   -> there is no enrichment. The candidates below are the background")
        print("      the genome background, not evidence of a porin-cytochrome module.")
    else:
        print("   -> there is real enrichment; the list below is worth looking at.")
    achou = 0
    for r, _, _, _, neighbour, porinas, nomeadas, _, _, _ in summary:
        if not (porinas or nomeadas):
            continue
        achou += 1
        print("\n%s  %s (%s hemes)"
              % (r["species"][:30], r["protein"].split("__")[1], r["CXXCH"]))
        for d, g, L, ko, df in nomeadas:
            print("   %+d  gene %-6d %4d aa  %s | %s" % (d, g, L, ko, df[:46]))
        for d, g, L, ko, df in porinas:
            print("   %+d  gene %-6d %4d aa  no KO  <-- porin candidate"
                  % (d, g, L))
    if not achou:
        print("no candidate: the evidence for a porin-cytochrome module is not here.")

    print("\n" + "=" * 78)
    print("3. WHO IT LIVES WITH")
    n_oxi = sum(1 for x in summary if x[7])
    n_deh = sum(1 for x in summary if x[8])
    n_ox_gen = sum(1 for acc in genomas_usados for j, (c, g, L, _) in
                   (mapping(acc)[0].items() if mapping(acc) else [])
                   if re.search(OXIDASE, anot.get("%s__%d" % (acc, j), ("", ""))[1],
                                re.I))
    print("large cytochromes with an oxidase within %d genes:    %d of %d"
          % (a.janela, n_oxi, len(summary)))
    print("   (across the 11 genomes there are %d oxidase genes in total, so in %d "
          "posicoes\n    de vizinhanca esperam-se ~%.1f by chance: 0 observado "
          "has little power)"
          % (n_ox_gen, sum(len(x[4]) for x in summary),
             sum(len(x[4]) for x in summary) * n_ox_gen /
             float(max(1, fundo_tot))))
    print("large cytochromes with a dehydrogenase/reductase nearby: %d of %d"
          % (n_deh, len(summary)))
    # neighbours that are themselves multi-haem were already described in panel b
    # da figura: conta-los aqui seria redescobrir os proprios agrupamentos
    mh_ids = {(re.match(r"(GC[AF]_\d+\.\d+)", r["protein"]).group(1),
               r["contig"], int(r["gene"])) for r in mh}
    kos, kos_novo = {}, {}
    for x in summary:
        acc = re.match(r"(GC[AF]_\d+\.\d+)", x[0]["protein"]).group(1)
        for d, g, L, ko, df in x[4]:
            if not ko:
                continue
            kos[(ko, df[:50])] = kos.get((ko, df[:50]), 0) + 1
            if (acc, x[0]["contig"], g) not in mh_ids:
                kos_novo[(ko, df[:50])] = kos_novo.get((ko, df[:50]), 0) + 1
    print("\nMost common neighbouring KOs (all | leaving out those that are already "
          "multi-heme):")
    for (ko, df), n in sorted(kos.items(), key=lambda x: -x[1])[:15]:
        print("   %-8s %-50s %3d | %3d" % (ko, df, n, kos_novo.get((ko, df), 0)))
    semko = sum(1 for x in summary for v in x[4] if not v[3])
    tot = sum(len(x[4]) for x in summary)
    print("\nneighbours with no annotation: %d of %d (%.0f%%)"
          % (semko, tot, 100.0 * semko / max(1, tot)))

    if rows:
        with open(OUT_DIR, "w", newline="") as f:
            w = csv.DictWriter(f, delimiter="\t", fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print("\nwritten: %s (%d rows)" % (OUT_DIR, len(rows)))
    print("=== TERMINADO: vizinhanca_multiheme.py ===")


if __name__ == "__main__":
    main()
