#!/usr/bin/env python3
"""Count the families of the TonB-dependent system across the 22 proteomes and
both phyla, by COPY NUMBER rather than by presence.

Why: ko_presence.tsv is binary, and there is no per-protein annotation for
Delongbacteria. The manuscript's sentence that TonB "is shared with the sister
phylum and is not enriched" tested presence and gene neighbourhood; abundance
was never tested. Xiabingiota carries 101 receptors across 11 genomes (median 9
per genome). If the sister carries one or two, that sentence turns from a
dismissal into a result.

Built-in control: SusD. A TBDT paired with SusD is polysaccharide uptake, not
iron-complex uptake. If the expansion is SusC/SusD, it supports nothing about
haem, and it is better to find that out here than in review.

What it does:
  1. reads the 22 genomes and their accessions from ko_presence.tsv
     (the sp<digits> suffix)
  2. separates the phyla by the species column of annotation_CAIWAD01.tsv
  3. finds the matching .faa proteomes
  4. extracts the target Pfam profiles straight from Pfam-A.hmm, with no index
     needed
  5. runs one hmmsearch against the 22 concatenated proteomes
  6. compares copies per genome between the phyla

Usage
  python3 scripts/tonb_copy_number.py --data-dir DIR
"""

import csv
import gzip
import os
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

RE_SP = re.compile(r"\bsp(\d{6,})\b")

CANDIDATES = [Path(_DATA)] if _DATA else []

# ----------------------------------------------------------------------
# Target profiles. The accession list comes from memory, so the script
# ALSO selects by description and prints the NAME and DESC of everything extracted.
# If an accession is wrong, it shows up in the check.
# ----------------------------------------------------------------------

ACCESSIONS = {
    "PF00593": "receptor TonB-dependente (barril)",
    "PF07715": "receptor TonB-dependente (plug)",
    "PF03544": "TonB, dominio C-terminal",
    "PF01618": "ExbB / MotA",
    "PF02472": "ExbD",
    "PF07980": "SusD (controle: polissacarideo)",
    "PF12741": "SusD-like (controle: polissacarideo)",
    "PF12771": "SusD-like (controle: polissacarideo)",
    "PF14322": "SusD-like (controle: polissacarideo)",
}

TARGET_DESCRIPTION = re.compile(
    r"(TonB[- ]dependent|TonB-dep|plug domain|"
    r"\bExbB\b|\bExbD\b|\bMotA\b|\bTonB\b|SusD|RagB)",
    re.I,
)

# families that match the description but are not TonB-dependent transport.
# They stay in the table, flagged, and out of every claim.
NOISE = {
    "PF13677": "MotB_plug: flagellar motor, not transport",
    "PF09114": "MotA de bacteriofago T4, homonimo",
    "PF09158": "MotA de bacteriofago T4, homonimo",
    "PF10559": "plug do Sec61, homonimo",
    "PF21188": "plug da helicase BRR2, homonimo",
    "PF24329": "plug de teneurina, homonimo",
    "PF24557": "plug de DExH14, homonimo",
    "PF32500": "dominio Ig de SUSD1 humana, homonimo",
    "PF31563": "ExbB/TolQ arqueano",
    "PF07423": "RagB C-terminal",
}

RECEPTOR_GROUP = {"PF00593", "PF07715"}
MOTOR_GROUP = {"PF03544", "PF01618", "PF02472"}
SUSD_GROUP = {"PF07980", "PF12741", "PF12771", "PF14322"}


def find_root():
    if len(sys.argv) > 1:
        p = Path(sys.argv[1]).expanduser()
        if p.is_dir():
            return p
        sys.exit(f"Path does not exist: {p}")
    if Path.cwd().name == "filos_sem_nome":
        return Path.cwd()
    for c in CANDIDATES:
        if c.is_dir():
            return c
    for d in Path("/media").glob("*/*/filos_sem_nome"):
        if d.is_dir():
            return d
    return None


def open_maybe_gzip(p):
    if str(p).endswith(".gz"):
        return gzip.open(p, "rt", encoding="utf-8", errors="replace")
    return open(p, encoding="utf-8", errors="replace")


def find(root, name):
    for p in root.rglob(name):
        if p.is_file():
            return p
    return None


# ----------------------------------------------------------------------
# 1 and 2: genomes, accessions, phyla
# ----------------------------------------------------------------------


def ler_genomas(root):
    kp = find(root, "ko_presence.tsv")
    if not kp:
        sys.exit("Could not find ko_presence.tsv under " + str(root))
    with open_maybe_gzip(kp) as fh:
        header = fh.readline().rstrip("\n").split("\t")
    # the per-phylum summary columns carry no sp<digits> suffix
    genomes = {}
    for col in header[2:]:
        m = RE_SP.search(col)
        if m:
            genomes[col.strip()] = "GCA_" + m.group(1)
    print(f"ko_presence: {kp}")
    print(f"  genome columns with an accession: {len(genomes)}")
    if len(genomes) != 22:
        print(f"  NOTE: expected 22, found {len(genomes)}")

    anot = find(root, "annotation_CAIWAD01.tsv")
    if not anot:
        sys.exit("Could not find annotation_CAIWAD01.tsv")
    rotulos_x = set()
    with open_maybe_gzip(anot) as fh:
        leitor = csv.DictReader(fh, delimiter="\t")
        low = {c.strip().lower(): c for c in (leitor.fieldnames or [])}
        c_sp = low.get("species")
        if not c_sp:
            sys.exit("annotation_CAIWAD01.tsv has no species column")
        for line in leitor:
            v = (line.get(c_sp) or "").strip()
            if v:
                rotulos_x.add(v)
    print(f"annotation: {anot}")
    print(f"  distinct species labels (Xiabingiota): {len(rotulos_x)}")

    phylum = {}
    for rot, acc in genomes.items():
        phylum[acc] = "Xiabingiota" if rot in rotulos_x else "Delongbacteria"
    nx = sum(1 for v in phylum.values() if v == "Xiabingiota")
    nd = len(phylum) - nx
    print(f"  Xiabingiota {nx}, Delongbacteria {nd}")
    if nx != 11 or nd != 11:
        print("  NOTE: expected 11 and 11. Check before carrying on.")
    return genomes, phylum


# ----------------------------------------------------------------------
# 3: proteomas
# ----------------------------------------------------------------------


def find_proteomes(root, acessos):
    """Look for a .faa / .fasta whose name holds the accession."""
    extensoes = (".faa", ".faa.gz", ".fasta", ".fa", ".fasta.gz", ".fa.gz")
    all_items = [p for p in root.rglob("*")
             if p.is_file() and str(p).lower().endswith(extensoes)]
    mapping = {}
    for acc in acessos:
        digitos = acc.split("_")[1]
        cands = [p for p in all_items if digitos in p.name]
        if cands:
            # prefer the shortest name (avoids *_cds, *_trimmed and the like)
            mapping[acc] = sorted(cands, key=lambda q: (len(q.name), str(q)))[0]
    print(f"\nproteomas: {len(mapping)}/{len(acessos)} encontrados "
          f"(de {len(all_items)} sequence files under the root)")
    faltando = [a for a in acessos if a not in mapping]
    if faltando:
        print("  NO PROTEOME: " + ", ".join(sorted(faltando)))
    return mapping


def parece_nucleotideo(p, limit=0.9):
    """Le a primeira sequencia e ve se e quase so ACGTUN."""
    seq, vendo = [], False
    with open_maybe_gzip(p) as fh:
        for line in fh:
            if line.startswith(">"):
                if vendo:
                    break
                vendo = True
                continue
            if vendo:
                seq.append(line.strip())
                if sum(len(s) for s in seq) > 300:
                    break
    s = "".join(seq).upper()
    if len(s) < 30:
        return False
    return sum(c in "ACGTUN" for c in s) / len(s) >= limit


def concatenar(mapping, destino):
    n, suspeitos = 0, []
    with open(destino, "w", encoding="utf-8") as out_dir:
        for acc, p in sorted(mapping.items()):
            if parece_nucleotideo(p):
                suspeitos.append((acc, p))
                continue
            with open_maybe_gzip(p) as fh:
                for line in fh:
                    if line.startswith(">"):
                        n += 1
                        out_dir.write(f">{acc}|{line[1:].strip().split()[0]}\n")
                    else:
                        out_dir.write(line)
    if suspeitos:
        print("\n  SKIPPED for looking like nucleotide rather than protein:")
        for acc, p in suspeitos:
            print(f"    {acc}  {p}")
        print("  If the right proteome has another name, say what the pattern is.")
        for acc, _ in suspeitos:
            mapping.pop(acc, None)
    return n


# ----------------------------------------------------------------------
# 4: extract profiles from Pfam-A.hmm with no index
# ----------------------------------------------------------------------


def find_pfam():
    for base in (Path.home() / "db" / "pfam", Path.home() / "db",
                 Path.home() / "pfam", Path("/opt"), Path("/usr/local/share")):
        if not base.is_dir():
            continue
        for p in base.rglob("Pfam-A.hmm"):
            if p.is_file():
                return p
    return None


def extrair_perfis(pfam, destino):
    """
    Scan Pfam-A.hmm once, keeping the models whose ACC is in the list or whose
    DESC matches the pattern. Returns [(acc, name, desc)].
    """
    found = []
    buf, acc, name, desc = [], None, None, None
    escritos = 0
    with open(destino, "w", encoding="utf-8") as out_dir:
        with open(pfam, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                buf.append(line)
                if line.startswith("ACC "):
                    acc = line.split()[1].split(".")[0]
                elif line.startswith("NAME "):
                    name = line.split(None, 1)[1].strip()
                elif line.startswith("DESC "):
                    desc = line.split(None, 1)[1].strip()
                elif line.startswith("//"):
                    quer = (acc in ACCESSIONS) or (desc and TARGET_DESCRIPTION.search(desc))
                    if quer:
                        out_dir.writelines(buf)
                        found.append((acc, name, desc or ""))
                        escritos += 1
                    buf, acc, name, desc = [], None, None, None
    return found, escritos


# ----------------------------------------------------------------------
# 5: hmmsearch
# ----------------------------------------------------------------------


def rodar_hmmsearch(hmms, iter_fasta, tbl, cpus):
    exe = shutil.which("hmmsearch")
    if not exe:
        sys.exit("hmmsearch is not no PATH.")
    for extra in (["--cut_ga"], ["-E", "1e-5"]):
        cmd = [exe, *extra, "--noali", "--cpu", str(cpus),
               "--tblout", str(tbl), str(hmms), str(iter_fasta)]
        # do not print the assembled command line: if the output is pasted back
        # into the terminal by accident, the shell tries to run it.
        print(f"  trying cutoff {extra[0]}, {cpus} CPUs")
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode == 0:
            return extra
        print(f"    failed ({extra[0]}): {r.stderr.strip()[:200]}")
    sys.exit("hmmsearch failed on both attempts.")


def contar_proteinas(mapping):
    """Number of sequences in each proteome, for normalisation."""
    size = {}
    for acc, p in mapping.items():
        n = 0
        with open_maybe_gzip(p) as fh:
            for line in fh:
                if line.startswith(">"):
                    n += 1
        size[acc] = n
    return size


def mann_whitney(a, b):
    """
    Two-sided U. Uses scipy where available; otherwise a normal approximation
    with tie and continuity corrections. Returns (U, p, method).
    """
    try:
        from scipy.stats import mannwhitneyu
        r = mannwhitneyu(a, b, alternative="two-sided")
        return r.statistic, r.pvalue, "scipy exato/assintotico"
    except Exception:
        pass
    import math
    n1, n2 = len(a), len(b)
    all_items = sorted([(v, 0) for v in a] + [(v, 1) for v in b])
    postos, i = {}, 0
    values = [v for v, _ in all_items]
    soma1 = 0.0
    empates = defaultdict(int)
    while i < len(values):
        j = i
        while j + 1 < len(values) and values[j + 1] == values[i]:
            j += 1
        posto = (i + j) / 2 + 1
        empates[values[i]] = j - i + 1
        for k in range(i, j + 1):
            if all_items[k][1] == 0:
                soma1 += posto
        i = j + 1
    u1 = soma1 - n1 * (n1 + 1) / 2
    u = min(u1, n1 * n2 - u1)
    mu = n1 * n2 / 2
    n = n1 + n2
    corr = sum(t ** 3 - t for t in empates.values())
    sd = math.sqrt(n1 * n2 / 12 * ((n + 1) - corr / (n * (n - 1))))
    if sd == 0:
        return u, 1.0, "aproximacao normal"
    z = (abs(u - mu) - 0.5) / sd
    p = 2 * (1 - 0.5 * (1 + math.erf(z / math.sqrt(2))))
    return u, max(min(p, 1.0), 0.0), "aproximacao normal"


def ler_tblout(tbl, acc_por_nome):
    """
    tblout: col 0 = target protein, col 2 = query name (the model's NAME),
    col 3 = query accession. Counts distinct proteins per (genome, family).
    """
    hits = defaultdict(set)   # (genome, pfam_acc) -> {protein}
    with open(tbl, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            campos = line.split()
            if len(campos) < 4:
                continue
            target, qnome, qacc = campos[0], campos[2], campos[3]
            acc = qacc.split(".")[0] if qacc.startswith("PF") else acc_por_nome.get(qnome, qnome)
            if "|" not in target:
                continue
            genome = target.split("|", 1)[0]
            hits[(genome, acc)].add(target)
    return hits


# ----------------------------------------------------------------------


def main():
    root = find_root()
    if root is None:
        sys.exit("data directory not found. Pass its path on the command line.")
    print(f"raiz: {root}\n")

    genomes, phylum = ler_genomas(root)
    mapping = find_proteomes(root, set(phylum))
    if len(mapping) < 4:
        sys.exit("\nToo few proteomes. Say where the .faa files are.")

    pfam = find_pfam()
    if not pfam:
        sys.exit("Could not find Pfam-A.hmm. Expected it in ~/db/pfam/.")
    print(f"\nPfam: {pfam}")

    tmp = Path(tempfile.mkdtemp(prefix="tonb_"))
    try:
        iter_fasta = tmp / "all.faa"
        n_prot = concatenar(mapping, iter_fasta)
        print(f"concatenated proteins: {n_prot}")

        hmms = tmp / "target.hmm"
        print("extracting Pfam profiles (one pass, may take about a minute)...")
        found, n = extrair_perfis(pfam, hmms)
        print(f"profiles extracted: {n}")
        print("\nCHECK THE PROFILES BEFORE BELIEVING THE REST")
        print("-" * 74)
        for acc, name, desc in sorted(found):
            label = ACCESSIONS.get(acc, "(matched by description)")
            print(f"  {acc}  {name:<22} {desc[:44]}")
            print(f"          -> {label}")
        print("-" * 74)
        missing = [a for a in ACCESSIONS if a not in {x[0] for x in found}]
        if missing:
            print("ACCESSIONS THAT DO NOT EXIST IN THIS PFAM: " + ", ".join(missing))
            print("(most likely a wrong accession here; see whether the description")
            print(" equivalent appeared in the list above)")

        acc_por_nome = {name: acc for acc, name, _ in found}
        tbl = tmp / "hits.tbl"
        print("\nrodando hmmsearch...")
        modo = rodar_hmmsearch(hmms, iter_fasta, tbl, cpus=os.cpu_count() or 2)
        print(f"  cutoff used: {' '.join(modo)}")
        hits = ler_tblout(tbl, acc_por_nome)

        # ---------------- relatorio ----------------
        size = contar_proteinas(mapping)
        accs = sorted({a for _, a in hits} | set(ACCESSIONS))
        por_filo = defaultdict(list)
        for acc_g, f in phylum.items():
            if acc_g in mapping:
                por_filo[f].append(acc_g)

        def label(acc):
            return ACCESSIONS.get(acc, NOISE.get(acc, ""))

        def vetor(f, acc):
            """Copies per genome, in the order of the phylum's genomes."""
            return [len(hits.get((g, acc), ())) for g in sorted(por_filo[f])]

        def vetor_tbdt(f):
            """UNION of proteins with a plug or a barrel: the receptor count."""
            out = []
            for g in sorted(por_filo[f]):
                uniao = set()
                for a in RECEPTOR_GROUP:
                    uniao |= hits.get((g, a), set())
                out.append(len(uniao))
            return out

        def por_mil(f, vals):
            gs = sorted(por_filo[f])
            return [1000 * v / size[g] if size.get(g) else 0.0
                    for v, g in zip(vals, gs)]

        def linha_resumo(vals):
            return (f"{sum(1 for v in vals if v):2d}/{len(vals)} genomes | "
                    f"{sum(vals):4d} proteins | median {statistics.median(vals):.0f}"
                    f", faixa {min(vals)}-{max(vals)}")

        print(f"\n{'=' * 74}\nPROTEOME SIZES (the basis of the normalisation)\n{'=' * 74}")
        for f in ("Xiabingiota", "Delongbacteria"):
            vals = [size[g] for g in sorted(por_filo[f])]
            print(f"  {f:<15} mediana {statistics.median(vals):.0f} proteins, "
                  f"faixa {min(vals)}-{max(vals)}")

        for f in ("Xiabingiota", "Delongbacteria"):
            print(f"\n{'=' * 74}\n{f}: {len(por_filo[f])} genomes\n{'=' * 74}")
            u = vetor_tbdt(f)
            print(f"  TBDT RECEPTORS (distinct proteins, plug OR barrel)")
            print(f"    {linha_resumo(u)}")
            print(f"    per 1000 proteins: median {statistics.median(por_mil(f, u)):.2f}")
            print()
            for acc in accs:
                vals = vetor(f, acc)
                if not sum(vals):
                    continue
                stamp = "  [NOISE, outside the argument]" if acc in NOISE else ""
                print(f"  {acc}  {linha_resumo(vals)}   {label(acc)}{stamp}")

        print(f"\n{'=' * 74}\nCONTRAST, NORMALISED BY PROTEOME SIZE\n{'=' * 74}")
        print("Xiabingiota has the larger proteome, so the raw ratio inflates.")
        print("The column that counts is copies per 1000 proteins.\n")

        def compare(name, vx, vd, ruido=False):
            bx, bd = statistics.median(vx), statistics.median(vd)
            mx = statistics.median(por_mil("Xiabingiota", vx))
            md = statistics.median(por_mil("Delongbacteria", vd))
            rb = (bx / bd) if bd else float("inf")
            rn = (mx / md) if md else float("inf")
            u, pv, met = mann_whitney(por_mil("Xiabingiota", vx),
                                      por_mil("Delongbacteria", vd))
            fb = "inf" if rb == float("inf") else f"{rb:.1f}x"
            fn = "inf" if rn == float("inf") else f"{rn:.1f}x"
            tag = "  [RUIDO]" if ruido else ""
            print(f"  {name}{tag}")
            print(f"    bruto     Xiab med {bx:.0f}  Delong med {bd:.0f}   {fb}")
            print(f"    per 1000  Xiab {mx:.2f}      Delong {md:.2f}       {fn}")
            print(f"    Mann-Whitney U = {u:.0f}, p = {pv:.4g}  ({met})")

        compare("TBDT RECEPTORS (distinct proteins)",
                 vetor_tbdt("Xiabingiota"), vetor_tbdt("Delongbacteria"))
        for acc in accs:
            vx, vd = vetor("Xiabingiota", acc), vetor("Delongbacteria", acc)
            if not (sum(vx) or sum(vd)):
                continue
            compare(f"{acc}  {label(acc)}", vx, vd, ruido=acc in NOISE)

        n_rec_x = sum(vetor_tbdt("Xiabingiota"))
        n_sus_x = sum(sum(vetor("Xiabingiota", a)) for a in SUSD_GROUP)
        print(f"\nCONTROLE SusD")
        print(f"  receptores TBDT unicos em Xiabingiota: {n_rec_x}")
        print(f"  SusD-like em Xiabingiota:              {n_sus_x}")
        if n_sus_x >= 0.5 * max(n_rec_x, 1):
            print("  -> many SusD: the expansion is polysaccharide uptake")
            print("     (SusC/SusD pairs) and supports NOTHING about haem.")
        else:
            print("  -> the expansion is not explained by SusC/SusD pairs.")
            print("     Remember the phylum is not Bacteroidetes, so low SusD")
            print("     was expected from the phylogenetic position: that rules out")
            print("     an objection, but it was not a dispute.")

        out_dir = root / "supplementary"
        out_dir.mkdir(exist_ok=True)
        outside = out_dir / "tonb_copy_number.tsv"
        with open(outside, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["Phylum", "Genome", "Proteome_size", "Feature",
                        "Label", "Proteins", "Per_1000_proteins"])
            for f in ("Xiabingiota", "Delongbacteria"):
                gs = sorted(por_filo[f])
                u = vetor_tbdt(f)
                for g, v in zip(gs, u):
                    pm = 1000 * v / size[g] if size.get(g) else 0
                    w.writerow([f, g, size.get(g, ""), "TBDT_unique_proteins",
                                "receptor TonB-dependente (plug OU barril)",
                                v, f"{pm:.3f}"])
                for acc in accs:
                    for g, v in zip(gs, vetor(f, acc)):
                        if v:
                            pm = 1000 * v / size[g] if size.get(g) else 0
                            w.writerow([f, g, size.get(g, ""), acc, label(acc),
                                        v, f"{pm:.3f}"])
        print(f"\nescrito: {outside}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    print("\n" + "=" * 74 + "\nTERMINOU.\n" + "=" * 74)


if __name__ == "__main__":
    main()
