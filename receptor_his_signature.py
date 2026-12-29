#!/usr/bin/env python3
"""Search the TonB-dependent receptors of both phyla for the histidine signature
of a haem receptor.

The idea
--------
Two independent haem-receptor structures coordinate the haem iron with the same
pair of histidines, in the same two places:

  HasR (Serratia marcescens)   His189 at the plug's C apex, His603 in loop L7
                               Krieg et al. 2009, 10.1073/pnas.0809406106
  ShuA (Shigella dysenteriae)  His86 at the plug apex, His420 in loop L7
                               Cobessi et al. 2009, 10.1002/prot.22539

A TBDT's substrate specificity cannot be read off the sequence: the barrel and
the plug are the same for siderophore, B12 or haem. But a residue that
coordinates iron is a point trait, and it survives where global similarity has
gone.

The published numbering is that of the mature protein
-----------------------------------------------------
In the UniProt sequences the residues are offset. The offset was recovered
without guessing: in each protein there is EXACTLY ONE pair of histidines at
the published spacing.

  ShuA  P72412 (660 aa)  spacing 420-86 = 334  ->  His114 and His448 (+28)
  HasR  Q79AD2 (899 aa)  spacing 603-189 = 414 ->  His223 and His637 (+34)

The script redoes that verification on every run and stops if it fails.

The anchor is loop L7, not the plug
-----------------------------------
In a pairwise alignment of the two sequences, ShuA His448 and HasR His637 (the
L7 histidines) fall in the same column; the plug ones do not. That is why the
alignment is a multiple one with MAFFT rather than hmmalign against the plug
model: L7 is an insertion relative to the Pfam model and would fall into an
insert state, with no consistent column.

What this does NOT prove
------------------------
A histidine in the anchor column does not make a receptor a haem transporter.
It is an enrichment to check, not an assignment of substrate. The contrast with
Delongbacteria, which makes its own haem and has no need to import any, is what
gives the number meaning.

Usage
  python3 scripts/receptor_his_signature.py --data-dir DIR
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
import urllib.request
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

PLUG, BARRIL = "PF07715", "PF00593"

# UniProt accession, published positions (mature protein), spacing
SEEDS = {
    "ShuA_Shigella": {"acc": "P72412", "plug_pub": 86, "l7_pub": 420},
    "HasR_Serratia": {"acc": "Q79AD2", "plug_pub": 189, "l7_pub": 603},
}

CANDIDATES = [Path(_DATA)] if _DATA else []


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


def exe_ou_morre(name):
    e = shutil.which(name)
    if not e:
        sys.exit(f"{name} is not no PATH.")
    return e


def read_fasta(p):
    name, buf = None, []
    with open_maybe_gzip(p) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:].strip().split()[0], []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf)


# ----------------------------------------------------------------------


def ler_genomas(root):
    kp = find(root, "ko_presence.tsv")
    if not kp:
        sys.exit("Could not find ko_presence.tsv")
    with open_maybe_gzip(kp) as fh:
        header = fh.readline().rstrip("\n").split("\t")
    genomes = {}
    for col in header[2:]:
        m = RE_SP.search(col)
        if m:
            genomes[col.strip()] = "GCA_" + m.group(1)

    anot = find(root, "annotation_CAIWAD01.tsv")
    if not anot:
        sys.exit("Could not find annotation_CAIWAD01.tsv")
    rot_x = set()
    with open_maybe_gzip(anot) as fh:
        leitor = csv.DictReader(fh, delimiter="\t")
        low = {c.strip().lower(): c for c in (leitor.fieldnames or [])}
        for line in leitor:
            v = (line.get(low.get("species")) or "").strip()
            if v:
                rot_x.add(v)
    phylum = {acc: ("Xiabingiota" if rot in rot_x else "Delongbacteria")
            for rot, acc in genomes.items()}
    nx = sum(1 for v in phylum.values() if v == "Xiabingiota")
    print(f"genomes: {len(phylum)}  (Xiabingiota {nx}, Delongbacteria {len(phylum)-nx})")
    if nx != 11 or len(phylum) - nx != 11:
        print("  NOTE: esperava 11 e 11.")
    return phylum


def find_proteomes(root, acessos):
    ext = (".faa", ".faa.gz", ".fasta", ".fa", ".fasta.gz", ".fa.gz")
    all_items = [p for p in root.rglob("*")
             if p.is_file() and str(p).lower().endswith(ext)]
    mapping = {}
    for acc in acessos:
        dig = acc.split("_")[1]
        cands = [p for p in all_items if dig in p.name]
        if cands:
            mapping[acc] = sorted(cands, key=lambda q: (len(q.name), str(q)))[0]
    print(f"proteomas: {len(mapping)}/{len(acessos)}")
    return mapping


def find_pfam():
    for base in (Path.home() / "db" / "pfam", Path.home() / "db",
                 Path.home() / "pfam", Path("/opt"), Path("/usr/local/share")):
        if base.is_dir():
            for p in base.rglob("Pfam-A.hmm"):
                if p.is_file():
                    return p
    return None


def extrair(pfam, accs, destino):
    found, buf, acc, name = {}, [], None, None
    with open(destino, "w", encoding="utf-8") as out_dir:
        with open(pfam, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                buf.append(line)
                if line.startswith("ACC "):
                    acc = line.split()[1].split(".")[0]
                elif line.startswith("NAME "):
                    name = line.split(None, 1)[1].strip()
                elif line.startswith("//"):
                    if acc in accs:
                        out_dir.writelines(buf)
                        found[acc] = name
                    buf, acc, name = [], None, None
    return found


# ----------------------------------------------------------------------
# seeds e ancoragem
# ----------------------------------------------------------------------


def fetch_seed(name, info, folder):
    """UniProt, or a local .fasta of the same name if the network is closed."""
    local = None
    for candidates in (folder / f"{name}.fasta", Path.cwd() / f"{name}.fasta",
                 Path(__file__).parent / f"{name}.fasta"):
        if candidates.is_file():
            local = candidates
            break
    if local:
        seq = "".join(s for _, s in read_fasta(local))
        print(f"  {name}: local file {local} ({len(seq)} aa)")
        return seq
    url = f"https://rest.uniprot.org/uniprotkb/{info['acc']}.fasta"
    try:
        with urllib.request.urlopen(url, timeout=30) as r:
            text = r.read().decode()
    except Exception as e:
        print(f"  {name} ({info['acc']}): DID NOT DOWNLOAD - {e}")
        return None
    seq = "".join(l.strip() for l in text.splitlines() if not l.startswith(">"))
    print(f"  {name} ({info['acc']}): {len(seq)} aa, do UniProt")
    return seq


def anchor(name, seq, info):
    """
    Find the offset between the published numbering (mature protein) and
    UniProt's, from the spacing between the two histidines. Returns (plug, l7)
    in UniProt numbering, 1-based, or None if the pair is not unique.
    """
    his = [m.start() + 1 for m in re.finditer("H", seq)]
    target = info["l7_pub"] - info["plug_pub"]
    pairs = [(a, b) for a in his for b in his if abs((b - a) - target) <= 4]
    print(f"  {name}: {len(his)} His; espacamento publicado {target}; "
          f"pares compativeis: {pairs}")
    if len(pairs) != 1:
        return None
    a, b = pairs[0]
    print(f"    -> plug His{a} (desvio +{a - info['plug_pub']}), "
          f"L7 His{b} (desvio +{b - info['l7_pub']})")
    return a, b


def receptors(hmms, iter_fasta, tmp, cpus):
    tbl = tmp / "rec.tbl"
    for extra in (["--cut_ga"], ["-E", "1e-5"]):
        r = subprocess.run([exe_ou_morre("hmmsearch"), *extra, "--noali",
                            "--cpu", str(cpus), "--tblout", str(tbl),
                            str(hmms), str(iter_fasta)],
                           capture_output=True, text=True)
        if r.returncode == 0:
            print(f"  cutoff: {' '.join(extra)}")
            break
    else:
        sys.exit("hmmsearch failed.")
    out = {}
    with open(tbl, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            campos = line.split()
            if len(campos) >= 4 and "|" in campos[0]:
                out[campos[0]] = campos[0].split("|", 1)[0]
    return out


def read_alignment(p):
    seqs, name = {}, None
    for line in open(p, encoding="utf-8", errors="replace"):
        line = line.rstrip("\n")
        if line.startswith(">"):
            name = line[1:].strip().split()[0]
            seqs[name] = []
        elif name is not None:
            seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def column_of(alinhada, posicao):
    """0-based column of the residue at `position` (1-based in the raw sequence)."""
    p = 0
    for i, c in enumerate(alinhada):
        if c not in "-.":
            p += 1
            if p == posicao:
                return i
    return None


# ----------------------------------------------------------------------


def main():
    root = find_root()
    if root is None:
        sys.exit("could not find filos_sem_nome. Pass the path.")
    print(f"raiz: {root}\n")

    phylum = ler_genomas(root)
    mapping = find_proteomes(root, set(phylum))
    pfam = find_pfam()
    if not pfam:
        sys.exit("Could not find Pfam-A.hmm.")

    tmp = Path(tempfile.mkdtemp(prefix="his_"))
    try:
        all_items = tmp / "all.faa"
        seqs_prot = {}
        with open(all_items, "w", encoding="utf-8") as out_dir:
            for acc, p in sorted(mapping.items()):
                for name, seq in read_fasta(p):
                    key = f"{acc}|{name}"
                    seqs_prot[key] = seq
                    out_dir.write(f">{key}\n{seq}\n")
        print(f"proteins: {len(seqs_prot)}")

        print("\nextracting Pfam profiles...")
        hmms = tmp / "rec.hmm"
        found = extrair(pfam, {PLUG, BARRIL}, hmms)
        for a, n in sorted(found.items()):
            print(f"  {a}  {n}")

        print("\nidentificando receptores...")
        recs = receptors(hmms, all_items, tmp, os.cpu_count() or 2)
        print(f"  receptores (plug ou barril): {len(recs)}")

        print("\nseeds caracterizados:")
        seeds = {}
        for name, info in SEEDS.items():
            s = fetch_seed(name, info, root)
            if s:
                seeds[name] = s
        if len(seeds) < 2:
            print("\nSem os dois seeds there is no ancora. Baixe by hand e ponha ao")
            print("beside the script, under these exact names:")
            for name, info in SEEDS.items():
                print(f"  curl -o {name}.fasta "
                      f"https://rest.uniprot.org/uniprotkb/{info['acc']}.fasta")
            sys.exit(1)

        print("\nancorando a numeracao publicada na sequencia do UniProt:")
        ancoras = {}
        for name, seq in seeds.items():
            a = anchor(name, seq, SEEDS[name])
            if a is None:
                print(f"\n  O par de His de {name} is not unico nesta sequencia.")
                print("  No reliable anchor. Do not go on.")
                sys.exit(1)
            ancoras[name] = a

        # alinhamento multiplo
        juntos = tmp / "juntos.faa"
        with open(juntos, "w", encoding="utf-8") as fh:
            for name, seq in seeds.items():
                fh.write(f">{name}\n{seq}\n")
            for key in recs:
                fh.write(f">{key}\n{seqs_prot[key]}\n")
        aln = tmp / "juntos.aln"
        print(f"\nalinhando {len(seeds) + len(recs)} sequences with MAFFT "
              f"(pode levar a few minutes)...")
        with open(aln, "w", encoding="utf-8") as out_dir:
            r = subprocess.run([exe_ou_morre("mafft"), "--auto", "--quiet",
                                "--thread", str(os.cpu_count() or 2),
                                str(juntos)],
                               stdout=out_dir, stderr=subprocess.PIPE, text=True)
        if r.returncode != 0:
            sys.exit("MAFFT failed: " + (r.stderr or "")[:300])
        ali = read_alignment(aln)
        print(f"  alinhadas: {len(ali)}, largura {len(next(iter(ali.values())))}")

        # ---- test of the premise ----
        print(f"\n{'=' * 74}\nTESTE DA PREMISSA\n{'=' * 74}")
        cols = {}
        for name in seeds:
            plug, l7 = ancoras[name]
            cols[name] = {"plug": column_of(ali[name], plug),
                          "l7": column_of(ali[name], l7)}
            print(f"  {name}: plug His{plug} -> column {cols[name]['plug']}, "
                  f"L7 His{l7} -> column {cols[name]['l7']}")

        n1, n2 = sorted(seeds)
        MARGEM = 2       # columns of slack on each side
        MAX_DIST = 10    # above this the two sites are not the same place
        usable = {}
        for site in ("plug", "l7"):
            c1, c2 = cols[n1][site], cols[n2][site]
            if c1 is None or c2 is None:
                print(f"  {site}: one of the seeds has no residue there -> discarded")
                continue
            d = abs(c1 - c2)
            if d > MAX_DIST:
                print(f"  {site}: columns {c1} e {c2}, distantes {d} -> "
                      f"is not the same site, discarded")
                continue
            jan = (min(c1, c2) - MARGEM, max(c1, c2) + MARGEM)
            usable[site] = jan
            print(f"  {site}: columns {c1} e {c2} (distancia {d}) -> "
                  f"janela {jan[0]}-{jan[1]}, largura {jan[1]-jan[0]+1}")

        if not usable:
            print("\n  neither of the two sites aligned between the two receptors")
            print("  characterised. The premise does not hold in this set:")
            print("  count nothing, and do not use this result in the paper.")
            sys.exit(1)
        print("\n  The window comes from the two seeds alone, before looking at any")
        print("  count. A margin of " + str(MARGEM) + " columns because in a")
        print("  alinhamento de sequencias divergentes um residuo conservado")
        print("  slides between columns through gap ambiguity.")

        # ---- counting ----
        print(f"\n{'=' * 74}\nHIS NA JANELA ANCORA, per phylum\n{'=' * 74}")
        gen_do_filo = defaultdict(list)
        for g, f in phylum.items():
            if g in mapping:
                gen_do_filo[f].append(g)

        chaves_rec = [k for k in recs if k in ali]
        largura_ali = len(ali[n1])

        def tem_his(seq, a, b):
            return "H" in seq[max(a, 0):b + 1].upper()

        def occupancy(a, b):
            n = 0
            for k in chaves_rec:
                if any(c not in "-." for c in ali[k][max(a, 0):b + 1]):
                    n += 1
            return n / len(chaves_rec) if chaves_rec else 0

        import random as _rnd
        _rnd.seed(0)

        def null_model(width, ocup_alvo, n_amostras=300):
            """Fraction of receptors with a histidine in a random window of the same
            width and similar occupancy. This is what chance gives."""
            fracs = []
            tentativas = 0
            while len(fracs) < n_amostras and tentativas < 20 * n_amostras:
                tentativas += 1
                a = _rnd.randrange(0, max(largura_ali - width, 1))
                b = a + width - 1
                if abs(occupancy(a, b) - ocup_alvo) > 0.10:
                    continue
                fracs.append(sum(1 for k in chaves_rec
                                 if tem_his(ali[k], a, b)) / len(chaves_rec))
            if not fracs:
                return None
            fracs.sort()
            return (sum(fracs) / len(fracs),
                    fracs[int(0.95 * (len(fracs) - 1))], len(fracs))

        n_rec = defaultdict(lambda: defaultdict(int))
        for key in chaves_rec:
            f = phylum.get(recs[key])
            if f:
                n_rec[f][recs[key]] += 1

        resultados = {}
        for site, (a, b) in usable.items():
            width = b - a + 1
            ocup = occupancy(a, b)
            print(f"\n  site {site}, janela {a}-{b} (largura {width})")
            print(f"    ocupacao: {100*ocup:.0f}% of the receptors have a residue there")
            if ocup < 0.5:
                print("    NOTE: the window is gappy. The count measures as much")
                print("    alinhamento quanto biologia.")
            nl = null_model(width, ocup)
            if nl:
                print(f"    expected by chance (a random window of the same width")
                print(f"    e ocupacao, {nl[2]} samples): mean {100*nl[0]:.1f}%, "
                      f"percentil 95 {100*nl[1]:.1f}%")
            for f in ("Xiabingiota", "Delongbacteria"):
                gs = sorted(gen_do_filo[f])
                tot = sum(n_rec[f].values())
                porg = {g: 0 for g in gs}
                for key in chaves_rec:
                    if phylum.get(recs[key]) == f and tem_his(ali[key], a, b):
                        porg[recs[key]] += 1
                n = sum(porg.values())
                vals = [porg[g] for g in gs]
                frac = 100 * n / tot if tot else 0
                print(f"    {f:<15} {n:3d} de {tot:3d} receptores ({frac:4.1f}%)"
                      f" | per genome mediana {statistics.median(vals):.0f}, "
                      f"faixa {min(vals)}-{max(vals)}")
                resultados[(f, site)] = (n, tot, frac, nl)

        print(f"\n{'=' * 74}\nCOMO LER\n{'=' * 74}")
        print("A histidine in the anchor column does not make a receptor a transporter of")
        print("haem. It is an enrichment to check, not an assignment of substrate.")
        print("Delongbacteria makes its own haem and has no need to import any,")
        print("so its fraction is the background the other is read against.")
        print("If the two fractions are alike, the signal does not exist.")

        saida_dir = root / "supplementary"
        saida_dir.mkdir(exist_ok=True)
        outside = saida_dir / "receptor_his_signature.tsv"
        with open(outside, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["Phylum", "Genome", "Protein", "Site",
                        "Alignment_window", "Residues", "Has_His"])
            for key, genome in sorted(recs.items()):
                f = phylum.get(genome)
                if not f or key not in ali:
                    continue
                for site, (a, b) in usable.items():
                    trecho = ali[key][max(a, 0):b + 1].upper()
                    w.writerow([f, genome, key.split("|", 1)[1], site,
                                f"{a}-{b}", trecho,
                                "yes" if "H" in trecho else "no"])
        print(f"\nescrito: {outside}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    print("\n" + "=" * 74 + "\nTERMINOU.\n" + "=" * 74)


if __name__ == "__main__":
    main()
