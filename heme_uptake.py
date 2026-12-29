#!/usr/bin/env python3
"""Stage 1 of the search for haem acquisition routes.

Runs no new search. It reads what KofamScan already wrote and shows, per genome
and per phylum, what was called in the families tied to haem and iron-complex
uptake.

Two things set this version apart from an earlier one:

  1. The panel is no longer a single regular expression but a set of explicit
     categories, with the exclusions applied before anything else. The earlier
     version matched substrings in the middle of words (Chuviridae, shugoshin,
     shutoff) and let through biosynthesis (HemX, HemY, haem O synthase),
     cytochrome c maturation (which KEGG calls "heme exporter protein") and
     things that are explicitly non-haem (hemerythrin, non-haem
     chloroperoxidase).

  2. It reports COPY NUMBER per genome, not presence alone. Sharing presence
     with the sister phylum is not sharing abundance, and abundance is where
     the TonB machinery's difference lies.

The control: Delongbacteria keeps the biosynthesis route, so it has no need to
import haem.

Usage
  python3 scripts/heme_uptake.py --data-dir DIR
"""

import csv
import gzip
import os
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

RE_KO = re.compile(r"^K\d{5}$")
RE_ACESSO = re.compile(r"^GC[AF]_\d+", re.I)

CANDIDATES = [Path(_DATA)] if _DATA else []


def find_root():
    if len(sys.argv) > 1:
        p = Path(sys.argv[1]).expanduser()
        if p.is_dir():
            return p
        print(f"The path given on the command line does not exist: {p}")
        sys.exit(1)
    if Path.cwd().name == "filos_sem_nome":
        return Path.cwd()
    for c in CANDIDATES:
        if c.is_dir():
            return c
    for pattern in ("/media/*/*/filos_sem_nome", "/mnt/*/filos_sem_nome"):
        base, _, rest = pattern.partition("/*")
        for d in Path(base).glob("*" + rest):
            if d.is_dir():
                return d
    return None


def open_maybe_gzip(p):
    if str(p).endswith(".gz"):
        return gzip.open(p, "rt", encoding="utf-8", errors="replace")
    return open(p, encoding="utf-8", errors="replace")


def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


# ----------------------------------------------------------------------
# PAINEL
# Exclusions first, then the categories in order. The first match wins.
# ----------------------------------------------------------------------

EXCLUDE = re.compile(
    r"("
    # tetrapyrrole biosynthesis / haem modification, already done
    r"protoporphyrinogen|porphobilinogen|uroporphyrinogen|coproporphyrinogen|"
    r"aminolevulinate|glutamyl-tRNA reductase|ferrochelatase|"
    r"\bHem[XY]\b|heme [oa] synthase|heme d1|sirohaem|siroheme|"
    r"magnesium-protoporphyrin|chlorophyll|cobalamin|cobalt-precorrin|"
    # cytochrome c maturation (o KEGG chama de "heme exporter protein")
    r"heme exporter protein|heme lyase|cytochrome c heme|\bCcm[A-Z]\b|"
    # explicitly non-haem
    r"non-heme|non-haem|hemerythrin|"
    # enzymes that merely contain haem
    r"heme[- ]bearing subunit|heme-binding subunit|chloroperoxidase|"
    r"catalase|cytochrome c peroxidase|"
    # eucarioto, virus e homonimos
    r"hemoglobin subunit|haptoglobin-related|hemopexin|"
    r"shugoshin|shutoff|Chuviridae|Begomovirus|Simplexvirus|"
    r"Lymphocryptovirus|retroviral|eyes shut|shuttling|solute carrier|"
    r"heme activator protein|hemoglobin-stabilizing|ferricrocin|"
    r"halogenase|reductase \[NAD"
    r")",
    re.I,
)

# gene symbols, with a boundary on both sides and the symbol's capital
HAEM_SYMBOLS = re.compile(
    r"\b("
    r"Chu[ATUVWXYZ]|Shu[ATUVWXY]|Hmu[RSTUVY]|Has[ABDER]|Hut[ABCDWXZ]|"
    r"Phu[RSTUVW]|Bhu[RSTUV]|Isd[ABCDEFGHI]|Hbp[A-Z]?|Hem[OPSTUVW]\b|"
    r"Hts[AB]|Hta[AB]|Shr|Shp|Sir[AB]|Hug[AZ]|Hxu[ABC]|Hpu[AB]"
    r")\b"
)

CATEGORIES = [
    (
        "dedicated haem uptake",
        re.compile(
            r"(hemin transport|heme transport|haem transport|"
            r"heme acquisition|heme uptake|hemin uptake|haem uptake|"
            r"heme receptor|hemoglobin.*receptor|haptoglobin-hemoglobin|"
            r"heme transporter|heme iron utilization|heme sequestration|"
            r"heme-binding protein|hemophore|haemophore|"
            r"heme uptake system|hemin transport protein)",
            re.I,
        ),
    ),
    (
        "haem degradation (releases the iron)",
        re.compile(r"(heme oxygenase|anaerobilin|heme degrad)", re.I),
    ),
    (
        "regulation by haem or iron",
        re.compile(
            r"(heme sensor|heme response|heme-responsive|Fur family|"
            r"ferric uptake regulator)",
            re.I,
        ),
    ),
    (
        "TonB machinery (energises the outer membrane)",
        re.compile(r"(\bTonB\b|\bExbB\b|\bExbD\b|TonB-dependent)", re.I),
    ),
    (
        "outer-membrane receptor, iron complex",
        re.compile(r"(outermembrane recepter|outer-membrane receptor|"
                   r"outer membrane receptor|siderophore receptor|"
                   r"enterobactin receptor)", re.I),
    ),
    (
        "iron-complex / siderophore ABC transporter (not haem-specific)",
        re.compile(
            r"(iron complex transport|iron\(III\) transport|"
            r"siderophore transport|ferric citrate transport|"
            r"ferric hydroxamate|ferric enterobactin transport|"
            r"iron-siderophore transport)",
            re.I,
        ),
    ),
]

# categories that support a claim about HAEM uptake
HAEM_CATEGORIES = {
    "dedicated haem uptake",
    "haem degradation (releases the iron)",
    "regulation by haem or iron",
}


def classificar(defin):
    """Return the category name, or None if the KO does not enter the panel."""
    if EXCLUDE.search(defin):
        return None
    for name, pattern in CATEGORIES:
        if pattern.search(defin):
            return name
    if HAEM_SYMBOLS.search(defin):
        return "dedicated haem uptake"
    return None


# ----------------------------------------------------------------------
# ko_list, opcional
# ----------------------------------------------------------------------


def raizes_kofam(root):
    out = [root]
    match_label = Path.home()
    for name in ("db", "kofam", "kofamscan", "kofam_scan", ".kofam",
                 ".kofamscan", "databases", "KEGG", "kegg"):
        out.append(match_label / name)
    conda = os.environ.get("CONDA_PREFIX")
    if conda:
        out += [Path(conda) / "share", Path(conda) / "db"]
    out += [Path("/opt/kofamscan"), Path("/opt/kofam"),
            Path("/usr/local/share/kofamscan"), Path("/data/kofam"), match_label]
    vistos, unicos = set(), []
    for p in out:
        if p.is_dir() and p not in vistos:
            vistos.add(p)
            unicos.append(p)
    return unicos


def procurar_ko_list(root, prof_max=4):
    for base in raizes_kofam(root):
        base_prof = len(base.parts)
        for atual, dirs, paths in os.walk(base):
            if len(Path(atual).parts) - base_prof >= prof_max:
                dirs[:] = []
                continue
            dirs[:] = [d for d in dirs if not d.startswith(".")]
            for a in paths:
                if a in ("ko_list", "ko_list.gz"):
                    return Path(atual) / a
    return None


def ler_ko_list(p):
    try:
        with open_maybe_gzip(p) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            low = [c.strip().lower() for c in header]
            if "knum" not in low or "definition" not in low:
                return {}
            i_ko, i_def = low.index("knum"), low.index("definition")
            i_thr = low.index("threshold") if "threshold" in low else None
            out = {}
            for line in fh:
                campos = line.rstrip("\n").split("\t")
                if len(campos) <= max(i_ko, i_def):
                    continue
                thr = _num(campos[i_thr]) if (i_thr is not None and i_thr < len(campos)) else None
                out[campos[i_ko].strip()] = (campos[i_def].strip(), thr)
            return out
    except OSError:
        return {}


# ----------------------------------------------------------------------
# anotacoes
# ----------------------------------------------------------------------


def detectar_formato(bruto):
    header = bruto.rstrip("\n").split("\t")
    if len(header) < 2:
        header = bruto.split()
    low = [c.strip().lower().lstrip("#").strip() for c in header]
    if "knum" in low or ("ko" in low and "thrshld" in low):
        return "detail"
    if any(RE_KO.match(c.strip()) for c in header):
        return "detail"
    has_ko = any(c in low for c in ("ko", "ko_id", "knum", "kegg_ko"))
    tem_prot = any(c in low for c in
                   ("gene name", "gene_name", "protein", "query", "gene"))
    if has_ko and tem_prot:
        return "por_proteina"
    if any(RE_ACESSO.match(c) for c in header):
        return "matriz"
    return "desconhecido"


def ler_detail(p):
    out = []
    with open_maybe_gzip(p) as fh:
        for line in fh:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            bruto = line.rstrip("\n")
            for campos in (bruto.split("\t"), bruto.split()):
                campos = [c.strip() for c in campos]
                i = next((j for j, c in enumerate(campos) if RE_KO.match(c)), None)
                if i is None or i == 0:
                    continue
                gene = campos[i - 1]
                if not gene or gene == "*":
                    continue
                out.append({
                    "gene": gene,
                    "ko": campos[i],
                    "thr": _num(campos[i + 1]) if i + 1 < len(campos) else None,
                    "score": _num(campos[i + 2]) if i + 2 < len(campos) else None,
                    "defin": " ".join(campos[i + 4:]).strip(),
                    "above": "*" in campos[:i],
                })
                break
    if out and not any(r["above"] for r in out):
        tem_numeros = any(r["thr"] and r["score"] for r in out)
        for r in out:
            r["above"] = (r["score"] >= r["thr"]) if (
                tem_numeros and r["thr"] and r["score"]) else True
    return out


def ler_por_proteina(p):
    out = []
    with open_maybe_gzip(p) as fh:
        leitor = csv.DictReader(fh, delimiter="\t")
        low = {c.strip().lower(): c for c in (leitor.fieldnames or [])}
        c_ko = next((low[k] for k in ("ko", "ko_id", "knum", "kegg_ko") if k in low), None)
        c_prot = next((low[k] for k in
                       ("gene name", "gene_name", "protein", "query", "gene")
                       if k in low), None)
        if not c_ko or not c_prot:
            return out
        c_score, c_thr = low.get("score"), (low.get("thrshld") or low.get("threshold"))
        c_def = next((low[k] for k in
                      ("ko definition", "definition", "desc", "description")
                      if k in low), None)
        for line in leitor:
            ko = (line.get(c_ko) or "").strip()
            if not RE_KO.match(ko):
                continue
            thr = _num(line.get(c_thr)) if c_thr else None
            sc = _num(line.get(c_score)) if c_score else None
            out.append({
                "gene": (line.get(c_prot) or "").strip(),
                "ko": ko, "thr": thr, "score": sc,
                "defin": (line.get(c_def) or "").strip() if c_def else "",
                "above": (sc >= thr) if (thr and sc) else True,
            })
    return out


def genoma_do_gene(name):
    m = RE_ACESSO.match(name)
    if m:
        return m.group(0)
    for pedaco in re.split(r"[|/\s_]", name):
        m = RE_ACESSO.match(pedaco)
        if m:
            return m.group(0)
    return None


def filo_do_caminho(p):
    """The file name, then the names of the directories above it."""
    parts = [p.name.upper()] + [d.name.upper() for d in p.parents[:3]]
    for n in parts:
        if "CAIWAD01" in n or "XIABING" in n:
            return "Xiabingiota"
        if "UBA4055" in n or "DELONG" in n:
            return "Delongbacteria"
    return None


# ----------------------------------------------------------------------


def main():
    root = find_root()
    if root is None:
        print("data directory not found. Pass its path on the command line.")
        sys.exit(1)
    print(f"raiz: {root}\n")

    all_items = sorted(p for p in root.rglob("*")
                   if p.is_file()
                   and p.suffix in (".tsv", ".txt", ".gz")
                   and re.search(r"annot|kofam|kegg|\bko\b", p.name, re.I)
                   and p.stat().st_size)
    if not all_items:
        print("no annotation file found under that root.")
        sys.exit(1)

    print(f"candidate annotation files: {len(all_items)}")
    used, ignorados = [], []
    for p in all_items:
        f = filo_do_caminho(p)
        (used if f else ignorados).append((p, f))
        print(f"  {'OK ' if f else '-- '} {p.relative_to(root)}   [{f or 'phylum undetermined'}]")

    records, formatos = [], set()
    for p, f in used:
        with open_maybe_gzip(p) as fh:
            header = fh.readline()
        fmt = detectar_formato(header)
        formatos.add(fmt)
        if fmt == "detail":
            rows = ler_detail(p)
        elif fmt == "por_proteina":
            rows = ler_por_proteina(p)
        else:
            print(f"      format not recognised in {p.name}: {header[:90]!r}")
            continue
        for r in rows:
            r["phylum"] = f
            records.append(r)

    if not records:
        print("\nNenhum registro lido.")
        sys.exit(1)

    tem_abaixo = any(not r["above"] for r in records)
    print(f"\nformato(s): {', '.join(sorted(formatos))}")
    print(f"registros lidos: {len(records)}")
    print("hits below threshold: "
          + ("PRESENTES" if tem_abaixo else "ABSENT (the file kept only what passed)"))

    defs_koli = {}
    kl = procurar_ko_list(root)
    if kl:
        defs_koli = ler_ko_list(kl)
    if defs_koli:
        print(f"ko_list: {kl}  ({len(defs_koli)} KOs)")
    else:
        print("ko_list: not found (opcional)")

    universo = {}
    for r in records:
        if r["defin"] and r["ko"] not in universo:
            universo[r["ko"]] = (r["defin"], r["thr"])
    universo.update(defs_koli)

    target = {}
    for ko, (d, thr) in universo.items():
        cat = classificar(d)
        if cat:
            target[ko] = (d, cat)

    print(f"\nKOs no painel: {len(target)}  (de {len(universo)} conhecidos)")
    print("\nCHECK THIS LIST BEFORE BELIEVING THE REST")
    print("-" * 74)
    por_cat = defaultdict(list)
    for ko, (d, cat) in target.items():
        por_cat[cat].append((ko, d))
    order = [n for n, _ in CATEGORIES]
    for cat in order:
        if cat not in por_cat:
            continue
        stamp = "  *** supports a claim about HAEM" if cat in HAEM_CATEGORIES else ""
        print(f"\n  [{cat}]{stamp}")
        for ko, d in sorted(por_cat[cat]):
            print(f"    {ko}  {d[:84]}")
    print("-" * 74)

    # --- counting -------------------------------------------------------
    copies = defaultdict(lambda: defaultdict(int))   # (phylum, genome) -> ko -> n
    genomes = defaultdict(set)
    sem_genoma = defaultdict(int)

    for r in records:
        g = genoma_do_gene(r["gene"])
        if g is None:
            sem_genoma[r["phylum"]] += 1
            continue
        genomes[r["phylum"]].add(g)
        if r["above"] and r["ko"] in target:
            copies[(r["phylum"], g)][r["ko"]] += 1

    for f, n in sem_genoma.items():
        print(f"\n{f}: {n} proteins with no GCA/GCF accession in the name")

    def summary(f, ko):
        gs = sorted(genomes[f])
        if not gs:
            return None
        vals = [copies[(f, g)].get(ko, 0) for g in gs]
        return {
            "n_pos": sum(1 for v in vals if v),
            "n": len(gs),
            "total": sum(vals),
            "mediana": statistics.median(vals),
            "min": min(vals),
            "max": max(vals),
        }

    for f in ("Xiabingiota", "Delongbacteria"):
        print(f"\n{'=' * 74}\n{f}: {len(genomes[f])} genomes\n{'=' * 74}")
        if not genomes[f]:
            print("  no GENOME. Without that there is no contrast and nothing here can be read.")
            continue
        for cat in order:
            kos = [ko for ko, _ in sorted(por_cat.get(cat, []))
                   if (summary(f, ko) or {}).get("total")]
            if not kos:
                continue
            print(f"\n  [{cat}]")
            for ko in kos:
                s = summary(f, ko)
                print(f"    {ko}  em {s['n_pos']:2d}/{s['n']} genomes | "
                      f"{s['total']:4d} proteins | per genome median "
                      f"{s['mediana']:.0f}, faixa {s['min']}-{s['max']}")
                print(f"          {target[ko][0][:80]}")
        vazias = [c for c in order if c in por_cat
                  and not any((summary(f, ko) or {}).get("total")
                              for ko, _ in por_cat[c])]
        if vazias:
            print("\n  panel categories with ZERO hits in this phylum:")
            for c in vazias:
                print(f"    - {c}")

    # --- contraste ------------------------------------------------------
    print(f"\n{'=' * 74}\nCONTRAST BETWEEN THE PHYLA\n{'=' * 74}")
    nx, nd = len(genomes["Xiabingiota"]), len(genomes["Delongbacteria"])
    if not (nx and nd):
        print("One of the phyla is missing. No contrast.")
        if ignorados:
            print("\nFiles the script could not assign to a phylum:")
            for p, _ in ignorados:
                print(f"  {p.relative_to(root)}")
            print("\nIf the sister phylum's is there, rename it to include UBA4055")
            print("or put it in a directory whose name holds UBA4055.")
    else:
        print("Delongbacteria mantem a biossintese, logo does not need importar.")
        print("Compare COPIES per genome, not presence: shared presence")
        print("with very different abundance is not the same finding.\n")
        for cat in order:
            kos = sorted(ko for ko, _ in por_cat.get(cat, []))
            rows = []
            for ko in kos:
                sx, sd = summary("Xiabingiota", ko), summary("Delongbacteria", ko)
                if not (sx["total"] or sd["total"]):
                    continue
                mx, md = sx["mediana"], sd["mediana"]
                if sx["n_pos"] and not sd["n_pos"]:
                    stamp = "  <<< so em Xiabingiota"
                elif mx >= 2 * max(md, 0.5) and sx["total"] >= 3 * max(sd["total"], 1):
                    stamp = "  <<< expandido em Xiabingiota"
                elif sx["n_pos"] and sd["n_pos"]:
                    stamp = "  (compartilhado)"
                else:
                    stamp = "  (sister only)"
                rows.append(
                    f"  {ko}  Xiab {sx['n_pos']:2d}/{nx} med {mx:.0f} tot {sx['total']:4d}"
                    f"   |  Delong {sd['n_pos']:2d}/{nd} med {md:.0f} tot {sd['total']:4d}"
                    f"{stamp}\n        {target[ko][0][:76]}"
                )
            if rows:
                print(f"\n[{cat}]")
                print("\n".join(rows))

    # --- output ---------------------------------------------------------
    out_dir = root / "supplementary"
    out_dir.mkdir(exist_ok=True)
    outside = out_dir / "haem_uptake_KO_scan.tsv"
    with open(outside, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Phylum", "Genome", "KO", "Category", "Definition", "Copies"])
        for f in ("Xiabingiota", "Delongbacteria"):
            for g in sorted(genomes[f]):
                for ko in sorted(target):
                    n = copies[(f, g)].get(ko, 0)
                    if n:
                        w.writerow([f, g, ko, target[ko][1], target[ko][0], n])
    print(f"\nescrito: {outside}")
    print("\n" + "=" * 74 + "\nTERMINOU.\n" + "=" * 74)


if __name__ == "__main__":
    main()
