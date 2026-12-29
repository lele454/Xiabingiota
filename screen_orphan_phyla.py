#!/usr/bin/env python3
"""Screen the prokaryotic phyla that have no study of their own.

1. Downloads (or reuses) the current GTDB metadata and counts, per phylum:
   genomes, species, species with a high-quality genome, BioProjects, isolates.
2. Assembles each phylum's aliases: older GTDB releases, NCBI taxonomy and
   organism names, SILVA, the dominant class, and NCBI Taxonomy synonyms.
3. Searches every alias in the full text (Europe PMC).

Standard library only. Safe to interrupt and restart: whatever has been
downloaded or searched is cached.

Usage
  python3 scripts/screen_orphan_phyla.py --data-dir DIR
"""
import argparse
import csv
import gzip
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict

from common import data_dir

# Resolved at import time so that --help still works where the data
# are not mounted; README.md lists the four ways of setting it.
_DATA = data_dir(required=(), strict=False)


def _data():
    """The data directory, or exit saying how to set it."""
    return _DATA if _DATA is not None else data_dir()

DATA_ROOT = str(_DATA.parent) if _DATA else ""
GTDB = "https://data.gtdb.ecogenomic.org/releases/"
OLD_RELEASES = [89, 95, 202, 207, 214, 220, 226]
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
UA = {"User-Agent": "Mozilla/5.0 (triagem_filos_orfaos)"}

# Context required alongside the alias: short codes (UBP7, KSB1) are also
# gene names, cell lines and the like
CONTEXT = ("(phylum OR phyla OR metagenom* OR MAG OR MAGs) AND "
            "(bacteria OR bacterial OR archaea OR archaeal OR microbial)")
# Title and abstract are specific enough; asking for more discards genome announcements.
LIGHT_CONTEXT = "(phylum OR phyla OR metagenom*)"

# A name becomes an alias only if it covers a relevant part of the phylum AND nearly everything that
# bearing that name falls in the same phylum. Without the second rule, a phylum split off from
# Proteobacteria herdaria a literatura inteira de Proteobacteria.
MIN_COVERAGE = 0.20
MIN_PURITY = 0.60
MIN_SILVA_IDENT = 85.0

GENERIC = {"", "none", "na", "n/a", "bacteria", "archaea", "bacterium",
             "archaeon", "uncultured", "unclassified", "unknown", "marine",
             "environmental", "candidate", "candidatus", "incertae sedis",
             "metagenome", "soil", "sediment", "groundwater", "anaerobic"}


# --------------------------------------------------------------- utilidades
def abrir_url(url, tentativas=6, timeout=120):
    for i in range(tentativas):
        try:
            return urllib.request.urlopen(
                urllib.request.Request(url, headers=UA), timeout=timeout)
        except urllib.error.HTTPError as e:
            if e.code in (400, 404) or i == tentativas - 1:
                raise
        except (urllib.error.URLError, OSError):
            if i == tentativas - 1:
                raise
        time.sleep(2 * (i + 1))


def ler_url(url):
    for i in range(4):
        try:
            with abrir_url(url) as r:
                return r.read()
        except urllib.error.HTTPError:
            raise
        except Exception:
            if i == 3:
                raise
            time.sleep(3 * (i + 1))


def tamanho_remoto(url):
    with abrir_url(url) as r:
        n = r.headers.get("Content-Length")
    return int(n) if n else None


def download(url, destino):
    esperado = tamanho_remoto(url)
    if os.path.exists(destino) and (esperado is None or
                                    os.path.getsize(destino) == esperado):
        return destino
    print(f"  baixando {os.path.basename(destino)}"
          f" ({(esperado or 0) / 1e6:.0f} MB)", flush=True)
    parcial = destino + ".part"
    for i in range(4):
        try:
            with abrir_url(url) as r, open(parcial, "wb") as f:
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    f.write(b)
        except Exception as e:
            print(f"    queda de conexao ({e}); tentando again", flush=True)
            time.sleep(5 * (i + 1))
            continue
        if esperado is None or os.path.getsize(parcial) == esperado:
            os.replace(parcial, destino)
            return destino
    raise RuntimeError(f"download incompleto: {url}")


def abrir_texto(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def key(acc):
    """RS_GCF_000005845.2 -> 5845 (GCA/GCF and version do not matter)."""
    m = re.search(r"GC[AF]_(\d+)", acc)
    return int(m.group(1)) if m else None


def rank(tax, letra):
    m = re.search(rf"(?:^|;)\s*{letra}__([^;]*)", tax or "")
    return m.group(1).strip() if m else ""


def trim_alignment(name):
    n = re.sub(r"\s+", " ", (name or "").replace('"', "").strip())
    n = re.sub(r"\s*\([^)]*\)", "", n)  # 'Tangaroaeota (SeqCode)'
    n = re.sub(r"^(uncultured|unclassified)\s+", "", n, flags=re.I)
    n = re.sub(r"^(candidatus|ca\.|candidate (division|phylum|phyla))\s+", "",
               n, flags=re.I)
    n = re.sub(r"^([A-Z][a-z]{3,})_[A-Z]{1,2}$", r"\1", n)  # Bacillota_A
    return n.strip()


def util(n):
    return (len(n) >= 3 and n.lower() not in GENERIC
            and not re.fullmatch(r"[\d\W]+", n))


def nome_latino(n):
    return bool(re.fullmatch(r"[A-Z][a-z]+", trim_alignment(n)))


# ---------------------------------------------------------------- metadata
def achar_metadata(name, folder):
    """Reuse the local file only if its size matches the current one."""
    url = GTDB + "latest/" + name
    esperado = tamanho_remoto(url)
    locais = [os.path.join(folder, name),
              os.path.join(DATA_ROOT, "filos_candidatos_genomica_comparativa",
                           "00_gtdb_metadata", name),
              os.path.join(DATA_ROOT, "UBA953", "00_gtdb_metadata", name)]
    for c in locais:
        if os.path.exists(c) and esperado and os.path.getsize(c) == esperado:
            print(f"  reaproveitado: {c}")
            return c
    return download(url, locais[0])


def processar_metadata(paths):
    phyla = {}
    acc2filo = {}
    sources = defaultdict(lambda: defaultdict(Counter))  # source->name->phylum->n
    base = defaultdict(Counter)                         # source->phylum->n
    csv.field_size_limit(10 ** 9)
    for cam in paths:
        with abrir_texto(cam) as f:
            r = csv.reader(f, delimiter="\t")
            ix = {c: i for i, c in enumerate(next(r))}

            def col(*names, obrig=True):
                for n in names:
                    if n in ix:
                        return ix[n]
                if obrig:
                    sys.exit(f"ERROR: none of the columns {names} em {cam}")
                return None

            c_acc = col("accession")
            c_tax = col("gtdb_taxonomy")
            c_comp = col("checkm2_completeness", "checkm_completeness")
            c_cont = col("checkm2_contamination", "checkm_contamination")
            c_bp = col("ncbi_bioproject")
            c_cat = col("ncbi_genome_category")
            c_ncbi = col("ncbi_taxonomy")
            c_org = col("ncbi_organism_name", obrig=False)
            c_sil = col("ssu_silva_taxonomy", obrig=False)
            c_sid = col("ssu_silva_blast_perc_identity", obrig=False)

            for v in r:
                tax = v[c_tax]
                p = rank(tax, "p")
                if not p:
                    continue
                d = phyla.get(p)
                if d is None:
                    d = phyla[p] = dict(
                        dominio=rank(tax, "d"), n=0, sp=set(), sphq=set(),
                        bp=Counter(), isol=0, ordens=set(), hq=0)
                d["n"] += 1
                sp = rank(tax, "s")
                d["sp"].add(sp)
                d["ordens"].add(rank(tax, "o"))
                try:
                    hq = float(v[c_comp]) >= 90 and float(v[c_cont]) <= 5
                except ValueError:
                    hq = False
                if hq:
                    d["hq"] += 1
                    d["sphq"].add(sp)
                bp = v[c_bp].strip()
                if bp and bp.lower() != "none":
                    d["bp"][bp] += 1
                if v[c_cat].strip().lower() in ("", "none", "na"):
                    d["isol"] += 1

                k = key(v[c_acc])
                if k is not None:
                    acc2filo[k] = p

                found = {"GTDB class": rank(tax, "c"),
                           "NCBI taxonomy": rank(v[c_ncbi], "p")}
                if c_org is not None:
                    m = re.match(r"(.+?)\s+(?:bacterium|archaeon)\b", v[c_org])
                    if m:
                        found["NCBI organism"] = m.group(1)
                if c_sil is not None:
                    try:
                        ok = float(v[c_sid]) >= MIN_SILVA_IDENT \
                            if c_sid is not None else True
                    except ValueError:
                        ok = False
                    parts = v[c_sil].split(";")
                    if ok and len(parts) > 1:
                        found["SILVA"] = parts[1]
                for source, bruto in found.items():
                    if bruto and bruto.lower() != "none":
                        base[source][p] += 1
                        n = trim_alignment(bruto)
                        if util(n):
                            sources[source][n][p] += 1
        print(f"  lido: {os.path.basename(cam)}", flush=True)
    return phyla, acc2filo, sources, base


# --------------------------------------------------------- releases antigas
def baixar_taxonomias_antigas(folder):
    arqs, failures = [], []
    for rel in OLD_RELEASES:
        try:
            root = f"{GTDB}release{rel}/"
            sub = re.findall(rf'href="[^"]*?({rel}\.\d+)/"',
                             ler_url(root).decode("utf-8", "replace"))
            url = root + (sorted(sub)[-1] if sub else f"{rel}.0") + "/"
            html = ler_url(url).decode("utf-8", "replace")
            antes = len(arqs)
            for pref in ("bac120", "ar53", "ar122"):
                m = (re.search(rf'({pref}_taxonomy_r{rel}\.tsv\.gz)"', html)
                     or re.search(rf'({pref}_taxonomy_r{rel}\.tsv)"', html))
                if m:
                    arqs.append((rel, download(url + m.group(1),
                                             os.path.join(folder, m.group(1)))))
            if len(arqs) - antes < 2:
                raise RuntimeError("faltou a taxonomia de bacterias ou arqueias")
        except Exception as e:
            failures.append(rel)
            print(f"  WARNING: release {rel} did not go in ({e})", flush=True)
    return arqs, failures


def nomes_antigos(arqs, acc2filo, sources, base):
    for rel, cam in arqs:
        source = f"GTDB R{rel}"
        with abrir_texto(cam) as f:
            for line in f:
                c = line.rstrip("\n").split("\t")
                if len(c) < 2:
                    continue
                p = acc2filo.get(key(c[0]))
                old = trim_alignment(rank(c[1], "p"))
                if p and old:
                    base[source][p] += 1
                    if util(old):
                        sources[source][old][p] += 1


def montar_apelidos(phyla, sources, base):
    apelidos = {p: {trim_alignment(p): {"GTDB current"}} for p in phyla}
    amplos = defaultdict(set)
    atuais = {trim_alignment(p).lower(): p for p in phyla}
    for source, names in sources.items():
        for name, dist in names.items():
            total = sum(dist.values())
            for p, n in dist.items():
                if n / base[source][p] < MIN_COVERAGE:
                    continue
                dono = atuais.get(name.lower())
                if n / total < MIN_PURITY or (dono and trim_alignment(dono) != trim_alignment(p)):
                    amplos[p].add(name)
                else:
                    apelidos[p].setdefault(name, set()).add(source)
    return apelidos, amplos


# --------------------------------------------------------------- NCBI, EPMC
class Cache:
    def __init__(self, path):
        self.c = path
        self.d = {}
        if os.path.exists(path):
            try:
                with open(path, encoding="utf-8") as f:
                    self.d = json.load(f)
            except ValueError:
                print("  WARNING: cache ilegivel, recomecando do zero")

    def salvar(self):
        tmp = self.c + ".tmp"
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(self.d, f)
        os.replace(tmp, self.c)


def sinonimos_ncbi(name, cache):
    k = "ncbi|" + name
    if k in cache.d:
        return cache.d[k]
    termo = " OR ".join(f'"{x}{name}"[All Names]' for x in
                        ("", "Candidatus ", "candidate division "))
    q = urllib.parse.urlencode(
        {"db": "taxonomy", "retmode": "json", "term": termo})
    ids = json.loads(ler_url(EUTILS + "esearch.fcgi?" + q))[
        "esearchresult"].get("idlist", [])
    time.sleep(0.5)
    out_dir = []
    if ids:
        q = urllib.parse.urlencode(
            {"db": "taxonomy", "retmode": "xml", "id": ",".join(ids[:5])})
        for t in ET.fromstring(ler_url(EUTILS + "efetch.fcgi?" + q)).findall("Taxon"):
            if t.findtext("Rank") not in ("phylum", "no rank", "clade", "class"):
                continue
            names = [t.findtext("ScientificName") or ""]
            o = t.find("OtherNames")
            if o is not None:
                names += [e.text or "" for e in o if e.tag in (
                    "Synonym", "EquivalentName", "GenbankSynonym", "Includes")]
                names += [e.findtext("DispName") or "" for e in o.findall("Name")
                          if e.findtext("ClassCDE") == "equivalent name"]
            # tira autoria: 'Zhuqueibacterota' corrig. Li et al. 2024
            for n in names:
                n = trim_alignment(n)
                m = re.match(r"([A-Z][a-z]+)\b.*(?:\d{4}|et al)", n)
                n = m.group(1) if m else n
                if util(n) and len(n.split()) <= 3 and n not in out_dir:
                    out_dir.append(n)
        time.sleep(0.5)
    cache.d[k] = out_dir
    return out_dir


def epmc(consulta, cache, n=1, core=False):
    k = f"epmc|{n}|{int(core)}|{consulta}"
    if k in cache.d:
        return cache.d[k]
    q = urllib.parse.urlencode({
        "query": consulta, "format": "json", "pageSize": n,
        "resultType": "core" if core else "lite"})
    j = json.loads(ler_url(EPMC + "?" + q))
    if "hitCount" not in j:
        raise RuntimeError(f"resposta inesperada do Europe PMC: {consulta[:80]}")
    items = [{"title": x.get("title", ""), "year": x.get("pubYear", ""),
              "doi": x.get("doi", ""), "id": x.get("id", ""),
              "journal": x.get("journalTitle")
              or ((x.get("journalInfo") or {}).get("journal") or {}).get("title", "")
              or x.get("source", ""),
              "abstract": x.get("abstractText", "") if core else ""}
             for x in j.get("resultList", {}).get("result", [])]
    cache.d[k] = {"n": j["hitCount"], "itens": items}
    time.sleep(0.15)
    return cache.d[k]


def nomes_novos(items, meus, conhecidos):
    """Names like 'Ca. Xxxota' sitting beside an alias in a title or abstract that
    no source tied to any phylum: most likely a recent naming."""
    found = Counter()
    pad = "|".join(re.escape(a) for a in sorted(meus, key=len, reverse=True))
    lat = re.compile(r"\b([A-Z][a-z]{5,}(?:ota|bacteria|archaea))\b")
    for it in items:
        txt = re.sub(r"<[^>]+>", "", it["title"] + " . " + it["abstract"])
        for m in re.finditer(rf"(?<!\w)(?:{pad})(?!\w)", txt):
            for x in lat.findall(txt[max(0, m.start() - 60):m.end() + 60]):
                if x.lower() not in conhecidos:
                    found[x] += 1
    return [x for x, _ in found.most_common(4)]


def nomes_no_titulo(items, conhecidos):
    """An unknown phylum name in the title of a paper citing the alias."""
    found = Counter()
    for it in items:
        tit = re.sub(r"<[^>]+>", "", it["title"])
        for x in set(re.findall(r"\b([A-Z][a-z]{5,}ota)\b", tit)):
            if x.lower() not in conhecidos:
                found[x] += 1
    return [x for x, _ in found.most_common(4)]


# --------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(DATA_ROOT, "triagem_filos_orfaos"))
    ap.add_argument("--min-species", type=int, default=20,
                    help="minimum species with a high-quality genome (default 20)")
    ap.add_argument("--min-bioprojects", type=int, default=5)
    a = ap.parse_args()

    if a.out_dir.startswith(DATA_ROOT) and not os.path.isdir(DATA_ROOT):
        sys.exit(f"ERROR: the data directory is not set at {DATA_ROOT}")
    dados = os.path.join(a.out_dir, "00_gtdb")
    os.makedirs(dados, exist_ok=True)

    print("[1/4] Metadata atual do GTDB")
    print("  release:", " ".join(
        ler_url(GTDB + "latest/VERSION.txt").decode().split()))
    metas = [achar_metadata(n, dados) for n in
             ("bac120_metadata.tsv.gz", "ar53_metadata.tsv.gz")]
    phyla, acc2filo, sources, base = processar_metadata(metas)
    print(f"  {len(phyla)} phyla in {len(acc2filo)} genomes")

    print("[2/4] Apelidos: releases antigas do GTDB, NCBI e SILVA")
    arqs, failures = baixar_taxonomias_antigas(dados)
    nomes_antigos(arqs, acc2filo, sources, base)
    apelidos, amplos = montar_apelidos(phyla, sources, base)
    cache = Cache(os.path.join(a.out_dir, "cache_buscas.json"))
    dono = {n.lower(): p for p in apelidos for n in apelidos[p]}
    erros_ncbi = 0
    for i, p in enumerate(sorted(phyla), 1):
        for n in list(apelidos[p]):
            try:
                sins = sinonimos_ncbi(n, cache)
            except Exception:
                erros_ncbi += 1
                continue
            for s in sins:
                if dono.get(s.lower(), p) == p:
                    apelidos[p].setdefault(s, set()).add("NCBI synonym")
                    dono[s.lower()] = p
        if i % 25 == 0:
            cache.salvar()
            print(f"  sinonimos: {i}/{len(phyla)} phyla", flush=True)
    cache.salvar()

    print("[3/4] Full-text search (Europe PMC)")
    conhecidos = set(dono) | {x.lower() for s in amplos.values() for x in s} \
        | {n.lower() for f in sources.values() for n in f}
    rows, artigos, erros_epmc = [], [], []
    for i, p in enumerate(sorted(phyla), 1):
        d = phyla[p]
        names = sorted(apelidos[p])
        ou = lambda campo: "(" + " OR ".join(
            f'{campo}"{n}"' for n in names) + ")"
        try:
            tit = epmc(f"{ou('TITLE:')} AND {LIGHT_CONTEXT}", cache, 25)
            res = epmc(f"{ou('ABSTRACT:')} AND {LIGHT_CONTEXT}", cache, 25, True)
            # where literature is thin, it brings the full-text papers: the code
            # an old name can appear only in the body of a paper that already uses the new one
            poucos = tit["n"] < 3
            txt = epmc(f"{ou('')} AND {CONTEXT}", cache,
                       50 if poucos else 1, poucos)
        except Exception as e:
            erros_epmc.append(p)
            print(f"  WARNING: search failed for {p} ({e})", flush=True)
            continue
        new = nomes_no_titulo(txt["itens"] if poucos else [], conhecidos)
        new += [x for x in nomes_novos(res["itens"] + tit["itens"], names,
                                         conhecidos) if x not in new]
        level = ("1_title" if tit["n"] else "2_abstract_only" if res["n"]
                 else "3_full_text_only" if txt["n"] else "4_none")
        nbp = len(d["bp"])
        largest = max(d["bp"].values()) / d["n"] if nbp else 0
        rows.append({
            "phylum": p, "domain": d["dominio"],
            "latin_name": "yes" if nome_latino(p) else "no",
            "genomes": d["n"], "HQ_genomes": d["hq"], "species": len(d["sp"]),
            "species_with_HQ": len(d["sphq"]), "orders": len(d["ordens"]),
            "bioprojects": nbp, "largest_bioproject_share": f"{largest:.2f}",
            "isolate_genomes": d["isol"],
            "papers_title": tit["n"], "papers_abstract": res["n"],
            "papers_full_text": txt["n"], "literature_level": level,
            "candidate": "yes" if (
                len(d["sphq"]) >= a.min_especies and nbp >= a.min_bioprojects
                and not tit["n"]) else "no",
            "names_searched": " | ".join(names),
            "names_too_broad_not_searched": " | ".join(sorted(amplos[p])),
            "possible_new_names_to_check": " | ".join(new)})
        vistos = set()
        for campo, r in (("title", tit), ("abstract", res),
                         ("full_text", txt if poucos else {"itens": []})):
            for it in r["itens"]:
                if it["id"] not in vistos:
                    vistos.add(it["id"])
                    artigos.append([p, campo, it["year"],
                                    re.sub(r"<[^>]+>", "", it["title"]),
                                    it["journal"], it["doi"], it["id"]])
        if i % 20 == 0:
            cache.salvar()
            print(f"  {i}/{len(phyla)} phyla", flush=True)
    cache.salvar()

    print("[4/4] Tables")
    if not rows:
        sys.exit("ERROR: no Europe PMC search worked; run it again.")
    rows.sort(key=lambda x: (x["candidate"] != "yes", -x["species_with_HQ"],
                               x["papers_abstract"]))

    def write_fasta(name, header, corpo):
        with open(os.path.join(a.out_dir, name), "w", newline="",
                  encoding="utf-8") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(header)
            w.writerows(corpo)

    header = list(rows[0])
    write_fasta("phyla_screening.tsv", header, [[x[c] for c in header] for x in rows])
    write_fasta("phyla_papers.tsv", ["phylum", "alias_found_in", "year", "title",
                                "journal", "doi", "europepmc_id"], artigos)
    write_fasta("phyla_aliases.tsv", ["phylum", "alias", "sources"],
           [[p, n, ", ".join(sorted(s))] for p in sorted(apelidos)
            for n, s in sorted(apelidos[p].items())])

    candidates = [x for x in rows if x["candidate"] == "yes"]
    print(f"\nCandidatos (>= {a.min_especies} species with an HQ genome, "
          f">= {a.min_bioprojects} BioProjects, no paper with the name in the "
          f"titulo): {len(candidates)}")
    print(f"{'phylum':<24}{'spp HQ':>7}{'BioProj':>9}{'isol.':>7}"
          f"{'summary':>8}{'texto':>7}  names to check")
    for x in candidates:
        print(f"{x['phylum']:<24}{x['species_with_HQ']:>7}{x['bioprojects']:>9}"
              f"{x['isolate_genomes']:>7}{x['papers_abstract']:>8}"
              f"{x['papers_full_text']:>7}  {x['possible_new_names_to_check']}")
    niv = Counter(x["literature_level"] for x in rows)
    print("\nEvery phylum, by how much literature it has:",
          ", ".join(f"{k}={v}" for k, v in sorted(niv.items())))
    if failures:
        print(f"WARNING: older releases that were missing: {failures}")
    if erros_ncbi:
        print(f"WARNING: {erros_ncbi} consultas ao NCBI failed")
    if erros_epmc:
        print(f"WARNING: {len(erros_epmc)} phyla not searched: {erros_epmc}")
    if failures or erros_ncbi or erros_epmc:
        print("Run the same command again to finish; the cache is kept.")
    print(f"\nSaida: {a.out_dir}")
    print("FINISHED: the phylum screen is complete.")


if __name__ == "__main__":
    main()
