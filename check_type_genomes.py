#!/usr/bin/env python3
"""Which unnamed phyla have a type genome that meets the SeqCode (v1.2.0)?

1. Reads the GTDB metadata already in the data directory and separates the
   phyla's genomes.
2. Applies the requirements: completeness above 90%, contamination below 5%,
   16S present (without 16S the required agreement cannot be shown); then the
   recommendations.
3. Queries NCBI for the high-quality genomes only: environment, coverage, who
   deposited it, and whether the raw reads are in the SRA, which the SeqCode
   requires.
4. Names the best type genome for each phylum.

It downloads no genomes. The NCBI queries are cached.

Output
  01_type_check/type_candidates.tsv, read by validate_type_genomes.py and
  phylogeny_screen.py

Usage
  python3 scripts/check_type_genomes.py --data-dir DIR
"""
import argparse
import csv
import glob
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
PHYLA = ["CAIWAD01", "CAYTYR01", "JAJVIF01", "SM23-81", "SDB-A", "CAYQAE01",
         "JAUVQV01", "CBDUZB01"]
EUT = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

# exigido
MIN_COMP, MAX_CONT = 90.0, 5.0
# a 16S above 75% of full length (bacteria ~1540 bp, archaea ~1470 bp)
MIN_SSU = 0.75
# recomendado
MIN_TRNA, MAX_CONTIGS, MIN_N50, MIN_MAIOR, MIN_COVERAGE = 16, 100, 25e3, 100e3, 10.0


# ------------------------------------------------------------------ metadata
def achar_meta(name):
    for d in ("filos_candidatos_genomica_comparativa/00_gtdb_metadata",
              "triagem_filos_orfaos/00_gtdb", "UBA953/00_gtdb_metadata"):
        c = os.path.join(DATA_ROOT, d, name)
        if os.path.exists(c) and os.path.getsize(c) > 1e6:
            return c
    a = glob.glob(glob.escape(DATA_ROOT) + "/**/" + name, recursive=True)
    return a[0] if a else None


def as_float(v, pattern=None):
    try:
        return float(v)
    except (TypeError, ValueError):
        return pattern


def rank(tax, letra):
    m = re.search(rf"(?:^|;){letra}__([^;]*)", tax)
    return m.group(1) if m else ""


def ler_metadata(paths, phyla):
    csv.field_size_limit(10 ** 9)
    target, gs = set(phyla), []
    for c in paths:
        with gzip.open(c, "rt", encoding="utf-8", errors="replace") as f:
            r = csv.reader(f, delimiter="\t")
            header = next(r)
            it = header.index("gtdb_taxonomy")
            for v in r:
                if rank(v[it], "p") in target:
                    gs.append(dict(zip(header, v)))
        print(f"  lido: {os.path.basename(c)}", flush=True)
    missing = [x for x in ("checkm2_completeness", "checkm2_contamination",
                          "contig_count", "n50_contigs", "longest_contig",
                          "ssu_count", "ssu_length", "trna_aa_count",
                          "ncbi_bioproject") if gs and x not in gs[0]]
    if missing:
        print(f"  WARNING: columns missing from the metadata: {missing}")
    return gs


# ---------------------------------------------------------------------- NCBI
class NCBI:
    def __init__(self, cache):
        self.path, self.d, self.failures = cache, {}, 0
        if os.path.exists(cache):
            try:
                with open(cache, encoding="utf-8") as f:
                    self.d = json.load(f)
            except ValueError:
                pass

    def salvar(self):
        with open(self.path + ".tmp", "w", encoding="utf-8") as f:
            json.dump(self.d, f)
        os.replace(self.path + ".tmp", self.path)

    def pedir(self, prog, **par):
        par.update(tool="checa_tipos_seqcode")
        k = prog + "?" + urllib.parse.urlencode(sorted(par.items()))
        if k in self.d:
            return self.d[k]
        for i in range(7):
            try:
                with urllib.request.urlopen(
                        EUT + prog, data=urllib.parse.urlencode(par).encode(),
                        timeout=90) as r:
                    t = r.read().decode("utf-8", "replace")
                if par.get("retmode") == "json":
                    json.loads(t)
                time.sleep(0.4)
                self.d[k] = t
                return t
            except (urllib.error.URLError, OSError, ValueError):
                time.sleep(1.5 * (i + 1))
        self.failures += 1
        return None

    def ids(self, db, termo, n=200):
        t = self.pedir("esearch.fcgi", db=db, term=termo, retmode="json",
                       retmax=n)
        return json.loads(t)["esearchresult"].get("idlist", []) if t else None


def batches(x, n):
    x = list(x)
    return [x[i:i + n] for i in range(0, len(x), n)]


def montagens(nc, accs):
    """accession -> cobertura, depositante, data, biosample."""
    out = {}
    for l in batches(accs, 40):
        ids = nc.ids("assembly", " OR ".join(
            f'"{a}"[Assembly Accession]' for a in l))
        if not ids:
            continue
        t = nc.pedir("esummary.fcgi", db="assembly", id=",".join(ids),
                     retmode="json")
        if not t:
            continue
        r = json.loads(t).get("result", {})
        for u in r.get("uids", []):
            d = r[u]
            info = dict(cob=as_float(re.sub(r"[^\d.]", "", str(d.get("coverage")))),
                        quem=d.get("submitterorganization", ""),
                        data=str(d.get("asmreleasedate_genbank")
                                 or d.get("submissiondate", ""))[:10],
                        bs=d.get("biosampleaccn", ""),
                        bsid=str(d.get("biosampleid", "")))
            for a in {d.get("assemblyaccession", ""),
                      (d.get("synonym") or {}).get("genbank", ""),
                      (d.get("synonym") or {}).get("refseq", "")}:
                if a:
                    out[a.split(".")[0][4:]] = info
    return out


EMPTY_VALUES = {"", "none", "na", "n/a", "missing", "not applicable", "not collected",
         "not provided", "unknown", "unspecified"}


def biossamples(nc, uids):
    out = {}
    for l in batches(sorted(u for u in uids if u), 50):
        t = nc.pedir("efetch.fcgi", db="biosample", id=",".join(l),
                     retmode="xml")
        if not t:
            continue
        for b in ET.fromstring(t).iter("BioSample"):
            at = {}
            for a in b.iter("Attribute"):
                v = " ".join((a.text or "").split())
                if v.lower() not in EMPTY_VALUES:
                    for n in ("harmonized_name", "attribute_name"):
                        if a.get(n):
                            at.setdefault(a.get(n).lower().replace(" ", "_"), v)
            txt = " ".join(at.values()) + " " + " ".join(
                (p.text or "") for p in b.iter("Paragraph"))
            pais = sorted(set(re.findall(r"\bSAM(?:N|EA|D)\d+", txt))
                          - {b.get("accession")})
            org = b.find(".//Organism")
            amb = [at[x] for x in (
                "isolation_source", "env_medium", "env_local_scale",
                "env_broad_scale", "environment_(material)",
                "environment_(feature)", "environment_(biome)",
                "metagenome_source", "metagenomic_source", "host")
                if x in at]
            out[b.get("accession")] = dict(
                amb=" / ".join(dict.fromkeys(amb))
                or (org.get("taxonomy_name", "") if org is not None else ""),
                pais=pais, local=at.get("geo_loc_name", ""),
                ll=at.get("lat_lon", ""))
    return out


def tem_sra(nc, bs, pais, bp):
    """As leituras estao no SRA? sample > source sample > project > none."""
    if bs:
        r = nc.ids("sra", f'"{bs}"[BioSample]', 1)
        if r:
            return "sample"
    if pais:
        r = nc.ids("sra", " OR ".join(f'"{p}"[BioSample]' for p in pais[:40]), 1)
        if r:
            return "source_sample"
    if bp and bp.lower() != "none":
        r = nc.ids("sra", f'"{bp}"[BioProject]', 1)
        if r:
            return "project"
        if r is None:
            return "query_failed"
    return "not_found"


ENVIRONMENTS = [
    ("hydrothermal/hot spring", r"hydrotherm|hot spring|geotherm|thermal|vent\b"),
    ("cold seep/mud volcano", r"seep|mud volcano|methane"),
    ("hypersaline/soda", r"saline|soda|brine|\bsalt|\bsalar\b"),
    ("mangrove/estuary/coastal", r"mangrove|estuar|coast|intertidal|mudflat|"
                                 r"tidal|marsh|bay\b"),
    ("groundwater/subsurface", r"groundwater|ground water|aquifer|subsurface|"
                               r"borehole|\bmine\b|cave|deep biosphere"),
    ("host-associated", r"gut|feces|faec|rumen|sponge|host|intestin|cecum"),
    ("bioreactor/wastewater", r"sludge|reactor|digest|wastewater|sewage|"
                              r"compost|landfill"),
    ("freshwater", r"fresh\s?water|river|lake|stream|creek|pond|reservoir|"
                   r"wetland|peat|\bbog|spring"),
    ("marine", r"marine|\bsea\b|ocean|seawater|trench|hadal"),
    ("soil", r"soil|paddy|permafrost|rhizosphere"),
    ("sediment, unspecified", r"sediment"),
    ("microbial mat", r"microbial mat"),
    ("aquatic, unspecified", r"aquatic|\bwater")]


def environment(s):
    s = s.lower()
    if s.strip() in EMPTY_VALUES:
        return "not stated"
    for n, p in ENVIRONMENTS:
        if re.search(p, s):
            return n
    return "other"


# ---------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--phyla", nargs="*", default=PHYLA)
    ap.add_argument("--meta", nargs="*", help="GTDB metadata files")
    ap.add_argument("--out", default=os.path.join(_data(),
                                                    "01_type_check"))
    a = ap.parse_args()
    if not a.meta and not os.path.isdir(DATA_ROOT):
        sys.exit(f"ERROR: the data directory is not set at {DATA_ROOT}")
    metas = a.meta or [x for x in map(achar_meta, (
        "bac120_metadata.tsv.gz", "ar53_metadata.tsv.gz")) if x]
    if not metas:
        sys.exit("ERROR: metadata do GTDB not found no HD.")
    os.makedirs(a.out_dir, exist_ok=True)

    print("[1/3] Metadata do GTDB")
    if not a.meta and len(metas) < 2:
        print("  WARNING: only one of the two metadata files was found; missing "
              "bacterias ou arqueias")
    gs = ler_metadata(metas, a.phyla)
    if not gs:
        sys.exit("ERROR: no genome from those phyla; check the codes.")
    for g in gs:
        tax = g["gtdb_taxonomy"]
        g["p"], g["sp"] = rank(tax, "p"), rank(tax, "s")
        g["acc"] = re.sub(r"^(RS|GB)_", "", g["accession"])
        g["k"] = g["acc"].split(".")[0][4:]
        co, ct = (as_float(g.get("checkm2_completeness"), 0),
                  as_float(g.get("checkm2_contamination"), 100))
        g["co"], g["ct"] = co, ct
        g["hq"] = co > MIN_COMP and ct < MAX_CONT
        ref = 1470 if rank(tax, "d") == "Archaea" else 1540
        g["ssu"] = as_float(g.get("ssu_length"), 0) or 0
        g["ssu_ok"] = g["ssu"] >= MIN_SSU * ref
    hq = [g for g in gs if g["hq"]]
    print(f"  {len(gs)} genomes in {len({g['p'] for g in gs})} phyla; "
          f"{len(hq)} meet completeness and contamination")

    print("[2/3] NCBI: environment, coverage, depositor and reads", flush=True)
    nc = NCBI(os.path.join(a.out_dir, "ncbi_cache.json"))
    asm = montagens(nc, [g["acc"] for g in hq])
    bios = biossamples(nc, {x["bsid"] for x in asm.values()})
    # a MAG's environment is usually only on the source sample
    origem = sorted({p for b in bios.values() if not b["amb"] or
                     "metagenome" in b["amb"].lower() for p in b["pais"][:3]})
    ids = []
    for l in batches(origem, 40):
        ids += nc.ids("biosample", " OR ".join(f'"{x}"[Accession]' for x in l)) \
            or []
    if ids:
        for k, v in biossamples(nc, ids).items():
            bios.setdefault(k, v)
    nc.salvar()
    for i, g in enumerate(hq, 1):
        m = asm.get(g["k"], {})
        bs = m.get("bs") or g.get("ncbi_biosample", "")
        b = bios.get(bs, {})
        source = g.get("ncbi_isolation_source", "")
        source = "" if source.lower() in EMPTY_VALUES else source
        amb = " / ".join(x for x in dict.fromkeys(
            [source, b.get("amb", "")]
            + [bios.get(p, {}).get("amb", "") for p in b.get("pais", [])[:3]])
            if x)
        g.update(cob=m.get("cob"), quem=m.get("quem")
                 or g.get("ncbi_submitter", ""), data=m.get("data", ""),
                 bs=bs, amb=amb, cat=environment(amb),
                 local=next((x for x in (b.get("local", ""),
                             g.get("ncbi_country", "")) if x.lower()
                             not in EMPTY_VALUES), ""),
                 sra=tem_sra(nc, bs, b.get("pais", []),
                             g.get("ncbi_bioproject", "")))
        rec = [(as_float(g.get("trna_aa_count"), 0) or 0) >= MIN_TRNA,
               (as_float(g.get("contig_count"), 1e9)) < MAX_CONTIGS,
               (as_float(g.get("n50_contigs"), 0)) > MIN_N50,
               (as_float(g.get("longest_contig"), 0)) > MIN_MAIOR,
               (g["cob"] or 0) >= MIN_COVERAGE]
        g["nrec"] = sum(rec)
        g["raw"] = g["sra"] in ("sample", "source_sample", "project")
        g["nivel"] = ("A" if g["ssu_ok"] and g["raw"] and g["nrec"] >= 4 else
                      "B" if g["ssu"] > 0 and g["raw"] else
                      "C" if g["raw"] else "D")
        if i % 25 == 0:
            nc.salvar()
            print(f"  {i}/{len(hq)}", flush=True)
    nc.salvar()

    print("[3/3] Tables", flush=True)
    hq.sort(key=lambda g: (a.phyla.index(g["p"]), g["nivel"], -g["nrec"],
                           -(g["co"] - 5 * g["ct"])))
    header = ["phylum", "tier", "accession", "species", "class", "order", "family",
           "genus", "completeness", "contamination", "genome_size", "gc_percent",
           "contigs", "n50", "longest_contig", "16S_length", "16S_silva",
           "tRNA_amino_acids", "coverage", "recommendations_met_of_5",
           "raw_reads_in_SRA", "environment", "environment_text", "location",
           "bioproject", "biosample", "submitter", "release_date"]
    with open(os.path.join(a.out_dir, "type_candidates.tsv"), "w", newline="",
              encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for g in hq:
            t = g["gtdb_taxonomy"]
            w.writerow([g["p"], g["nivel"], g["acc"], g["sp"], rank(t, "c"),
                        rank(t, "o"), rank(t, "f"), rank(t, "g"), g["co"],
                        g["ct"], g.get("genome_size", ""),
                        g.get("gc_percentage", ""), g.get("contig_count", ""),
                        g.get("n50_contigs", ""), g.get("longest_contig", ""),
                        int(g["ssu"]), g.get("ssu_silva_taxonomy", ""),
                        g.get("trna_aa_count", ""),
                        "" if g["cob"] is None else g["cob"], g["nrec"],
                        g["sra"], g["cat"], g["amb"], g["local"],
                        g.get("ncbi_bioproject", ""), g["bs"], g["quem"],
                        g["data"]])

    print("\n=== SUMMARY ===")
    print("Genome tier: A = meets every requirement, 16S > 75% and 4+ of the 5 "
          "recommendations;\nB = required met, with a partial 16S or a weaker "
          "weak; C = no 16S; D = reads not found in the SRA\n")
    print(f"{'phylum':<11}{'gen.':>5}{'HQ':>4}{'sppHQ':>6}{'ord':>4}{'fam':>4}"
          f"{'gen':>4}{'BioP':>5}{'A':>4}{'B':>4}{'C':>4}{'D':>4}  situacao")
    sit = {}
    for p in a.phyla:
        t = [g for g in gs if g["p"] == p]
        h = [g for g in hq if g["p"] == p]
        if not t:
            print(f"{p:<11} absent do metadata")
            continue
        n = Counter(g["nivel"] for g in h)
        bp = len({g.get("ncbi_bioproject") for g in t})
        s = ("PRONTO" if n["A"] and bp >= 2 else
             "POSSIVEL" if n["A"] or n["B"] else
             "NO 16S" if n["C"] else "no")
        sit[p] = s
        u = lambda l: len({rank(g["gtdb_taxonomy"], l) for g in t})
        print(f"{p:<11}{len(t):>5}{len(h):>4}{len({g['sp'] for g in h}):>6}"
              f"{u('o'):>4}{u('f'):>4}{u('g'):>4}{bp:>5}{n['A']:>4}{n['B']:>4}"
              f"{n['C']:>4}{n['D']:>4}  {s}")
    print("\nBest type genome of each phylum:")
    for p in a.phyla:
        h = [g for g in hq if g["p"] == p]
        if not h:
            continue
        g = h[0]
        cob = "?" if g["cob"] is None else f"{g['cob']:g}x"
        print(f"  {p} [{g['nivel']}] {g['acc']} | {g['sp']} | "
              f"{g['co']:.1f}/{g['ct']:.1f}% | {g.get('contig_count', '?')} "
              f"contigs | 16S {int(g['ssu'])} pb | tRNA "
              f"{g.get('trna_aa_count', '?')}/20 | cob. {cob}\n"
              f"      {g['cat']} | {g['local'] or 'local not reported'} | SRA: "
              f"{g['sra']} | {g['quem'][:60]} ({g['data']})")
    print("\nEnvironments of the HQ genomes:")
    for p in a.phyla:
        h = [g for g in hq if g["p"] == p]
        if h:
            c = Counter(g["cat"] for g in h)
            print(f"  {p}: " + ", ".join(f"{k} {v}" for k, v in c.most_common()))
    print("\nWho deposited the most HQ genomes (to check whether a paper is already coming):")
    for (q, b), v in Counter((g["quem"][:60], g.get("ncbi_bioproject", ""))
                             for g in hq).most_common(8):
        print(f"  {v:>3}  {b}  {q}")
    k = sum(s == "PRONTO" for s in sit.values())
    pos = sum(s == "POSSIVEL" for s in sit.values())
    v = ("PROCEED: a paper on several phyla" if k >= 5 else
         "SMALLER: a paper on a few phyla" if k >= 3 else
         "DOES NOT SUPPORT the joint paper")
    print(f"\nCutoffs: 5 or more READY = proceed; 3 or 4 = a smaller paper; fewer = "
          f"does not support it.\nDONE: {k} | POSSIVEL: {pos}\nVEREDITO: {v}")
    if nc.failures:
        print(f"WARNING: {nc.failures} consultas ao NCBI failed; run it again "
              "to finish (the cache is kept).")
    print(f"\nSaida: {a.out_dir}")
    print("=== TERMINADO: checa_tipos_seqcode.py ===")


if __name__ == "__main__":
    main()
