#!/usr/bin/env python3
"""Fill in the environment of origin missing from Table S1.

Eight Delongbacteria genomes have no "Environment of origin". The value is in
each assembly's BioSample record at NCBI. This script fetches it, stores it in
figures/biosample_cache.json, and supplementary_tables.py then uses it on its
own in the next run.

Needs the network. It does not overwrite what is already in the cache; it only
adds. Safe to interrupt and restart.

Usage
  python3 scripts/environment_search.py --data-dir DIR
  python3 scripts/environment_search.py --data-dir DIR --all
  python3 scripts/environment_search.py --data-dir DIR --email you@example.org
"""
import argparse, json, os, re, sys, time, urllib.error, urllib.parse, urllib.request
import xml.etree.ElementTree as ET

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
FIG_DIR = os.path.join(DATA_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)
CACHE = os.path.join(FIG_DIR, "biosample_cache.json")
RAW = os.path.join(FIG_DIR, "biosample_raw.json")
DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/%s/dataset_report"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
# the fields supplementary_tables.py looks for, in order
FIELDS = ("isolation_source", "isolation source", "habitat",
          "env_local_scale", "local environmental context",
          "env_medium", "environmental medium",
          "env_broad_scale", "broad-scale environmental context",
          "host scientific name", "host", "project name", "description")


def fetch(url, email=None, tentativas=3):
    if email:
        url += ("&" if "?" in url else "?") + "email=" + urllib.parse.quote(email)
    for i in range(tentativas):
        try:
            req = urllib.request.Request(url, headers={
                "User-Agent": "xiabingiota-metadata/1.0 (python-urllib)"})
            with urllib.request.urlopen(req, timeout=40) as f:
                return f.read().decode("utf-8", "replace")
        except Exception as e:
            if i == tentativas - 1:
                print("      failed: %s %s" % (type(e).__name__, str(e)[:90]))
                return None
            time.sleep(2 * (i + 1))


def achata(o, out_dir, prefixo=""):
    """Find any list of {name,value} or plain dictionary in the JSON."""
    if isinstance(o, dict):
        if "name" in o and "value" in o and isinstance(o.get("name"), str):
            out_dir[o["name"].strip().lower()] = str(o["value"]).strip()
            return
        for k, v in o.items():
            if isinstance(v, (str, int, float)) and v != "":
                out_dir.setdefault(str(k).strip().lower(), str(v).strip())
            else:
                achata(v, out_dir, prefixo + k + ".")
    elif isinstance(o, list):
        for x in o:
            achata(x, out_dir, prefixo)


def por_datasets(acesso, email):
    txt = fetch(DATASETS % acesso, email)
    if not txt:
        return None, None
    try:
        d = json.loads(txt)
    except ValueError:
        return None, None
    reps = d.get("reports") or []
    if not reps:
        return None, None
    bs = (reps[0].get("assembly_info") or {}).get("biosample") or {}
    if not bs:
        return None, reps[0]
    attrs = {}
    achata(bs, attrs)
    return attrs, reps[0]


def por_eutils(acesso, email):
    """The older route, in case Datasets does not answer."""
    t = fetch(EUTILS + "esearch.fcgi?db=assembly&retmode=json&term="
             + urllib.parse.quote(acesso + "[Assembly Accession]"), email)
    if not t:
        return None
    try:
        ids = json.loads(t)["esearchresult"]["idlist"]
    except Exception:
        return None
    if not ids:
        return None
    time.sleep(0.4)
    t = fetch(EUTILS + "esummary.fcgi?db=assembly&retmode=json&id=" + ids[0], email)
    samn = None
    if t:
        m = re.search(r'"BioSampleAccn"\s*:\s*"([^"]+)"', t)
        samn = m.group(1) if m else None
    if not samn:
        return None
    time.sleep(0.4)
    t = fetch(EUTILS + "esearch.fcgi?db=biosample&retmode=json&term="
             + urllib.parse.quote(samn), email)
    try:
        bid = json.loads(t)["esearchresult"]["idlist"][0]
    except Exception:
        return None
    time.sleep(0.4)
    x = fetch(EUTILS + "efetch.fcgi?db=biosample&rettype=full&retmode=xml&id=" + bid,
             email)
    if not x:
        return None
    attrs = {"biosample": samn}
    try:
        root = ET.fromstring(x)
    except ET.ParseError:
        return None
    for a in root.iter("Attribute"):
        name = (a.get("harmonized_name") or a.get("attribute_name") or "").lower()
        if name and (a.text or "").strip():
            attrs[name] = a.text.strip()
    for t_ in root.iter("Title"):
        if (t_.text or "").strip():
            attrs.setdefault("description", t_.text.strip())
            break
    return attrs or None


def resume(attrs):
    baixo = {k.lower(): v for k, v in attrs.items()}
    for c in FIELDS:
        v = baixo.get(c)
        if v and str(v).strip().lower() not in (
                "", "na", "n/a", "missing", "not applicable", "not collected",
                "unknown", "none"):
            return c, str(v)
    return None, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--email", help="NCBI asks for a contact address for heavy use")
    ap.add_argument("--tudo", action="store_true", help="redo all")
    a, _ = ap.parse_known_args()

    s1 = os.path.join(DATA_DIR, "supplementary", "Table_S1_genomes.tsv")
    if not os.path.exists(s1):
        sys.exit("ERROR: could not find %s\n      Run supplementary_tables.py first."
                 % s1)
    rows = [l.rstrip("\n").split("\t") for l in open(s1) if l.strip()]
    header = rows[0]
    ia, ig = header.index("Accession"), header.index("Genome")
    iamb = header.index("Environment of origin") if "Environment of origin" in header else None

    cache = {}
    if os.path.exists(CACHE):
        try:
            cache = json.load(open(CACHE))
            print("cache now: %d genomes" % len(cache))
        except Exception as e:
            print("WARNING: cache ilegivel (%s); comecando do zero" % e)

    targets = []
    for l in rows[1:]:
        if len(l) <= ia:
            continue
        acesso, genome = l[ia].strip(), l[ig].strip()
        tem_amb = iamb is not None and len(l) > iamb and l[iamb].strip()
        if not acesso:
            continue
        if a.tudo or (not tem_amb and acesso not in cache):
            targets.append((genome, acesso))
    print("genomes to fetch: %d" % len(targets))
    if not targets:
        print("Nothing to do: all of them have an environment or are in the cache.")
        return

    crus, achou, vazio = {}, 0, []
    for i, (genome, acesso) in enumerate(targets, 1):
        print("%2d/%d  %-34s %s" % (i, len(targets), genome[:34], acesso))
        attrs, cru = por_datasets(acesso, a.email)
        if not attrs:
            print("      trying through eutils...")
            time.sleep(0.4)
            attrs = por_eutils(acesso, a.email)
        if cru is not None:
            crus[acesso] = cru
        if not attrs:
            vazio.append((genome, acesso, "no answer"))
            time.sleep(0.4)
            continue
        campo, value = resume(attrs)
        if value:
            print("      %s = %s" % (campo, value[:70]))
            achou += 1
        else:
            print("      BioSample found, but with no usable environment field")
            print("      campos: %s" % ", ".join(sorted(attrs)[:12]))
            vazio.append((genome, acesso, "no environment field"))
        cache[acesso] = attrs
        time.sleep(0.4)

    json.dump(cache, open(CACHE, "w"), indent=1, sort_keys=True)
    print("\nwritten: %s (%d genomes)" % (CACHE, len(cache)))
    if crus:
        json.dump(crus, open(RAW, "w"), indent=1, sort_keys=True)
        print("raw answer: %s (so that a mismatch can be checked)" % RAW)
    print("with an environment: %d of %d" % (achou, len(targets)))
    if vazio:
        print("\nno environment:")
        for g, ac, by in vazio:
            print("   %-34s %-18s %s" % (g[:34], ac, by))
        print("   -> esses provavelmente has no o campo preenchido no NCBI;")
        print("      it can be taken from the paper that deposited the genome.")
    print("\nNow run supplementary_tables.py again so that S1 uses this.")
    print("=== TERMINADO: busca_ambientes.py ===")


if __name__ == "__main__":
    main()
