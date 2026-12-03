#!/usr/bin/env python
"""Look up each compound's chemical structure (SMILES) by name from PubChem.

sci-Plex3 names mix drug names, codes and salt forms, so each name is tried as
several candidates in turn (full name, name without salt words, the part before
the brackets, each alias inside the brackets) until PubChem answers. The largest
fragment is kept, which drops counter-ions. Results are cached, so a rerun only
queries what is still missing, and a curated table can override any name.
"""
import argparse
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request

import pandas as pd

SALTS = (r"\b(\d*\s*HCl|hydrochloride|dihydrochloride|mesylate|ditosylate|tosylate|maleate|citrate|phosphate|"
         r"sulfate|tartrate|tartaric acid|sodium|disodium|potassium|acetate|free base|hydrate|besylate|"
         r"fumarate|succinate|bromide|chloride)\b")
FIELDS = "SMILES,IsomericSMILES,CanonicalSMILES,ConnectivitySMILES"


def candidates(name):
    name = re.sub(r"\s+", " ", name.replace("?", " ")).strip()
    out = [name]
    no_salt = re.sub(r"\s+", " ", re.sub(SALTS, "", name, flags=re.I)).strip(" ,")
    out.append(no_salt)
    out.append(re.sub(r"\(.*?\)", "", no_salt).strip(" ,"))
    for inner in re.findall(r"\((.*?)\)", name):
        for alias in re.split(r"[,;]", inner):
            out.append(re.sub(SALTS, "", alias, flags=re.I).strip(" ,"))
    seen, uniq = set(), []
    for c in list(out):
        # drop leftovers of a removed salt, such as a dangling "L-" or "(+)-"
        c2 = re.sub(r"[\s,(+)\-]+$", "", re.sub(r"\s+[LD]-?[\s(+)\-]*$", "", c)).strip()
        if c2 != c:
            out.append(c2)
    for c in out:
        c = re.sub(r"\s+", " ", c).strip()
        if c.count("(") != c.count(")"):
            continue                      # unbalanced leftovers would only waste a request
        if len(c) > 1 and c.lower() not in seen:
            seen.add(c.lower())
            uniq.append(c)
    return uniq


def query_pubchem(name, timeout=20, retries=3):
    url = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
           f"{urllib.parse.quote(name, safe='')}/property/{FIELDS}/JSON")
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as r:
                p = json.load(r)["PropertyTable"]["Properties"][0]
            for k in FIELDS.split(","):
                if p.get(k):
                    return p[k], p.get("CID", "")
            return None, None
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):
                return None, None
            time.sleep(1 + 2 * attempt)
        except Exception:
            time.sleep(1 + 2 * attempt)
    return None, None


def largest_fragment(smiles):
    try:
        from rdkit import Chem
        m = Chem.MolFromSmiles(smiles)
        if m is None:
            return smiles
        return Chem.MolToSmiles(max(Chem.GetMolFrags(m, asMols=True), key=lambda f: f.GetNumHeavyAtoms()))
    except ImportError:
        return max(smiles.split("."), key=len)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--compounds", nargs="+", required=True, help="tables with a compound column")
    ap.add_argument("--curated", default="", help="optional compound/smiles overrides")
    ap.add_argument("--cache", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-report", required=True)
    args = ap.parse_args()

    names = sorted(set().union(*[set(pd.read_csv(f, sep="\t")["compound"].astype(str)) for f in args.compounds]))
    cache = {}
    try:
        c = pd.read_csv(args.cache, sep="\t").fillna("")
        cache = {r["compound"]: r for _, r in c.iterrows() if r["smiles"]}
    except (FileNotFoundError, pd.errors.EmptyDataError, KeyError):
        pass
    curated = {}
    if args.curated:
        try:
            cu = pd.read_csv(args.curated, sep="\t", comment="#")
            curated = dict(zip(cu["compound"].astype(str), cu["smiles"].astype(str)))
        except (FileNotFoundError, pd.errors.EmptyDataError):
            pass

    rows = []
    for n in names:
        if n in curated:
            rows.append({"compound": n, "smiles": largest_fragment(curated[n]), "source": "curated", "query": n})
        elif n in cache:
            r = cache[n]
            rows.append({"compound": n, "smiles": r["smiles"], "source": r.get("source", "cache"),
                         "query": r.get("query", "")})
        else:
            hit = None
            for q in candidates(n):
                smi, _ = query_pubchem(q)
                time.sleep(0.25)              # PubChem asks for no more than 5 requests a second
                if smi:
                    hit = {"compound": n, "smiles": largest_fragment(smi), "source": "pubchem", "query": q}
                    break
            rows.append(hit or {"compound": n, "smiles": "", "source": "not found", "query": ""})
            print(f"{n}: {rows[-1]['source']}", flush=True)

    out = pd.DataFrame(rows)
    out.to_csv(args.out, sep="\t", index=False)
    out.to_csv(args.cache, sep="\t", index=False)
    found = out[out.smiles != ""]
    missing = out[out.smiles == ""]
    R = ["# Compound structures", "",
         f"{len(found)} of {len(out)} compounds have a structure "
         f"({(out.source == 'pubchem').sum()} from PubChem, {(out.source == 'curated').sum()} curated, "
         f"{(out.source == 'cache').sum()} cached).", ""]
    if len(missing):
        R += [f"Not resolved ({len(missing)}); add them to the curated file to include them:", ""]
        R += [f"- {n}" for n in missing["compound"]]
    with open(args.out_report, "w") as fh:
        fh.write("\n".join(R) + "\n")
    print("\n".join(R[:4]))


if __name__ == "__main__":
    main()
