"""Find which worklist papers can actually be read, and cache the ones that can.

Reading 52 papers by hand is only worth planning once you know how many are
behind a paywall. This resolves every PMID to a PMC ID, asks efetch for the
full text, and caches whatever comes back under fulltext/.

Europe PMC would be the obvious source but its REST endpoint is returning 503;
NCBI's ID converter and efetch are up, so this uses those.

Writes sources.tsv and fulltext/<pmid>.xml. Run: python fulltext.py
"""
import json
import os
import sys
import time
import urllib.parse
import urllib.request

IDCONV = "https://pmc.ncbi.nlm.nih.gov/tools/idconv/api/v1/articles/"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
TOOL = {"tool": "quadbind", "email": "quadbind@example.org"}
CACHE = "fulltext"


def fetch(url, tries=5):
    delay = 2
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except Exception as exc:
            if attempt == tries - 1:
                raise
            print("   retry in %ds (%s)" % (delay, exc), file=sys.stderr)
            time.sleep(delay)
            delay = min(delay * 2, 30)


def worklist(path="extraction_worklist.tsv"):
    rows = []
    with open(path, encoding="utf-8") as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        ci = {c: i for i, c in enumerate(cols)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(cols):
                rows.append({c: f[ci[c]] for c in cols})
    return rows


def pmcids(pmids):
    """PMID -> PMC ID, for those PMC holds at all."""
    out = {}
    for i in range(0, len(pmids), 100):
        chunk = pmids[i:i + 100]
        q = dict(TOOL, ids=",".join(chunk), format="json")
        data = json.loads(fetch(IDCONV + "?" + urllib.parse.urlencode(q)))
        for rec in data.get("records", []):
            if rec.get("pmcid"):
                out[str(rec.get("pmid") or rec.get("requested-id"))] = rec["pmcid"]
        time.sleep(0.4)
    return out


def body_len(xml):
    """Length of the <body>, so a bare abstract-only record scores ~0.

    PMC returns a valid record for paywalled articles too -- front matter only.
    Without this check every paper looks retrievable.
    """
    s = xml.decode("utf-8", "replace")
    a, b = s.find("<body"), s.rfind("</body>")
    return b - a if a != -1 and b > a else 0


def selftest():
    assert body_len(b"<article><front/></article>") == 0
    assert body_len(b"<article><body><p>hello there</p></body></article>") > 10
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    os.makedirs(CACHE, exist_ok=True)
    rows = worklist()
    pmids = [r["pubmed"] for r in rows if r["pubmed"]]
    print("worklist papers: %d (%d with a PMID)" % (len(rows), len(pmids)),
          file=sys.stderr)

    mapping = pmcids(pmids)
    print("in PMC: %d" % len(mapping), file=sys.stderr)

    full = 0
    with open("sources.tsv", "w", encoding="utf-8") as fh:
        fh.write("rank\tpubmed\tpmcid\tbody_chars\tstatus\tdoi\tjournal\tyear"
                 "\tchemotypes_to_extract\ttitle\n")
        for r in rows:
            pmid, pmcid, n = r["pubmed"], mapping.get(r["pubmed"], ""), 0
            if pmcid:
                path = os.path.join(CACHE, pmid + ".xml")
                if os.path.exists(path):
                    xml = open(path, "rb").read()
                else:
                    q = dict(TOOL, db="pmc", id=pmcid.replace("PMC", ""),
                             rettype="xml", retmode="xml")
                    xml = fetch(EFETCH + "?" + urllib.parse.urlencode(q))
                    open(path, "wb").write(xml)
                    time.sleep(0.4)
                n = body_len(xml)
            status = "full_text" if n > 2000 else ("in_pmc_no_body" if pmcid
                                                   else "not_in_pmc")
            full += status == "full_text"
            fh.write("\t".join(str(x) for x in [
                r["rank"], pmid, pmcid, n, status, r["doi"], r["journal"],
                r["year"], r["chemotypes_to_extract"], r["title"]]) + "\n")
            print("  %-4s %-12s %-12s %7d %s" % (r["rank"], pmid, pmcid, n, status),
                  file=sys.stderr)

    print("\nreadable here (full text cached): %d / %d" % (full, len(rows)))
    print("wrote sources.tsv and %s/" % CACHE)


if __name__ == "__main__":
    main()
