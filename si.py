"""Download the supplementary files of cached papers.

Several papers report their binding constants only in a supplementary table.
PMC serves those files under /articles/instance/<id>/bin/<name>, which is not
the path the article XML gives, so the article page has to be read for the
real links.

Writes si/<pmid>/<filename>. Run: python si.py <pmid> [...]
"""
import os
import re
import sys
import time
import urllib.request

ART = "https://pmc.ncbi.nlm.nih.gov/articles/%s/"
BIN = re.compile(r'href="(/articles/instance/\d+/bin/[^"]+)"')
UA = {"User-Agent": "quadbind-curation/0.1 (literature curation)"}
OUT = "si"


def get(url, tries=4):
    delay = 2
    for attempt in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read()
        except Exception as exc:
            if attempt == tries - 1:
                raise
            print("   retry in %ds (%s)" % (delay, exc), file=sys.stderr)
            time.sleep(delay)
            delay *= 2


def pmcid_of(pmid, path="sources.tsv"):
    with open(path, encoding="utf-8") as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        i, j = cols.index("pubmed"), cols.index("pmcid")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[i] == pmid:
                return f[j]
    return ""


def links(html):
    """Supplementary file URLs, de-duplicated and in page order."""
    out = []
    for m in BIN.finditer(html.decode("utf-8", "replace")):
        u = "https://pmc.ncbi.nlm.nih.gov" + m.group(1)
        if u not in out:
            out.append(u)
    return out


def selftest():
    h = (b'<a href="/articles/instance/7145684/bin/a.pdf">x</a>'
         b'<a href="/articles/instance/7145684/bin/a.pdf">dup</a>'
         b'<a href="/articles/PMC7145684/pdf/main.pdf">main</a>')
    got = links(h)
    assert len(got) == 1 and got[0].endswith("/bin/a.pdf"), got
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    for pmid in sys.argv[1:]:
        pmcid = pmcid_of(pmid)
        if not pmcid:
            print("%s: not in sources.tsv" % pmid, file=sys.stderr)
            continue
        d = os.path.join(OUT, pmid)
        os.makedirs(d, exist_ok=True)
        urls = links(get(ART % pmcid))
        print("%s (%s): %d supplementary file(s)" % (pmid, pmcid, len(urls)))
        for u in urls:
            name = u.rsplit("/", 1)[-1]
            path = os.path.join(d, name)
            if not os.path.exists(path):
                open(path, "wb").write(get(u))
                time.sleep(0.5)
            print("   %8d  %s" % (os.path.getsize(path), path))


if __name__ == "__main__":
    main()
