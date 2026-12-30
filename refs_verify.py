"""Resolve every DOI in PAPER.md against Crossref and compare the record.

refs_check.py proves the citations and the list agree with each other. That
says nothing about whether a reference is real, or whether its year, journal,
volume or pages are right -- the failure mode where a plausible-looking entry
has been written from memory. This fetches the registered record for each DOI
and compares it field by field.

Nothing about the user or the project is sent: the request carries a generic
client name and the DOI, which is public bibliographic data.

Run:  python3 refs_verify.py              writes refs_verified.tsv
      python3 refs_verify.py --self-test
"""
import io
import json
import re
import sys
import time
import unicodedata
import urllib.error
import urllib.request

import refs_check

OUT = "refs_verified.tsv"
UA = "QuadBind-reference-check/1.0 (bibliographic verification; stdlib urllib)"
API = "https://api.crossref.org/works/"


def norm(s):
    """Lowercase, strip accents and markup, collapse punctuation and spacing.

    Crossref stores some titles with inline markup -- the MYC in
    Siddiqui-Jain et al. is "<i>MYC</i>" across three lines -- so a tag-blind
    comparison reports a mismatch on a reference that is correct.
    """
    s = re.sub(r"<[^>]+>", " ", s or "")
    s = unicodedata.normalize("NFKD", s)
    s = "".join(c for c in s if not unicodedata.combining(c))
    s = s.replace("\u2010", "-").replace("\u2011", "-").replace("\u2013", "-")
    s = s.replace("\u2014", "-").replace("\u2019", "'")
    s = re.sub(r"[^a-z0-9]+", " ", s.lower())
    return " ".join(s.split())


def parse_entry(block):
    """Pull the fields out of one APA entry."""
    doi = re.search(r"https://doi\.org/(\S+)", block)
    year = re.search(r"\((\d{4}[a-z]?)\)\.", block)
    rest = block[year.end():] if year else block
    # title runs to the first ". *" that opens the italic journal name
    t = re.match(r"\s*(.+?)\.\s*\*", rest, re.S)
    journal = re.search(r"\*([^*]+)\*,", rest)
    vol = re.search(r"\*,\s*\*(\d+)\*", rest)
    issue = re.search(r"\*\d+\*\((\w+)\)", rest)
    pages = re.search(r"\)?,\s*([A-Za-z]?\d+(?:[\u2013-][A-Za-z]?\d+)?)\.\s*https", rest)
    return {
        "doi": doi.group(1).rstrip(".") if doi else "",
        "year": year.group(1) if year else "",
        "title": t.group(1).strip() if t else "",
        "journal": journal.group(1).strip() if journal else "",
        "volume": vol.group(1) if vol else "",
        "issue": issue.group(1) if issue else "",
        "pages": pages.group(1) if pages else "",
    }


def fetch(doi, timeout=30):
    req = urllib.request.Request(API + urllib.parse.quote(doi),
                                 headers={"User-Agent": UA,
                                          "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as fh:
        return json.loads(fh.read().decode("utf-8"))["message"]


def compare(mine, rec):
    """[(field, mine, registered)] for every field that disagrees."""
    bad = []
    got_title = (rec.get("title") or [""])[0]
    if norm(mine["title"]) != norm(got_title):
        bad.append(("title", mine["title"], got_title))
    # the registered year may be print or online; accept either
    years = set()
    for k in ("published-print", "published-online", "issued", "created"):
        dp = (rec.get(k) or {}).get("date-parts") or [[None]]
        if dp and dp[0] and dp[0][0]:
            years.add(str(dp[0][0]))
    if mine["year"].rstrip("abc") not in years:
        bad.append(("year", mine["year"], "/".join(sorted(years))))
    got_j = (rec.get("container-title") or [""])[0]
    if mine["journal"] and norm(mine["journal"]) != norm(got_j):
        bad.append(("journal", mine["journal"], got_j))
    for key, fld in (("volume", "volume"), ("issue", "issue")):
        if mine[key] and rec.get(fld) and mine[key] != str(rec[fld]):
            bad.append((key, mine[key], str(rec[fld])))
    if mine["pages"] and rec.get("page"):
        if norm(mine["pages"]) != norm(rec["page"]):
            bad.append(("pages", mine["pages"], rec["page"]))
    return bad


def first_author(rec):
    for a in rec.get("author") or []:
        if a.get("sequence") == "first" or a is (rec.get("author") or [None])[0]:
            return a.get("family", "")
    return ""


def _selftest():
    e = ("Trott, O., & Olson, A. J. (2010). AutoDock Vina: Improving the speed "
         "and accuracy of docking with a new scoring function, efficient "
         "optimization, and multithreading. *Journal of Computational "
         "Chemistry*, *31*(2), 455\u2013461. https://doi.org/10.1002/jcc.21334")
    d = parse_entry(e)
    assert d["doi"] == "10.1002/jcc.21334", d
    assert d["year"] == "2010" and d["volume"] == "31" and d["issue"] == "2", d
    assert d["journal"] == "Journal of Computational Chemistry", d
    assert d["title"].startswith("AutoDock Vina: Improving"), d
    assert d["pages"] == "455\u2013461", d
    assert norm("Prote\u0301in  Data--Bank!") == "protein data bank"
    assert norm("repress c-<i>MYC</i>\n   transcription") == "repress c myc transcription"
    fake = {"title": ["AutoDock Vina: improving the speed and accuracy of "
                      "docking with a new scoring function, efficient "
                      "optimization, and multithreading"],
            "container-title": ["Journal of Computational Chemistry"],
            "issued": {"date-parts": [[2010]]}, "volume": "31", "issue": "2",
            "page": "455-461"}
    assert compare(d, fake) == [], compare(d, fake)
    fake["volume"] = "32"
    assert ("volume", "31", "32") in compare(d, fake)
    print("refs_verify self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest(); raise SystemExit
    _selftest()
    import urllib.parse
    text = io.open("PAPER.md", encoding="utf-8").read()
    _, reflist = refs_check.split_sections(text)
    ents = refs_check.entries(reflist)
    rows, problems = [], []
    for surname, year, block in ents:
        d = parse_entry(block)
        if not d["doi"]:
            problems.append("%s (%s): no DOI" % (surname, year))
            continue
        try:
            rec = fetch(d["doi"])
        except urllib.error.HTTPError as e:
            problems.append("%s (%s): DOI %s does not resolve (HTTP %d)"
                            % (surname, year, d["doi"], e.code))
            rows.append((surname, year, d["doi"], "UNRESOLVED", ""))
            continue
        except Exception as e:
            problems.append("%s (%s): %s" % (surname, year, e))
            continue
        fa = first_author(rec)
        bad = compare(d, rec)
        if fa and norm(fa) != norm(surname):
            bad.append(("first author", surname, fa))
        rows.append((surname, year, d["doi"],
                     "OK" if not bad else "MISMATCH",
                     "; ".join("%s: %r vs %r" % b for b in bad)))
        if bad:
            problems.append("%s (%s): %s"
                            % (surname, year,
                               "; ".join("%s is %r, registered %r" % b for b in bad)))
        print("  %-16s %-6s %-34s %s" % (surname, year, d["doi"],
                                         "ok" if not bad else "MISMATCH"))
        time.sleep(0.4)
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("surname\tyear\tdoi\tstatus\tdetail\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    print()
    print("  %d of %d verified against Crossref" % (
        sum(1 for r in rows if r[3] == "OK"), len(ents)))
    for pr in problems:
        print("  PROBLEM: %s" % pr)
    raise SystemExit(1 if problems else 0)
