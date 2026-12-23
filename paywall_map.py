"""Match the PDFs in paywall/ to the papers that still need extraction.

The filenames are whatever the publisher served, so the link is the DOI printed
on page 1. Angewandte serves the same paper under two DOIs, `anie` for the
English edition and `ange` for the German one, and a download can carry either.

Writes paywall_map.tsv. Run: python paywall_map.py
"""
import os
import re
import subprocess
import sys

DIR = "paywall"
DOI = re.compile(r"10\.[0-9]{4}/[A-Za-z0-9._;()/:-]+")


def norm(doi):
    """One DOI per paper, lower-cased, with Angewandte's two editions merged."""
    d = (doi or "").lower().rstrip(".,;)")
    return d.replace("/ange.", "/anie.")


def doi_of(path):
    try:
        txt = subprocess.run(["pdftotext", "-f", "1", "-l", "2", "-raw", path, "-"],
                             capture_output=True, text=True, timeout=120,
                             errors="replace").stdout
    except (OSError, subprocess.SubprocessError):
        return ""
    m = DOI.search(txt)
    return norm(m.group(0)) if m else ""


def wanted(path="sources.tsv"):
    """doi -> (pmid, chemotypes, title) for every paper still unread."""
    rows = [l.rstrip("\n").split("\t") for l in open(path, encoding="utf-8")]
    ci = {c: i for i, c in enumerate(rows[0])}
    out = {}
    for r in rows[1:]:
        if r[ci["status"]] != "full_text" and r[ci["pubmed"]]:
            out[norm(r[ci["doi"]])] = (r[ci["pubmed"]],
                                       r[ci["chemotypes_to_extract"]],
                                       r[ci["title"]])
    return out


def selftest():
    assert norm("10.1002/ANGE.201702135") == "10.1002/anie.201702135"
    assert norm("10.1021/ja109767y.") == "10.1021/ja109767y"
    assert norm("") == ""
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    want = wanted()
    found, seen = {}, {}
    for f in sorted(os.listdir(DIR)):
        if not f.lower().endswith(".pdf"):
            continue
        d = doi_of(os.path.join(DIR, f))
        if d in seen:
            print("duplicate of %s: %s" % (seen[d], f))
            continue
        seen[d] = f
        if d in want:
            found[d] = f

    with open("paywall_map.tsv", "w", encoding="utf-8") as fh:
        fh.write("pubmed\tdoi\tfile\tchemotypes\ttitle\n")
        for d, f in sorted(found.items(), key=lambda kv: want[kv[0]][0]):
            pm, ch, ti = want[d]
            fh.write("%s\t%s\t%s\t%s\t%s\n" % (pm, d, f, ch, ti))

    missing = sorted(set(want) - set(found))
    extra = sorted(d for d in seen if d not in want)
    print("\nwanted %d, matched %d" % (len(want), len(found)))
    if missing:
        print("\nstill missing (%d):" % len(missing))
        for d in missing:
            print("   %-34s %s  %s" % (d, want[d][0], want[d][1]))
    if extra:
        print("\nnot on the list (%d):" % len(extra))
        for d in extra:
            print("   %-34s %s" % (d, seen[d]))
    print("\nwrote paywall_map.tsv")


if __name__ == "__main__":
    main()
