"""Check PAPER.md's citations against its reference list, APA 7 style.

Four failures this catches, all of which a reader would notice before a
referee did: a citation with no entry, an entry nothing cites, a list that is
not in alphabetical order, and the same work entered twice. It also extracts the DOIs so they can be
resolved against Crossref (refs_verify.py).

Run:  python3 refs_check.py            python3 refs_check.py --self-test
"""
import io
import re
import sys
import unicodedata

PAPER = "PAPER.md"
# An entry is a blank-line-separated block beginning "Surname, A." and
# carrying a parenthesised year. It must NOT be matched line by line: entries
# wrap, and a continuation line often begins with a capital, which made every
# wrapped author list look like a new reference.
ENTRY = re.compile(r"^([A-Z][A-Za-z\u2019'\u2010-\u2015-]+),\s")
YEAR = re.compile(r"\((\d{4}[a-z]?)\)\.")
# (Smith, 2020), (Smith & Jones, 2020), (Smith et al., 2020a), and the
# narrative form Smith et al. (2020). Semicolons separate several.
CITE = re.compile(r"\(([^()]*?\b\d{4}[a-z]?)\)|\b([A-Z][A-Za-z\u2019'-]+"
                  r"(?:\s+(?:&|and)\s+[A-Z][A-Za-z\u2019'-]+)?"
                  r"(?:\s+et\s+al\.)?)\s+\((\d{4}[a-z]?)\)")


def norm(s):
    s = unicodedata.normalize("NFKD", s)
    return "".join(c for c in s if not unicodedata.combining(c)).lower()


def split_sections(text):
    a = text.index("## 6. References")
    try:
        b = text.index("\n## ", a + 1)
    except ValueError:
        b = len(text)
    return text[:a], text[a:b]


def entries(reflist):
    """[(surname, year, full text)] for each reference block."""
    out = []
    for block in re.split(r"\n\s*\n", reflist):
        b = " ".join(block.split())
        if b.startswith("## ") or b.startswith("*("):
            continue
        m, y = ENTRY.match(b), YEAR.search(b)
        if m and y:
            out.append((m.group(1), y.group(1), b))
    return out


def citations(body):
    """[(surname, year)] for every in-text citation, parenthetical or not."""
    out = []
    for m in CITE.finditer(body):
        if m.group(1) is not None:
            for part in m.group(1).split(";"):
                part = part.strip()
                g = re.match(r"([A-Z][A-Za-z\u2019'-]+"
                             r"(?:\s+(?:&|and)\s+[A-Z][A-Za-z\u2019'-]+)?"
                             r"(?:\s+et\s+al\.)?)[,]?\s+(\d{4})", part)
                if g:
                    who = g.group(1).split()[0].rstrip(",")
                    out.append((who, g.group(2)))
                    # "Friesner et al., 2004, 2006" cites one author twice
                    for extra in re.findall(r",\s*(\d{4}[a-z]?)",
                                            part[g.end():]):
                        out.append((who, extra))
        else:
            out.append((m.group(2).split()[0], m.group(3)))
    return out


def check(path=PAPER):
    text = io.open(path, encoding="utf-8").read()
    body, reflist = split_sections(text)
    ents = entries(reflist)
    keys = {(norm(s), y) for s, y, _ in ents}
    cites = citations(body)
    bad = []
    for s, y in sorted(set(cites)):
        if (norm(s), y) not in keys:
            bad.append("cited but not in the list: %s (%s)" % (s, y))
    cited = {(norm(s), y) for s, y in cites}
    for s, y, _ in ents:
        if (norm(s), y) not in cited:
            bad.append("in the list but never cited: %s (%s)" % (s, y))
    order = [norm(s) for s, _, _ in ents]
    if order != sorted(order):
        for i in range(1, len(order)):
            if order[i] < order[i - 1]:
                bad.append("out of alphabetical order: %s before %s"
                           % (ents[i - 1][0], ents[i][0]))
    dois = re.findall(r"https://doi\.org/(\S+)", reflist)
    if len(dois) != len(ents):
        bad.append("%d entries but %d DOIs" % (len(ents), len(dois)))
    # Two entries sharing a surname and year slip past everything above: the
    # citation sets still match, and the entry and DOI counts rise together.
    # A repeated entry is a common editing accident and an obvious one to a
    # referee. Where two different works genuinely share author and year APA
    # requires 2020a / 2020b, which makes the years differ, so this cannot
    # fire on correctly formatted entries.
    seen = {}
    for sur, yr, _full in ents:
        seen[(sur, yr)] = seen.get((sur, yr), 0) + 1
    for (sur, yr), n in sorted(seen.items()):
        if n > 1:
            bad.append("the list holds %d entries for %s (%s): a repeat, or"
                       " two works needing %sa / %sb" % (n, sur, yr, yr, yr))
    return ents, sorted(set(cites)), dois, bad


def _selftest():
    doc = ("x\nSmith et al. (2020) said so, and others agreed "
           "(Jones & Lee, 1999; Smith et al., 2020).\n"
           "## 6. References\n\n"
           "Jones, A., & Lee, B. (1999). T. *J*, 1, 2. https://doi.org/10.1/a\n\n"
           "Smith, C., Doe, D., & Roe, E. (2020). U. *J*, 2, 3. https://doi.org/10.1/b\n")
    ents, cites, dois, bad = check_text(doc)
    assert len(ents) == 2, ents
    assert len(dois) == 2, dois
    assert ("Smith", "2020") in cites and ("Jones", "1999") in cites, cites
    assert bad == [], bad
    # a citation with no entry must be caught
    bad2 = check_text(doc.replace("Jones & Lee, 1999", "Nobody, 1988"))[3]
    assert any("not in the list" in b for b in bad2), bad2
    # so must an entry nothing cites
    bad3 = check_text(doc.replace("(Jones & Lee, 1999; ", "("))[3]
    assert any("never cited" in b for b in bad3), bad3
    # and a list out of order
    swapped = doc.replace("Jones, A., & Lee, B. (1999). T. *J*, 1, 2. https://doi.org/10.1/a\n\n"
                          "Smith, C., Doe, D., & Roe, E. (2020). U. *J*, 2, 3. https://doi.org/10.1/b\n",
                          "Smith, C., Doe, D., & Roe, E. (2020). U. *J*, 2, 3. https://doi.org/10.1/b\n\n"
                          "Jones, A., & Lee, B. (1999). T. *J*, 1, 2. https://doi.org/10.1/a\n")
    assert any("alphabetical" in b for b in check_text(swapped)[3])
    # a repeated entry must be caught: nothing above sees it, because the
    # citation sets still match and entries and DOIs rise together
    dup = doc + ("\nSmith, C., Doe, D., & Roe, E. (2020). U. *J*, 2, 3."
                 " https://doi.org/10.1/c\n")
    assert any("a repeat" in b for b in check_text(dup)[3]), check_text(dup)[3]
    # and a legitimate 2020a / 2020b pair must NOT be caught
    ok = ("x\nSmith et al. (2020a) said so, and others agreed "
          "(Jones & Lee, 1999; Smith et al., 2020b).\n"
          "## 6. References\n\n"
          "Jones, A., & Lee, B. (1999). T. *J*, 1, 2. https://doi.org/10.1/a\n\n"
          "Smith, C., Doe, D., & Roe, E. (2020a). U. *J*, 2, 3. https://doi.org/10.1/b\n\n"
          "Smith, C., Doe, D., & Roe, E. (2020b). V. *J*, 4, 5. https://doi.org/10.1/d\n")
    assert not any("a repeat" in b for b in check_text(ok)[3]), check_text(ok)[3]
    print("refs_check self-test ok")


def check_text(text):
    import tempfile, os
    fd, tmp = tempfile.mkstemp(suffix=".md")
    os.close(fd)
    io.open(tmp, "w", encoding="utf-8", newline="\n").write(text)
    try:
        return check(tmp)
    finally:
        os.unlink(tmp)


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest(); raise SystemExit
    _selftest()
    ents, cites, dois, bad = check()
    print("  %d reference entries, %d distinct in-text citations, %d DOIs"
          % (len(ents), len(cites), len(dois)))
    for s, y in cites:
        print("    cited: %-18s %s" % (s, y))
    if bad:
        print()
        for b in bad:
            print("  PROBLEM: %s" % b)
        raise SystemExit(1)
    print("  every citation resolves, every entry is cited, list in order,"
          " no entry twice")
