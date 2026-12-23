"""Pull the candidate affinity passages out of a cached full text.

Affinity numbers in these papers hide in three places: a results sentence, a
table cell, and the methods paragraph that gives the buffer and the K+
concentration. The buffer is as important as the number -- a dTm measured in
10 mM K+ is not comparable to one in 100 mM -- so methods text is kept too.

Run: python scan.py <pmid> [...]   (no args: every cached paper)
"""
import glob
import os
import re
import sys

CACHE = "fulltext"

# Kd / Ka / Kb / Ki / IC50 / EC50 / dTm / Tm, and the cation and buffer context.
HIT = re.compile(
    r"(K\s*[dabi]\b|K\s*_?D\b|[IE]C\s*-?\s*50|\bTm\b|melting temperat|ΔTm|DeltaTm"
    r"|delta\s*Tm|dissociation constant|binding constant|affinit|stabilis|stabiliz"
    r"|\bmM\s+KCl|\bK\s*\+|potassium|buffer|FRET|SPR|ITC|\bμM\b|\buM\b|\bnM\b)",
    re.I)
TAG = re.compile(r"<[^>]+>")
SENT = re.compile(r"(?<=[.;])\s+(?=[A-Z0-9(])")


def text_of(xml):
    s = xml.decode("utf-8", "replace")
    s = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", s, flags=re.S | re.I)
    s = s.replace("</title>", "</title>. ").replace("</td>", "</td> | ")
    s = s.replace("</tr>", "</tr>\n").replace("</p>", "</p>\n")
    s = TAG.sub(" ", s)
    s = (s.replace("&lt;", "<").replace("&gt;", ">").replace("&amp;", "&")
          .replace("&#x000b0;", "°").replace("&#x003bc;", "μ"))
    return s


def passages(xml, window=320):
    """Lines that mention a measurement, trimmed so each is readable on its own."""
    out, seen = [], set()
    for line in text_of(xml).split("\n"):
        line = " ".join(line.split())
        if len(line) < 25 or not HIT.search(line):
            continue
        for part in ([line] if len(line) < window else SENT.split(line)):
            part = part.strip()
            if len(part) >= 25 and HIT.search(part) and part not in seen:
                seen.add(part)
                out.append(part[:900])
    return out


TABLE = re.compile(r"<table-wrap\b.*?</table-wrap>", re.S | re.I)


def tables(xml):
    """Whole tables, verbatim.

    Most affinity values live in a table cell with no unit of its own -- the unit
    and the buffer are in the caption and footnote -- so a keyword scan over
    sentences misses them entirely. Dump the table and read the caption with it.
    """
    s = xml.decode("utf-8", "replace")
    return [" ".join(text_of(m.group(0).encode("utf-8")).split())
            for m in TABLE.finditer(s)]


def selftest():
    x = b"<p>The Kd was 2.1 microM in 100 mM KCl.</p><p>Nothing here at all.</p>"
    p = passages(x)
    assert any("Kd was 2.1" in s for s in p), p
    assert not any("Nothing here" in s for s in p), p
    # Markup must not glue two table cells into one word.
    assert "A | B" in text_of(b"<tr><td>A</td><td>B</td></tr>").replace("  ", " ")
    t = tables(b"<p>x</p><table-wrap><caption>Cap</caption><tr><td>1.5</td></tr>"
               b"</table-wrap>")
    assert len(t) == 1 and "Cap" in t[0] and "1.5" in t[0], t
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    argv = sys.argv[1:]
    want_tables = "--tables" in argv
    args = [a for a in argv if not a.startswith("--")] or None
    paths = ([os.path.join(CACHE, a + ".xml") for a in args] if args
             else sorted(glob.glob(os.path.join(CACHE, "*.xml"))))
    for path in paths:
        pmid = os.path.basename(path)[:-4]
        xml = open(path, "rb").read()
        if want_tables:
            t = tables(xml)
            print("\n" + "=" * 70 + "\n== PMID %s  (%d tables)\n" % (pmid, len(t)))
            for s in t:
                print(" *", s[:4000], "\n")
            continue
        p = passages(xml)
        print("\n" + "=" * 70 + "\n== PMID %s  (%d passages)\n" % (pmid, len(p)))
        for s in p:
            print(" -", s)


if __name__ == "__main__":
    main()
