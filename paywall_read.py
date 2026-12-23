"""Pull the measurement-bearing lines out of a downloaded paper.

Same job as scan.py, which reads PMC's XML, but these are PDFs: the text comes
from pdftotext and there is no table markup to key on.

Both reading orders are kept on disk. `-raw` follows the PDF's own text order
and is the one to trust for tables -- a `-layout` run once shifted a whole
column down a row and would have assigned every value to the wrong sequence.
`-layout` is still the readable one for a table that `-raw` scrambles, so this
prints raw by default and takes --layout to switch.

Run: python paywall_read.py <pmid> [--layout] [--all] [--grep PATTERN]
"""
import re
import sys

NUM = re.compile(r"\d")
HIT = re.compile(
    r"(K\s*[dabi]\b|K\s*_?D\b|\bKD\b|[IE]C\s*-?\s*50|\bT\s*m\b|melting|ΔT|∆T|DeltaT"
    r"|delta\s*T|dissociation constant|binding constant|association constant"
    r"|affinit|stabilis|stabiliz|equilibrium constant|\bM-1\b|M\s*−1|M\s*−1)",
    re.I)
COND = re.compile(
    r"(\bmM\b|\bM\s+KCl|KCl|NaCl|potassium|sodium|cacodylate|Tris|phosphate|buffer"
    r"|\bpH\b|FRET|SPR|ITC|CD\b|UV|fluorescen|titrat)", re.I)


def lines(pmid, layout=False):
    mode = "layout" if layout else "raw"
    with open("paywall_txt/%s.%s.txt" % (pmid, mode), encoding="utf-8",
              errors="replace") as fh:
        return [l.rstrip() for l in fh]


def interesting(line):
    """A sentence worth a human's eye: a measurement word and an actual number."""
    return len(line) > 8 and bool(HIT.search(line)) and bool(NUM.search(line))


def selftest():
    assert interesting("The Kd was 36 nM in 100 mM KCl")
    assert interesting("DeltaTm = 6.0 C")
    assert not interesting("Kd was not determined")      # no number
    assert not interesting("we used 100 mM KCl buffer")  # no measurement word
    assert not interesting("Tm 1")                       # too short
    assert COND.search("in 100 mM KCl") and not COND.search("the complex")
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    argv = sys.argv[1:]
    pmid = argv[0]
    layout = "--layout" in argv
    show_all = "--all" in argv
    pat = None
    if "--grep" in argv:
        pat = re.compile(argv[argv.index("--grep") + 1], re.I)
    ls = lines(pmid, layout)
    for i, l in enumerate(ls):
        if pat is not None:
            if pat.search(l):
                print("%4d| %s" % (i, l))
            continue
        if show_all or interesting(l):
            mark = "*" if COND.search(l) else " "
            print("%4d|%s %s" % (i, mark, l))


if __name__ == "__main__":
    main()
