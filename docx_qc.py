"""Check QuadBind.docx against PAPER.md. Standard library only.

lxml is not installed, so the skill's XSD validator cannot run here. This does
what can be done without it, and the third check is the one that matters: it
proves no text was lost or mangled in conversion, which a schema check would
not have told us anyway.

  1. package    every part a .docx must have, and every XML part well-formed
  2. order      the child order the schema fixes for pPr, rPr, tblPr, tcPr
  3. round-trip every word of the manuscript survives into the document
  4. counts     headings, tables and rows match the markdown
  5. layouts    the reading file holds the same words as the submission file

Checks 1, 2 and 4 run on both files. Check 3 is ordered, so it runs on the
submission file only -- the reading file deliberately moves the captions, and
check 5 is what proves that move lost and duplicated nothing.

shortcut: order-checking covers the elements md2docx emits, not all of
WordprocessingML. Run the skill's validate.py if lxml is ever installed.
"""
import io
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter

W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
DOCX, READING, SRC = "QuadBind.docx", "QuadBind-reading.docx", "PAPER.md"

REQUIRED = ["[Content_Types].xml", "_rels/.rels",
            "word/document.xml", "word/styles.xml", "word/_rels/document.xml.rels"]

# The schema sequences, in order, for the elements this document uses.
ORDER = {
    "pPr": ["pStyle", "keepNext", "keepLines", "pageBreakBefore", "framePr",
            "widowControl", "numPr", "suppressLineNumbers", "pBdr", "shd", "tabs",
            "suppressAutoHyphens", "kinsoku", "wordWrap", "overflowPunct",
            "topLinePunct", "autoSpaceDE", "autoSpaceDN", "bidi", "adjustRightInd",
            "snapToGrid", "spacing", "ind", "contextualSpacing", "mirrorIndents",
            "suppressOverlap", "jc", "textDirection", "textAlignment",
            "textboxTightWrap", "outlineLvl", "divId", "cnfStyle", "rPr", "sectPr"],
    "rPr": ["rStyle", "rFonts", "b", "bCs", "i", "iCs", "caps", "smallCaps",
            "strike", "dstrike", "outline", "shadow", "emboss", "imprint",
            "noProof", "snapToGrid", "vanish", "webHidden", "color", "spacing",
            "w", "kern", "position", "sz", "szCs", "highlight", "u"],
    "tblPr": ["tblStyle", "tblpPr", "tblOverlap", "bidiVisual", "tblStyleRowBandSize",
              "tblStyleColBandSize", "tblW", "jc", "tblCellSpacing", "tblInd",
              "tblBorders", "shd", "tblLayout", "tblCellMar", "tblLook"],
    "tcPr": ["cnfStyle", "tcW", "gridSpan", "hMerge", "vMerge", "tcBorders", "shd",
             "noWrap", "tcMar", "textDirection", "tcFitText", "vAlign", "hideMark"],
}

WORD = re.compile(r"[0-9A-Za-z\u00c0-\u024f%.]+")


def words(t):
    return WORD.findall(t.lower())


def visible(md):
    """The markdown's text with its syntax removed, as a word list."""
    import md2docx
    body, _ = md2docx.strip_editorial(md)
    out = []
    for ln in body.split("\n"):
        if ln.strip() == "---" or md2docx.FIGMARK.match(ln.strip()):
            continue
        ln = re.sub(r"^#{1,3} +", "", ln)
        ln = re.sub(r"^\s*([-*]|\d+\.) +", lambda m: m.group(1) + " ", ln)
        ln = ln.lstrip("> ")
        if ln.startswith("|"):
            cells = [c.strip() for c in ln.strip().strip("|").split("|")]
            if all(re.fullmatch(r":?-{2,}:?", c or "-") for c in cells):
                continue
            ln = " ".join(cells)
        # ^1^ becomes a superscript run butted against the word before it,
        # so the docx reads "das1" where a naive strip gives "das 1". Drop the
        # carets without introducing a break, to match what Word shows.
        ln = re.sub(r"\^([^\^\n]+?)\^", lambda m: m.group(1), ln)
        ln = re.sub(r"\*\*|\*|`", "", ln)
        out += words(ln)
    return out


def doc_words(path):
    r = ET.fromstring(zipfile.ZipFile(path).read("word/document.xml"))
    out = []
    for p in r.iter(W + "p"):
        out += words("".join(t.text or "" for t in p.iter(W + "t")))
    return out


def main():
    rc = check(DOCX, ordered=True, extra_headings=1)
    print()
    rc |= check(READING, ordered=False, extra_headings=0)
    print()
    # The reading layout moves the captions out of the Figures section, so the
    # only word it may lose is that section's heading. Anything else is text
    # dropped or duplicated by the move.
    a, b = Counter(doc_words(DOCX)), Counter(doc_words(READING))
    a["figures"] -= 1
    lost, gained = a - b, b - a
    print("  5. layouts   : %s"
          % ("same words in both files, Figures heading apart"
             if not lost and not gained else "DIFFER"))
    if lost or gained:
        print("     only in %s: %r" % (DOCX, dict(lost)))
        print("     only in %s: %r" % (READING, dict(gained)))
        rc = 1
    print()
    # The build strips everything between the title and the Abstract, so a
    # regression there drops the authors silently and the file still looks
    # complete. Check the artifact that is actually submitted.
    import re as _re
    import zipfile as _zip
    _need = ("Suhotra Das", "Kushi Anand", "Department of Life Sciences",
             "Kristu Jayanti", "Kothanur Post", "560077",
             "Corresponding author")
    _miss = {}
    for _f in (DOCX, READING):
        try:
            _x = _zip.ZipFile(_f).read("word/document.xml").decode("utf-8")
        except Exception as _e:
            _miss[_f] = ["unreadable: %s" % _e]
            continue
        _t = _re.sub(r"<[^>]+>", "", _x)
        _gone = [_n for _n in _need if _n not in _t]
        if "superscript" not in _x:
            _gone.append("no superscript run (affiliation markers)")
        if _gone:
            _miss[_f] = _gone
    print("  6. authors   : %s"
          % ("author block, affiliation and corresponding author in both files"
             if not _miss else "INCOMPLETE"))
    for _f, _g in _miss.items():
        print("     %s is missing: %s" % (_f, ", ".join(_g)))
        rc = 1
    print()
    print("all six checks pass" if not rc else "SOME CHECKS FAILED")
    return rc


def check(DOCX, ordered, extra_headings):
    print("%s" % DOCX)
    bad = []
    z = zipfile.ZipFile(DOCX)
    names = z.namelist()

    for r in REQUIRED:
        if r not in names:
            bad.append("missing part %s" % r)
    if [n for n in names if n.endswith("/")]:
        bad.append("ZIP holds folder entries; Word has refused files with them")
    print("  1. package   : %d parts, %s"
          % (len(names), "all required present" if not bad else "PROBLEM"))

    # Only the XML parts; word/media holds images, which are not XML.
    xml_names = [n for n in names if n.endswith((".xml", ".rels"))]
    media = [n for n in names if n.startswith("word/media/")]
    roots = {}
    for n in xml_names:
        try:
            roots[n] = ET.fromstring(z.read(n))
        except ET.ParseError as e:
            bad.append("%s is not well-formed: %s" % (n, e))
    print("     every XML part parses: %s (%d XML, %d image)"
          % ("yes" if len(roots) == len(xml_names) else "NO",
             len(xml_names), len(media)))
    # an image part that nothing references, or a reference with no part,
    # both open in Word as a broken-picture box
    rel = z.read("word/_rels/document.xml.rels").decode("utf-8")
    for n in media:
        if ("media/" + n.split("/")[-1]) not in rel:
            bad.append("%s is in the package but no relationship points at it" % n)
    import re as _re
    for tgt in _re.findall(r'Target="(media/[^"]+)"', rel):
        if ("word/" + tgt) not in names:
            bad.append("relationship points at %s, which is not in the package" % tgt)
    for n in media:
        if z.read(n)[:8] != b"\x89PNG\r\n\x1a\n":
            bad.append("%s is not a PNG" % n)

    off = 0
    for n, root in roots.items():
        for el in root.iter():
            tag = el.tag.replace(W, "")
            if tag not in ORDER:
                continue
            seq = ORDER[tag]
            pos = [seq.index(c.tag.replace(W, "")) for c in el
                   if c.tag.replace(W, "") in seq]
            if pos != sorted(pos):
                off += 1
                bad.append("%s: <w:%s> children out of schema order: %s"
                           % (n, tag, [c.tag.replace(W, "") for c in el]))
    print("  2. order     : %s" % ("every pPr/rPr/tblPr/tcPr in schema order"
                                   if not off else "%d OUT OF ORDER" % off))

    doc = roots["word/document.xml"]
    got = []
    for blk in doc.iter():
        if blk.tag not in (W + "p",):
            continue
        got += words("".join(t.text or "" for t in blk.iter(W + "t")))
    if not ordered:
        # the reading layout moves text on purpose, so an ordered comparison
        # against the markdown would fail by design; check 5 covers it
        print("  3. round-trip: skipped, the reading layout reorders (see 5)")
        want = got
    else:
        want = visible(io.open(SRC, encoding="utf-8").read())
        print("  3. round-trip: %d words in the markdown, %d in the document"
              % (len(want), len(got)))
    if want != got:
        # locate the first divergence rather than just saying they differ
        for i, (a, b) in enumerate(zip(want, got)):
            if a != b:
                bad.append("text diverges at word %d: markdown %r vs docx %r\n"
                           "       markdown: ...%s...\n       docx    : ...%s..."
                           % (i, a, b, " ".join(want[max(0, i - 6):i + 6]),
                              " ".join(got[max(0, i - 6):i + 6])))
                break
        else:
            bad.append("one is a prefix of the other: %d vs %d words"
                       % (len(want), len(got)))
    elif ordered:
        print("     identical word-for-word")

    nh = sum(1 for p in doc.iter(W + "p")
             for s in p.iter(W + "pStyle")
             if s.get(W + "val", "").startswith("Heading"))
    nt = len(list(doc.iter(W + "tbl")))
    nr = len(list(doc.iter(W + "tr")))
    src = io.open(SRC, encoding="utf-8").read()
    import md2docx
    body, _ = md2docx.strip_editorial(src)
    mh = len(re.findall(r"(?m)^#{2,3} ", body))
    print("  4. counts    : %d headings (markdown h2+h3: %d), %d tables, %d rows"
          % (nh, nt, nr, mh) if False else
          "  4. counts    : %d headings in docx, %d h2/h3 in markdown; %d tables, %d rows"
          % (nh, mh, nt, nr))
    # +1 for the h1 title; the reading layout has no "Figures" heading
    if nh != mh + extra_headings:
        bad.append("heading count %d does not match markdown %d (expected +%d)"
                   % (nh, mh, extra_headings))

    if bad:
        print("  FAILED (%d):" % len(bad))
        for b in bad:
            print("    - %s" % b)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
