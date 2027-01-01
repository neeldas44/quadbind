"""PAPER.md -> a submission .docx, with the standard library only.

Neither pandoc nor LibreOffice is installed here, and a .docx is just a ZIP of
XML, so this writes the XML. It covers exactly the markdown PAPER.md uses --
h1-h3, paragraphs, tables, bullets, numbered items with indented
continuations, block quotes, rules, and inline bold/italic/code -- and nothing
else; anything unrecognised is emitted as plain text rather than silently
dropped.

Two deliberate choices:

  * List numbers are written literally, not with Word's auto-numbering. The
    manuscript refers to its own items by number ("limitation 11", "section 5
    item 8"), and auto-numbering would renumber them if an item were ever
    inserted. Literal numbers cannot drift away from the cross-references.
  * The editorial matter is dropped: the draft header, the note on the title,
    and the section headed "Writing notes, not for the manuscript". They are
    notes to the author, and this file is the one that gets submitted.

Two files are written, from the one source:

  QuadBind.docx          figures collected in a "Figures" section at the end,
                         which is the layout most journals ask for at
                         submission.
  QuadBind-reading.docx  each figure at the point in the text that first
                         cites it, which is the layout a human reads.

The second is built from the same markdown: the "## Figures" section is
dropped and each caption is emitted at its `<!--FIG n-->` marker instead, so
the two files can never carry different captions. The markers are the one
thing in the source that is placement rather than content; they are invisible
in the submission file.

Run:  python3 md2docx.py            -> both files
      python3 md2docx.py --self-test
"""
import io
import os
import re
import sys
import zipfile

SRC, OUT = "PAPER.md", "QuadBind.docx"
READING = "QuadBind-reading.docx"
SUPP_SRC = "SUPPLEMENTARY.md"
SUPP_OUT = "QuadBind-supplementary.docx"
NS = ('xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main" '
      'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
      'xmlns:wp="http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing" '
      'xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
      'xmlns:pic="http://schemas.openxmlformats.org/drawingml/2006/picture"')

EMU_IN = 914400
# US Letter with 1in margins leaves 6.5in of text. A figure laid out for
# 170mm (6.69in) must come down to that or Word will crop it at the margin.
TEXT_EMU = int(6.5 * EMU_IN)
FIGDIR = "."
_images = []            # (rel_id, filename), in the order they are placed


def png_size(path):
    """(width, height) from the IHDR chunk."""
    b = io.open(path, "rb").read(33)
    if b[:8] != b"\x89PNG\r\n\x1a\n" or b[12:16] != b"IHDR":
        raise SystemExit("%s is not a PNG" % path)
    return (int.from_bytes(b[16:20], "big"), int.from_bytes(b[20:24], "big"))


def figure_xml(stem):
    """An inline image paragraph, centred, scaled to the text width."""
    path = os.path.join(FIGDIR, stem + ".png")
    if not os.path.exists(path):
        return None
    iw, ih = png_size(path)
    cx = TEXT_EMU
    cy = int(round(cx * ih / float(iw)))
    n = len(_images) + 1
    rid = "rIdImg%d" % n
    _images.append((rid, stem + ".png", path))
    return (
        '<w:p><w:pPr><w:spacing w:before="240" w:after="60"/>'
        '<w:jc w:val="center"/></w:pPr>'
        '<w:r><w:drawing>'
        '<wp:inline distT="0" distB="0" distL="0" distR="0">'
        '<wp:extent cx="%d" cy="%d"/>'
        '<wp:effectExtent l="0" t="0" r="0" b="0"/>'
        '<wp:docPr id="%d" name="%s"/>'
        '<wp:cNvGraphicFramePr>'
        '<a:graphicFrameLocks noChangeAspect="1"/></wp:cNvGraphicFramePr>'
        '<a:graphic><a:graphicData '
        'uri="http://schemas.openxmlformats.org/drawingml/2006/picture">'
        '<pic:pic>'
        '<pic:nvPicPr><pic:cNvPr id="%d" name="%s.png"/>'
        '<pic:cNvPicPr/></pic:nvPicPr>'
        '<pic:blipFill><a:blip r:embed="%s"/>'
        '<a:stretch><a:fillRect/></a:stretch></pic:blipFill>'
        '<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="%d" cy="%d"/></a:xfrm>'
        '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr>'
        '</pic:pic></a:graphicData></a:graphic>'
        '</wp:inline></w:drawing></w:r></w:p>'
        % (cx, cy, n, stem, n, stem, rid, cx, cy))


FIGMARK = re.compile(r"^<!--FIG (\d+)-->$")


def figure_section(md):
    """{n: caption text} from the '## Figures' section, and its slice."""
    i = md.find("\n## Figures")
    if i < 0:
        return {}, None
    j = md.find("\n## ", i + 1)
    sec = md[i:j if j > 0 else len(md)]
    caps = {}
    for block in re.split(r"\n\s*\n", sec):
        b = " ".join(block.split())
        m = re.match(r"^\*\*Figure (\d+)\.\*\*", b)
        if m:
            caps[int(m.group(1))] = b
    return caps, (i, j if j > 0 else len(md))


def esc(t):
    return (t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


# ---------------------------------------------------------------- markdown --

def strip_editorial(md):
    """Drop the author's notes; return (body, what_was_dropped).

    The supplementary has no Abstract and no author notes, so there is
    nothing in front of its first heading to drop.
    """
    dropped = []
    if "\n## Abstract" not in md:
        return md, dropped
    i = md.index("\n## Abstract")
    head, body = md[:i], md[i:]
    title = head.split("\n", 1)[0]
    # The author block is the one part of the front matter that belongs in the
    # submission, so it is delimited and kept while the draft notes go. Without
    # this, everything between the title and the Abstract was dropped and the
    # built documents carried no authors at all.
    rest = head.split("\n", 1)[1] if len(head.split("\n", 1)) > 1 else ""
    authors = ""
    a = re.search(r"<!-- authors -->\n(.*?)\n<!-- end authors -->",
                  rest, re.S)
    if a:
        authors = "\n" + a.group(1).strip() + "\n"
        rest = rest[:a.start()] + rest[a.end():]
    # A lone horizontal rule between the author block and the Abstract is
    # formatting, not content: reporting it as dropped front matter named a
    # draft header and a note on the title that are no longer there.
    if rest.strip().strip("-").strip():
        dropped.append("front matter before the Abstract")
    m = re.search(r"\n## Writing notes[^\n]*\n", body)
    if m:
        dropped.append("the section 'Writing notes, not for the manuscript'")
        body = body[:m.start()]
    return title + "\n" + authors + body, dropped


# ^1^ is superscript, for affiliation markers in the author block. The
# documents use no other caret, so the pattern cannot collide with body text.
_INLINE = re.compile(r"\*\*(.+?)\*\*|(?<!\*)\*([^*\n]+?)\*(?!\*)|`([^`\n]+?)`"
                     r"|\^([^\^\n]+?)\^", re.S)


def inline(t, style=""):
    """**bold**, *italic*, `code` -> runs, nesting allowed.

    Emphasis wrapping code is common here -- "*(From `flips.py`.)*" -- and a
    flat scan marks the whole span italic and leaves the backticks in the
    text, so Word shows them. Recursing into each span fixes that; a code
    span is a leaf, since markdown does not interpret inside one.
    """
    out, i = [], 0
    for m in _INLINE.finditer(t):
        if m.start() > i:
            out.append((t[i:m.start()], style))
        if m.group(1) is not None:
            out.extend(inline(m.group(1), style + "b"))
        elif m.group(2) is not None:
            out.extend(inline(m.group(2), style + "i"))
        elif m.group(3) is not None:
            out.append((m.group(3), style + "c"))
        else:
            out.extend(inline(m.group(4), style + "s"))
        i = m.end()
    if i < len(t):
        out.append((t[i:], style))
    return [(x, "".join(sorted(set(k)))) for x, k in out if x]


def runs_xml(t):
    out = []
    for s, kind in inline(t):
        # rPr children are schema-ordered: rFonts, b, i.
        rpr = ""
        if "c" in kind:
            rpr += '<w:rFonts w:ascii="Consolas" w:hAnsi="Consolas"/>'
        if "b" in kind:
            rpr += "<w:b/>"
        if "i" in kind:
            rpr += "<w:i/>"
        if "s" in kind:
            rpr += '<w:vertAlign w:val="superscript"/>'
        out.append('<w:r><w:rPr>%s</w:rPr><w:t xml:space="preserve">%s</w:t></w:r>'
                   % (rpr, esc(s)))
    return "".join(out) or '<w:r><w:t/></w:r>'


def para(t, style=None, ind=None):
    pr = "<w:pPr>"
    if style:
        pr += '<w:pStyle w:val="%s"/>' % style
    if ind:
        pr += '<w:ind w:left="%d" w:hanging="%d"/>' % ind
    pr += "</w:pPr>"
    return "<w:p>" + pr + runs_xml(t) + "</w:p>"


def table(rows):
    """rows[0] is the header. Fixed grid: Word needs widths on both levels."""
    ncol = max(len(r) for r in rows)
    total = 9360                      # 6.5in of a Letter page, in DXA
    cw = total // ncol
    grid = "".join('<w:gridCol w:w="%d"/>' % cw for _ in range(ncol))
    body = ""
    for n, row in enumerate(rows):
        cells = ""
        for j in range(ncol):
            txt = row[j] if j < len(row) else ""
            shade = ('<w:shd w:val="clear" w:color="auto" w:fill="EEEEEE"/>'
                     if n == 0 else "")
            cells += ('<w:tc><w:tcPr><w:tcW w:w="%d" w:type="dxa"/>%s</w:tcPr>%s</w:tc>'
                      % (cw, shade, para(("**%s**" % txt) if n == 0 and txt else txt)))
        body += "<w:tr>%s</w:tr>" % cells
    return ('<w:tbl><w:tblPr><w:tblStyle w:val="Grid"/>'
            '<w:tblW w:w="%d" w:type="dxa"/>'
            '<w:tblBorders>%s</w:tblBorders></w:tblPr>'
            '<w:tblGrid>%s</w:tblGrid>%s</w:tbl>'
            % (total,
               "".join('<w:%s w:val="single" w:sz="4" w:color="999999"/>' % e
                       for e in ("top", "left", "bottom", "right", "insideH", "insideV")),
               grid, body))


def convert(md, figs=None):
    """markdown -> a list of block XML strings.

    figs is {n: caption} for the reading layout: each `<!--FIG n-->` marker
    then becomes the image followed by its caption. Left None (the submission
    layout) the markers emit nothing, and the captions stay in the Figures
    section where the markdown put them.
    """
    lines = md.split("\n")
    out, i = [], 0
    while i < len(lines):
        ln = lines[i]
        if not ln.strip():
            i += 1
            continue
        m = FIGMARK.match(ln.strip())
        if m:
            i += 1
            if figs is None:
                continue
            n = int(m.group(1))
            img = figure_xml("fig%d" % n)
            if img:
                out.append(img)
            if n in figs:
                out.append(para(figs[n], "Caption"))
            continue
        m = re.match(r"^(#{1,3}) +(.*)$", ln)
        if m:
            out.append(para(m.group(2), "Heading%d" % len(m.group(1))))
            i += 1
            continue
        if ln.strip() == "---":
            i += 1                       # a rule between sections: not printed
            continue
        if ln.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].startswith("|"):
                cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(re.fullmatch(r":?-{2,}:?", c or "-") for c in cells):
                    rows.append(cells)
                i += 1
            out.append(table(rows))
            continue
        m = re.match(r"^(\s*)([-*]|\d+\.) +(.*)$", ln)
        if m:
            marker = m.group(2)
            text = m.group(3)
            i += 1
            # indented continuation lines belong to this item
            while i < len(lines) and lines[i].startswith("   ") and lines[i].strip():
                text += " " + lines[i].strip()
                i += 1
            bullet = "\u2022" if marker in "-*" else marker
            out.append(para(bullet + "\t" + text, "ListPara", ind=(360, 360)))
            continue
        if ln.startswith(">"):
            block = []
            while i < len(lines) and lines[i].startswith(">"):
                block.append(lines[i].lstrip("> ").rstrip())
                i += 1
            out.append(para(" ".join(x for x in block if x), "Quote", ind=(720, 0)))
            continue
        block = []
        while i < len(lines) and lines[i].strip() and not re.match(
                r"^(#{1,3} |\||\s*([-*]|\d+\.) |>)", lines[i]) and lines[i].strip() != "---":
            block.append(lines[i].strip())
            i += 1
        text = " ".join(block)
        # A caption paragraph places its figure immediately above it, so the
        # image and the words that describe it cannot be separated.
        m = re.match(r"^\*\*Figure (\d+)\.\*\*", text)
        if m:
            img = figure_xml("fig" + m.group(1))
            if img:
                out.append(img)
            out.append(para(text, "Caption"))
            continue
        # A table caption sits above its table and must not be split from it.
        if re.match(r"^\*\*Table \d+\.\*\*", text):
            out.append(para(text, "TblCaption"))
            continue
        out.append(para(text))
    return out


# -------------------------------------------------------------------- docx --

STYLES = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<w:styles %s><w:docDefaults><w:rPrDefault><w:rPr>
<w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman"/><w:sz w:val="22"/>
</w:rPr></w:rPrDefault><w:pPrDefault><w:pPr>
<w:spacing w:after="120" w:line="276" w:lineRule="auto"/></w:pPr></w:pPrDefault>
</w:docDefaults>
%s
<w:style w:type="paragraph" w:styleId="ListPara"><w:name w:val="List Paragraph"/>
<w:pPr><w:spacing w:after="80"/></w:pPr></w:style>
<w:style w:type="paragraph" w:styleId="Caption"><w:name w:val="Caption"/>
<w:pPr><w:spacing w:before="0" w:after="320"/></w:pPr>
<w:rPr><w:sz w:val="20"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="TblCaption"><w:name w:val="Table Caption"/>
<w:pPr><w:keepNext/><w:spacing w:before="240" w:after="80"/></w:pPr>
<w:rPr><w:sz w:val="20"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Quote"><w:name w:val="Quote"/>
<w:pPr><w:spacing w:after="120"/></w:pPr><w:rPr><w:i/></w:rPr></w:style>
<w:style w:type="table" w:styleId="Grid"><w:name w:val="Table Grid"/></w:style>
</w:styles>""" % (NS, "".join(
    '<w:style w:type="paragraph" w:styleId="Heading%d"><w:name w:val="heading %d"/>'
    # CT_PPrBase fixes the child order: keepNext, then spacing, then
    # outlineLvl. Emitting outlineLvl early is the kind of thing Word
    # silently ignores or rejects the file over.
    '<w:pPr><w:keepNext/>'
    '<w:spacing w:before="%d" w:after="%d"/>'
    '<w:outlineLvl w:val="%d"/></w:pPr>'
    '<w:rPr><w:rFonts w:ascii="Arial" w:hAnsi="Arial"/><w:b/><w:sz w:val="%d"/></w:rPr>'
    '</w:style>' % (n, n, b, a, n - 1, s)
    for n, b, a, s in ((1, 0, 240, 32), (2, 280, 140, 26), (3, 240, 120, 23))))

CONTENT_TYPES = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
<Default Extension="xml" ContentType="application/xml"/>
<Default Extension="png" ContentType="image/png"/>
<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>
<Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>
</Types>"""

RELS = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>
</Relationships>"""

DOC_RELS = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>
%s</Relationships>"""


def document(blocks):
    # US Letter, 1in margins. docx defaults to A4, which a US journal will not want.
    sect = ('<w:sectPr><w:pgSz w:w="12240" w:h="15840"/>'
            '<w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440"/>'
            '</w:sectPr>')
    return ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
            '<w:document %s><w:body>%s%s</w:body></w:document>'
            % (NS, "".join(blocks), sect))


def build(src=SRC, out=OUT, reading=False):
    """Write one .docx. reading=True puts each figure at its marker."""
    global _images
    _images = []
    md = io.open(src, encoding="utf-8").read()
    body, dropped = strip_editorial(md)
    figs = None
    if reading:
        figs, span = figure_section(body)
        if span:
            body = body[:span[0]] + body[span[1]:]
            dropped = dropped + ["the 'Figures' section (its captions are "
                                 "placed with the figures instead)"]
        missing = [n for n in figs if ("<!--FIG %d-->" % n) not in body]
        if missing:
            raise SystemExit("no <!--FIG n--> marker for figure(s) %s" % missing)
    blocks = convert(body, figs)
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", CONTENT_TYPES)
        z.writestr("_rels/.rels", RELS)
        rels = "".join(
            '<Relationship Id="%s" Type="http://schemas.openxmlformats.org/'
            'officeDocument/2006/relationships/image" Target="media/%s"/>\n'
            % (rid, name) for rid, name, _ in _images)
        z.writestr("word/_rels/document.xml.rels", DOC_RELS % rels)
        for _rid, name, src_png in _images:
            z.write(src_png, "word/media/" + name)
        z.writestr("word/styles.xml", STYLES)
        z.writestr("word/document.xml", document(blocks))
    return out, len(blocks), dropped


def _selftest():
    assert inline("a **b** c") == [("a ", ""), ("b", "b"), (" c", "")]
    assert inline("*it* and `co`") == [("it", "i"), (" and ", ""), ("co", "c")]
    # emphasis around a code span: the code must still be a code run, and the
    # backticks must not survive into the text
    got = inline("*(From `x.py`, table `y.tsv`.)*")
    assert got == [("(From ", "i"), ("x.py", "ci"), (", table ", "i"),
                   ("y.tsv", "ci"), (".)", "i")], got
    assert all("`" not in x for x, _ in got)
    assert inline("**a `b`**") == [("a ", "b"), ("b", "bc")]
    # ** must win over *, or bold text comes out as two italics round an empty run
    assert inline("**x**") == [("x", "b")]
    assert esc("a & b <c>") == "a &amp; b &lt;c&gt;"
    # a table's alignment row is a separator, never a data row
    t = convert("| a | b |\n|---|---:|\n| 1 | 2 |")
    assert len(t) == 1 and t[0].startswith("<w:tbl")
    assert t[0].count("<w:tr>") == 2, "alignment row must be dropped"
    # a numbered item keeps its literal number, so cross-references hold
    p = convert("8. Uncorrected comparisons.")
    assert ">8.<" in p[0] or "8." in p[0]
    # continuation lines join their item rather than becoming a stray paragraph
    j = convert("1. first line\n   second line")
    assert len(j) == 1 and "second line" in j[0]
    # headings
    assert 'w:val="Heading2"' in convert("## X")[0]
    # editorial matter really is removed
    # a document with no Abstract (the supplementary) passes through whole
    _s = "# Supplementary\n\n## S1. Thing\n\nbody\n"
    assert strip_editorial(_s) == (_s, []), strip_editorial(_s)
    b, d = strip_editorial("# T\n\nnote\n\n## Abstract\n\nreal\n\n## Writing notes, x\n\nz\n")
    assert "note" not in b and "z" not in b and "real" in b and "# T" in b, b
    assert len(d) == 2, d
    # the author block survives; the draft note beside it still goes
    _au = ("# T\n\n<!-- authors -->\nA. Author^1^\n<!-- end authors -->\n"
           "\nnote\n\n## Abstract\n\nreal\n")
    b, d = strip_editorial(_au)
    assert "A. Author" in b and "note" not in b, b
    assert d == ["front matter before the Abstract"], d
    # a horizontal rule alone between the author block and the Abstract is
    # formatting and must not be reported as dropped content
    _b, _d = strip_editorial("# T\n\n<!-- authors -->\nA\n<!-- end authors -->"
                             "\n\n---\n\n## Abstract\n\nreal\n")
    assert _d == [], _d
    assert "A" in _b and "real" in _b, _b
    # a document whose only front matter IS the author block drops nothing
    b, d = strip_editorial("# T\n\n<!-- authors -->\nA^1^\n"
                           "<!-- end authors -->\n\n## Abstract\n\nreal\n")
    assert "A^1^" in b and d == [], (b, d)
    # superscript, for the affiliation markers
    assert inline("A^1^") == [("A", ""), ("1", "s")], inline("A^1^")
    assert 'w:vertAlign w:val="superscript"' in runs_xml("A^1^")
    assert "vertAlign" not in runs_xml("plain text")
    # a lone asterisk on a line is not italic: the pattern cannot span lines
    assert inline("*Corresponding author.") == [("*Corresponding author.", "")]
    # a table caption is a caption, not body text, and keeps its table with it
    tc = convert("**Table 3.** Pose recovery.")
    assert 'w:val="TblCaption"' in tc[0], tc[0]
    # the Figures section parses, and its slice is what gets removed
    caps, span = figure_section("x\n\n## Figures\n\n**Figure 2.** Cap two.\n\n"
                                "## 7. Data\n\nz\n")
    assert caps == {2: "**Figure 2.** Cap two."}, caps
    # a marker is silent in the submission layout and carries the caption in
    # the reading one -- the figure PNG need not exist for that to hold
    assert convert("<!--FIG 2-->") == []
    r = convert("<!--FIG 2-->", caps)
    # one block if fig2.png is absent, two if it is there: the caption is the
    # last either way, so the test does not depend on the figures being built
    assert r and "Cap two" in r[-1] and len(r) <= 2, r
    # the two layouts must differ in order only: same words, never more or fewer
    wa = re.findall(r"<w:t[^>]*>([^<]*)</w:t>",
                    "".join(convert("a\n\n<!--FIG 2-->\n\n## Figures\n\n"
                                    "**Figure 2.** Cap two.\n")))
    wb = re.findall(r"<w:t[^>]*>([^<]*)</w:t>",
                    "".join(convert("a\n\n<!--FIG 2-->\n", caps)))
    # ...apart from the "Figures" heading, which the reading layout has no
    # section to head. That one word is the whole difference between them.
    assert sorted(x for x in wa if x.strip() and x != "Figures") == sorted(
        x for x in wb if x.strip()), (wa, wb)
    print("md2docx self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest()
        raise SystemExit
    _selftest()
    for src, name, reading in ((SRC, OUT, False),
                               (SRC, READING, True),
                               (SUPP_SRC, SUPP_OUT, False)):
        if not os.path.exists(src):
            print("  skipped %s: %s is not there" % (name, src))
            continue
        out, n, dropped = build(src=src, out=name, reading=reading)
        print("  wrote %s: %d blocks" % (out, n))
        for d in dropped:
            print("  dropped: %s" % d)
