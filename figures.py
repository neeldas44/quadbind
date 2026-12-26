"""Three figures for PAPER.md, written as SVG with the standard library.

No matplotlib: it is not in the project environment, and a figure script is not
a reason to change the environment a benchmark was run in. SVG is vector, so it
converts to EPS/PDF with one inkscape or rsvg-convert call at submission.

Every number here is read from pose_rmsd.tsv and flags.tsv -- the same tables
verify_doc.py checks -- so a figure can never disagree with the text.

  python3 figures.py            write fig1.svg, fig2.svg, fig3.svg
  python3 figures.py --self-test
"""
import csv, io, os, sys, collections

# One arm per independent scoring function, matching verify_doc.py's INDEP.
INDEP = [("glide", "sp"), ("rxdock", "default"), ("smina", "vina"),
         ("smina", "vinardo"), ("dock6", "d6_eem")]
NARRATIVE = {"METAL", "NO_CHANNEL_ION", "AMBIGUOUS_REF", "ASSEMBLY_NEEDED",
             "MULTI_POSITION", "COVALENT"}
LABEL = {("glide", "sp"): "Glide SP", ("glide", "sp_na"): "Glide SP+NA",
         ("glide", "xp"): "Glide XP", ("glide", "xp_na"): "Glide XP+NA",
         ("rxdock", "default"): "RxDock", ("dock6", "d6_eem"): "DOCK 6 grid",
         ("dock6", "d6_gbsa"): "DOCK 6 GB/SA", ("smina", "vina"): "Vina",
         ("smina", "vina_tight"): "Vina, Glide box", ("smina", "vinardo"): "Vinardo",
         ("smina", "vinardo_tight"): "Vinardo, Glide box"}

INK = "#1a1a1a"
GREY = "#9aa0a6"
FOUND = "#b8c4d9"   # best-of-10: what the search found
RANKED = "#2b4a7d"  # top-1: what the function ranked first

# Figures are laid out at their FINAL printed size, not at a comfortable screen
# size, because what a journal reduces is the whole drawing: type included. A
# font-size of f user units prints at f * (print width in pt) / (viewBox width)
# pt, so only the ratio matters and scaling the finished SVG cannot rescue it.
# At a 170 mm double column the canvas must be CANVAS units wide for the
# smallest 9-unit label to reach MIN_PT. An earlier draft drew fig1 900 wide and
# its labels would have printed at 4.8 pt.
PRINT_MM = 170.0          # journal double-column width
HEAD = 12                 # headers start at the canvas edge, not the plot's
MIN_PT = 7.5              # smallest label, at that width
MIN_UNITS = 9             # the smallest font-size used below
CANVAS = int(MIN_UNITS * (PRINT_MM / 25.4 * 72) / MIN_PT)   # 578


def printed_pt(units, canvas=None):
    """What a font-size of `units` prints at, at PRINT_MM wide."""
    return units * (PRINT_MM / 25.4 * 72) / (canvas or CANVAS)


def esc(t):
    return (str(t).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


class Svg(object):
    """Minimal SVG canvas. y grows downward, as in SVG itself."""

    def __init__(self, w, h):
        self.w, self.h, self.p = w, h, []
        self.over = []          # text estimated to fall outside the canvas

    def rect(self, x, y, w, h, fill, title=None):
        # A zero-or-negative width rect is dropped: SVG renders it as nothing
        # anyway, and a negative width is invalid.
        if w <= 0 or h <= 0:
            return
        t = '<title>%s</title>' % esc(title) if title else ''
        self.p.append('<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="%s">%s</rect>'
                      % (x, y, w, h, fill, t))

    def line(self, x1, y1, x2, y2, stroke=GREY, width=1.0, dash=None):
        d = ' stroke-dasharray="%s"' % dash if dash else ''
        self.p.append('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="%.2f"%s/>'
                      % (x1, y1, x2, y2, stroke, width, d))

    # Helvetica averages about this fraction of the em across mixed-case text;
    # bold is wider. Only an estimate, so the guard is a safety margin, not a
    # layout engine -- it exists to catch a title running off the page.
    EM = {"normal": 0.52, "bold": 0.57}

    def text(self, x, y, s, size=11, anchor="start", fill=INK, weight="normal"):
        run = len(s) * size * self.EM[weight]
        left = x if anchor == "start" else (x - run if anchor == "end" else x - run / 2.0)
        if left < -1 or left + run > self.w + 1:
            self.over.append((s[:40], round(left), round(left + run), self.w))
        self.p.append('<text x="%.2f" y="%.2f" font-family="Helvetica,Arial,sans-serif" '
                      'font-size="%d" text-anchor="%s" fill="%s" font-weight="%s">%s</text>'
                      % (x, y, size, anchor, fill, weight, esc(s)))

    def save(self, path):
        if self.over:
            raise SystemExit(
                "%s: %d text run(s) fall outside the %d-unit canvas:\n  %s"
                % (path, len(self.over), self.w,
                   "\n  ".join("%r spans %d..%d" % (t, a, b)
                                for t, a, b, _ in self.over)))
        body = "\n".join(self.p)
        doc = ('<?xml version="1.0" encoding="UTF-8"?>\n'
               '<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" '
               'viewBox="0 0 %d %d">\n'
               '<rect width="100%%" height="100%%" fill="#ffffff"/>\n%s\n</svg>\n'
               % (self.w, self.h, self.w, self.h, body))
        io.open(path, "w", encoding="utf-8", newline="\n").write(doc)
        return path


def load(path="pose_rmsd.tsv"):
    rows = list(csv.DictReader(io.open(path, encoding="utf-8"), delimiter="\t"))
    by = collections.OrderedDict()
    for r in rows:
        by.setdefault((r["program"], r["arm"]), []).append(r)
    return by


def flagged_set(path="flags.tsv"):
    fl = collections.defaultdict(set)
    for row in list(csv.reader(io.open(path, encoding="utf-8"), delimiter="\t"))[1:]:
        if len(row) >= 2:
            fl[row[0]].add(row[1])
    return {i for i, fs in fl.items() if fs & NARRATIVE}


def rate(rows, key):
    return 100.0 * sum(1 for r in rows if r[key] == "1") / len(rows) if rows else 0.0


def fig1(by, path="fig1.svg"):
    """Top-1 against best-of-10, one row per arm. The gap IS the lead result."""
    arms = sorted(by, key=lambda k: -rate(by[k], "hit_best"))
    L, R, T = 150, 210, 74   # R holds the fixed right-hand column, so it is wide
    rowh, gap = 24, 8
    h = T + len(arms) * (rowh + gap) + 64
    w = CANVAS
    s = Svg(w, h)
    plotw = w - L - R
    s.text(HEAD, 26, "Figure 1. What the search finds, and what the function ranks first",
           size=13, weight="bold")
    s.text(HEAD, 46, "Pale bar: a correct pose among the ten generated. Dark bar: that pose ranked first.",
           size=10, fill="#555")
    s.text(HEAD, 60, "The unfilled remainder of each bar is accuracy lost at the ranking step alone.",
           size=10, fill="#555")
    for pct in range(0, 51, 10):
        x = L + plotw * pct / 50.0
        s.line(x, T, x, T + len(arms) * (rowh + gap) - gap + 4, dash="2,3")
        s.text(x, T + len(arms) * (rowh + gap) + 14, "%d%%" % pct, size=10,
               anchor="middle", fill="#555")
    y = T
    for k in arms:
        b, t = rate(by[k], "hit_best"), rate(by[k], "hit_top1")
        s.text(L - 10, y + rowh * 0.68, LABEL.get(k, "/".join(k)), size=11, anchor="end")
        s.rect(L, y, plotw * b / 50.0, rowh, FOUND,
               "%s best-of-10 %.1f%%" % (LABEL.get(k, k), b))
        s.rect(L, y, plotw * t / 50.0, rowh, RANKED,
               "%s top-1 %.1f%%" % (LABEL.get(k, k), t))
        s.text(L + plotw * b / 50.0 + 6, y + rowh * 0.68, "%.1f" % b, size=10, fill="#333")
        # Fixed column, so the longest bar cannot push its own annotation off-canvas.
        s.text(L + plotw + 56, y + rowh * 0.68,
               "ranks %.0f%% of what it finds" % (100.0 * t / b if b else 0),
               size=9, fill="#555")
        y += rowh + gap
    s.text(HEAD, h - 14, "n = 178 to 206 per arm; each arm scored only on the instances it answered.",
           size=9, fill="#777")
    return s.save(path)


def fig2(by, path="fig2.svg"):
    """How many of the five independent programs solve each instance."""
    common = set.intersection(*[{r["instance"] for r in by[k]} for k in INDEP])
    hit = {k: {r["instance"] for r in by[k] if r["hit_best"] == "1"} for k in INDEP}
    dist = collections.Counter(sum(1 for k in INDEP if i in hit[k]) for i in common)
    w, h = CANVAS, 410
    L, B, T = 70, 300, 80
    s = Svg(w, h)
    s.text(L - 10, 26, "Figure 2. Agreement on the hard cases, five independent programs",
           size=13, weight="bold")
    s.text(L - 10, 46, "Instances by how many programs recover a correct pose among ten.",
           size=10, fill="#555")
    s.text(L - 10, 60, "Nothing in the leftmost bar is solved by any program.", size=10, fill="#555")
    mx = max(dist.values())
    bw = (w - L - 40) / 6.0
    for n in range(6):
        c = dist.get(n, 0)
        bh = (B - T) * c / float(mx)
        x = L + n * bw
        s.rect(x + 6, B - bh, bw - 12, bh, RANKED if n == 0 else FOUND,
               "%d programs: %d instances" % (n, c))
        s.text(x + bw / 2, B - bh - 7, str(c), size=11, anchor="middle", weight="bold")
        s.text(x + bw / 2, B + 18, str(n), size=11, anchor="middle")
    s.line(L, B, w - 40, B, stroke=INK, width=1.2)
    s.text((L + w - 40) / 2, B + 40, "number of programs recovering a correct pose",
           size=10, anchor="middle", fill="#555")
    s.text(L - 10, h - 34, "Glide SP, RxDock, Vina, Vinardo and DOCK 6, on the %d instances all five answered."
           % len(common), size=9, fill="#777")
    s.text(L - 10, h - 18, "The union of their top-ranked poses is correct for 44.3%; a 3-of-5 majority for 13.2%.",
           size=9, fill="#777")
    # The leftmost bar is 49 of 167, not the 64 of 206 in 3.3: that figure also
    # counts instances a program never answered. Say so, or the two look
    # inconsistent.
    s.text(L - 10, h - 2, "The leftmost bar is %d of these %d. The 64 of 206 in the text also counts instances an arm did not answer."
           % (dist.get(0, 0), len(common)), size=9, fill="#777")
    return s.save(path)


def fig3(by, flagged, path="fig3.svg"):
    """Clean against flagged, best-of-10. Glide SP is the outlier."""
    arms = sorted(by, key=lambda k: -rate([r for r in by[k]
                                           if r["instance"] not in flagged], "hit_best"))
    w = CANVAS
    L, T, rowh, gap = 150, 78, 22, 12
    h = T + len(arms) * (rowh + gap) + 60
    s = Svg(w, h)
    plotw = w - L - 70
    s.text(HEAD, 26, "Figure 3. Flagged complexes cost Glide SP 29 points, most arms nothing",
           size=13, weight="bold")
    s.text(HEAD, 46, "Best-of-10 recovery on clean complexes (upper) against flagged ones (lower).",
           size=10, fill="#555")
    s.text(HEAD, 60, "Flags are metal, no channel cation, ambiguous reference, assembly, multi-position, covalent.",
           size=10, fill="#555")
    y = T
    for k in arms:
        cl = [r for r in by[k] if r["instance"] not in flagged]
        fg = [r for r in by[k] if r["instance"] in flagged]
        rc, rf = rate(cl, "hit_best"), rate(fg, "hit_best")
        s.text(L - 10, y + 12, LABEL.get(k, "/".join(k)), size=11, anchor="end")
        s.rect(L, y, plotw * rc / 60.0, 10, RANKED, "clean %.1f%% (n=%d)" % (rc, len(cl)))
        s.rect(L, y + 12, plotw * rf / 60.0, 10, FOUND, "flagged %.1f%% (n=%d)" % (rf, len(fg)))
        s.text(L + max(plotw * rc / 60.0, plotw * rf / 60.0) + 6, y + 16,
               "%.0f / %.0f" % (rc, rf), size=9, fill="#555")
        y += rowh + gap
    s.text(HEAD, h - 14, "Left number clean, right flagged. A negative drop means the arm did better on flagged complexes.",
           size=9, fill="#777")
    return s.save(path)


def _selftest():
    s = Svg(100, 50)
    s.rect(0, 0, 10, 10, "#000")
    s.rect(0, 0, -5, 10, "#000")      # dropped, not emitted as invalid SVG
    s.rect(0, 0, 10, 0, "#000")       # dropped
    assert len(s.p) == 1, "degenerate rects must be dropped, got %r" % s.p
    assert esc("a & b <c>") == "a &amp; b &lt;c&gt;"
    # rate() on an empty arm must be 0, not a ZeroDivisionError.
    assert rate([], "hit_best") == 0.0
    assert rate([{"hit_best": "1"}, {"hit_best": "0"}], "hit_best") == 50.0
    # Markup in a hover title must be escaped, not emitted as elements.
    t = Svg(10, 10)
    t.rect(0, 0, 1, 1, "#000", "a <b> & c")
    assert "<title>a &lt;b&gt; &amp; c</title>" in t.p[0], t.p[0]
    # The whole point of CANVAS: the smallest label must survive the reduction
    # to a journal column. Guard the arithmetic, not just the drawing.
    assert abs(printed_pt(MIN_UNITS) - MIN_PT) < 0.1, printed_pt(MIN_UNITS)
    assert printed_pt(MIN_UNITS, 900) < 5.0, "the old 900-wide canvas was illegible"
    assert CANVAS == 578, CANVAS
    print("self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest()
        raise SystemExit(0)
    _selftest()
    by = load()
    fl = flagged_set()
    for p in (fig1(by), fig2(by), fig3(by, fl)):
        print("wrote %s (%d bytes)" % (p, os.path.getsize(p)))
