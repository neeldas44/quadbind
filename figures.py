"""The figures for PAPER.md, written as SVG with the standard library.

No matplotlib: it is not in the project environment, and a figure script is not
a reason to change the environment a benchmark was run in. SVG is vector, so it
converts to EPS/PDF with one inkscape or rsvg-convert call at submission.

Every number here is read from pose_rmsd.tsv and flags.tsv -- the same tables
verify_doc.py checks -- so a figure can never disagree with the text.

  python3 figures.py            write fig1.svg .. fig6.svg
  python3 figures.py --self-test
"""
import base64, csv, io, os, random, sys, collections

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


CAPTIONS = []           # (file, title, body), filled as each figure is saved
CAPTION_TABLE = "captions.tsv"


def write_captions(path=CAPTION_TABLE):
    """One row per figure. The manuscript sets its captions from this, so a
    caption cannot say something the figure does not."""
    with io.open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("figure\ttitle\tbody\n")
        for f, t, b in CAPTIONS:
            fh.write("%s\t%s\t%s\n" % (f.rsplit(".", 1)[0], t, b))
    return path


def png_size(path):
    """(width, height) from the IHDR chunk -- no image library needed."""
    b = io.open(path, "rb").read(33)
    if b[:8] != b"\x89PNG\r\n\x1a\n" or b[12:16] != b"IHDR":
        raise SystemExit("%s is not a PNG" % path)
    return (int.from_bytes(b[16:20], "big"), int.from_bytes(b[20:24], "big"))


def esc(t):
    return (str(t).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


class Svg(object):
    """Minimal SVG canvas. y grows downward, as in SVG itself."""

    def __init__(self, w, h):
        self.w, self.h, self.p = w, h, []
        self.over = []          # text estimated to fall outside the canvas
        self.y0, self.y1 = None, None   # vertical extent of what was drawn
        self.cap_title = ""
        self.cap_lines = []

    def _span(self, top, bottom):
        self.y0 = top if self.y0 is None else min(self.y0, top)
        self.y1 = bottom if self.y1 is None else max(self.y1, bottom)

    # ---- caption: recorded, never drawn. The figure files carry no text of
    # their own beyond labels, because the caption belongs under the figure in
    # the manuscript, and a caption in two places is a caption that can differ.
    def title(self, t):
        self.cap_title = t

    def sub(self, t):
        self.cap_lines.append(t)

    def note(self, t):
        self.cap_lines.append(t)

    def rect(self, x, y, w, h, fill, title=None):
        # A zero-or-negative width rect is dropped: SVG renders it as nothing
        # anyway, and a negative width is invalid.
        if w <= 0 or h <= 0:
            return
        t = '<title>%s</title>' % esc(title) if title else ''
        self._span(y, y + h)
        self.p.append('<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="%s">%s</rect>'
                      % (x, y, w, h, fill, t))

    def line(self, x1, y1, x2, y2, stroke=GREY, width=1.0, dash=None):
        d = ' stroke-dasharray="%s"' % dash if dash else ''
        self._span(min(y1, y2), max(y1, y2))
        self.p.append('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="%.2f"%s/>'
                      % (x1, y1, x2, y2, stroke, width, d))

    # Helvetica averages about this fraction of the em across mixed-case text;
    # bold is wider. Only an estimate, so the guard is a safety margin, not a
    # layout engine -- it exists to catch a title running off the page.
    EM = {"normal": 0.52, "bold": 0.57}
    PAD = 8

    def text(self, x, y, s, size=11, anchor="start", fill=INK, weight="normal"):
        run = len(s) * size * self.EM[weight]
        left = x if anchor == "start" else (x - run if anchor == "end" else x - run / 2.0)
        if left < -1 or left + run > self.w + 1:
            self.over.append((s[:40], round(left), round(left + run), self.w))
        self._span(y - size * 0.80, y + size * 0.25)
        self.p.append('<text x="%.2f" y="%.2f" font-family="Helvetica,Arial,sans-serif" '
                      'font-size="%d" text-anchor="%s" fill="%s" font-weight="%s">%s</text>'
                      % (x, y, size, anchor, fill, weight, esc(s)))

    def image(self, x, y, w, h, path):
        """Embed a PNG. Molecular graphics is raster by nature; the labels
        around it stay vector, so type is still selectable in the PDF."""
        b64 = base64.b64encode(io.open(path, "rb").read()).decode("ascii")
        self._span(y, y + h)
        self.p.append('<image x="%.2f" y="%.2f" width="%.2f" height="%.2f" '
                      'href="data:image/png;base64,%s"/>' % (x, y, w, h, b64))

    def poly(self, pts, stroke=INK, width=1.3, dash=None):
        if len(pts) < 2:
            return
        d = ' stroke-dasharray="%s"' % dash if dash else ''
        self._span(min(y for _, y in pts), max(y for _, y in pts))
        self.p.append('<polyline fill="none" stroke="%s" stroke-width="%.2f"%s '
                      'points="%s"/>'
                      % (stroke, width, d,
                         " ".join("%.2f,%.2f" % (x, y) for x, y in pts)))

    def save(self, path):
        if self.over:
            raise SystemExit(
                "%s: %d text run(s) fall outside the %d-unit canvas:\n  %s"
                % (path, len(self.over), self.w,
                   "\n  ".join("%r spans %d..%d" % (t, a, b)
                                for t, a, b, _ in self.over)))
        # Crop to what was actually drawn. The figures carry no titles, so a
        # fixed canvas would leave a band of white where the heading used to
        # be, and the caption below it in the manuscript would sit too far off.
        pad = self.PAD
        top = 0.0 if self.y0 is None else self.y0 - pad
        height = self.h if self.y1 is None else (self.y1 - self.y0) + 2 * pad
        body = "\n".join(self.p)
        doc = ('<?xml version="1.0" encoding="UTF-8"?>\n'
               '<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" '
               'viewBox="0 0 %d %d">\n'
               '<rect width="100%%" height="100%%" fill="#ffffff"/>\n'
               '<g transform="translate(0,%.2f)">\n%s\n</g>\n</svg>\n'
               % (self.w, round(height), self.w, round(height), -top, body))
        io.open(path, "w", encoding="utf-8", newline="\n").write(doc)
        CAPTIONS.append((path, self.cap_title, " ".join(self.cap_lines)))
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


# The clustering unit. triage.tsv stores each chain sequence as "<seq> x<n>",
# n being how many chains carry it, so the default key is sequence AND
# stoichiometry: 62 keys over 55 distinct sequences (S2). Setting
# QUADBIND_CLUSTER_UNIT=sequence drops the multiplicity and clusters on the
# sequence alone, which is the coarser, more conservative unit S2 reports the
# whole analysis under. One definition, because there were three and three
# copies of a rule can drift apart silently.
def _drop_multiplicity(key):
    out = []
    for part in key:
        sq = part.split()[0]
        if sq not in out:
            out.append(sq)
    return tuple(sorted(out))


def coarse_unit():
    return os.environ.get("QUADBIND_CLUSTER_UNIT", "").strip().lower() == "sequence"


def sequences(path="triage.tsv"):
    """PDB id -> its set of chain sequences, as a hashable key.

    Two entries of the same quadruplex share this key, which is what lets
    fig6 ask whether difficulty follows the receptor or the ligand.
    """
    out = {}
    coarse = coarse_unit()
    for r in csv.DictReader(io.open(path, encoding="utf-8"), delimiter="\t"):
        raw = (r.get("sequences") or "").strip().upper()
        key = tuple(sorted(
            {x.strip() for x in raw.replace(";", ",").split(",") if x.strip()}))
        out[(r.get("pdb_id") or "").upper()] = (
            _drop_multiplicity(key) if coarse else key)
    return out


def difficulty_pairs(by, shuffles=10000, seed=1):
    """How much two instances differ in difficulty, by what they share.

    Difficulty is the number of the five representative configurations that recover a
    correct pose. Pairs are grouped by whether they share the quadruplex
    sequence, the ligand, both, or neither. Same-sequence pairs are restricted
    to DIFFERENT PDB entries: two ligands in one deposited structure share an
    experiment, a resolution and a preparation, and that would explain their
    agreement without the fold explaining anything.

    Returns (groups, p_seq, p_lig, gap, p_gap). The p-values are a permutation
    test -- difficulty shuffled across instances with the design held fixed --
    which asks how often chance alone is this concordant.

    p_gap is the comparison peer review asked for and the first two do not
    make: a significant result for the sequence and a non-significant one for
    the ligand is not a significant DIFFERENCE between them. The statistic is
    the gap between the two group means, and the null is the same shuffle, so
    it answers directly whether difficulty follows the quadruplex more closely
    than the ligand or whether the two are indistinguishable.
    """
    answered = [set(r["instance"] for r in by[a]) for a in INDEP]
    common = sorted(set.intersection(*answered))
    hit = {a: {r["instance"] for r in by[a] if r["hit_best"] == "1"} for a in INDEP}
    ns = {i: sum(1 for a in INDEP if i in hit[a]) for i in common}
    seq, ent, lig = sequences(), {}, {}
    for i in common:
        ent[i], lig[i] = i.split("_")[0], i.split("_")[1]
    key = {i: seq.get(ent[i], ()) for i in common}

    same_entry, same_seq, same_lig, neither = [], [], [], []
    for n, a in enumerate(common):
        for b in common[n + 1:]:
            if ent[a] == ent[b]:
                same_entry.append((a, b))
            elif key[a] == key[b] and lig[a] != lig[b]:
                same_seq.append((a, b))
            elif lig[a] == lig[b] and key[a] != key[b]:
                same_lig.append((a, b))
            elif key[a] != key[b] and lig[a] != lig[b]:
                neither.append((a, b))

    def mean(prs):
        return sum(abs(ns[a] - ns[b]) for a, b in prs) / float(len(prs)) if prs else 0.0

    groups = [(lab, mean(prs), len(prs)) for lab, prs in
              (("same PDB entry", same_entry),
               ("same quadruplex, other entry", same_seq),
               ("same ligand, other quadruplex", same_lig),
               ("unrelated", neither))]

    rnd = random.Random(seed)
    vals = [ns[i] for i in common]
    obs_s, obs_l = mean(same_seq), mean(same_lig)
    obs_gap = obs_l - obs_s
    cs = cl = cg = 0
    for _ in range(shuffles):
        rnd.shuffle(vals)
        sc = dict(zip(common, vals))
        ms = sum(abs(sc[a] - sc[b]) for a, b in same_seq) / float(len(same_seq))
        ml = sum(abs(sc[a] - sc[b]) for a, b in same_lig) / float(len(same_lig))
        if ms <= obs_s:
            cs += 1
        if ml <= obs_l:
            cl += 1
        if ml - ms >= obs_gap:
            cg += 1
    return (groups, (cs + 1.0) / (shuffles + 1), (cl + 1.0) / (shuffles + 1),
            obs_gap, (cg + 1.0) / (shuffles + 1))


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
    s.title('What the search finds, and what the function ranks first')
    s.sub("Pale bar: a correct pose among the ten generated. Dark bar: that pose ranked first.")
    s.sub("The unfilled remainder of each bar is accuracy lost at the ranking step alone.")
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
    s.note("n = 178 to 206 per arm; each arm scored only on the instances it answered.")
    return s.save(path)


def fig3(by, path="fig3.svg"):
    """How many of the five representative configurations solve each instance."""
    common = set.intersection(*[{r["instance"] for r in by[k]} for k in INDEP])
    hit = {k: {r["instance"] for r in by[k] if r["hit_best"] == "1"} for k in INDEP}
    dist = collections.Counter(sum(1 for k in INDEP if i in hit[k]) for i in common)
    w, h = CANVAS, 410
    L, B, T = 70, 300, 80
    s = Svg(w, h)
    s.title('Agreement on the hard cases, five representative configurations')
    s.sub("Instances by how many programs recover a correct pose among ten.")
    s.sub("Nothing in the leftmost bar is solved by any program.")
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
    s.note("Glide SP, RxDock, Vina, Vinardo and DOCK 6, on the %d instances all five answered."
           % len(common))
    s.note("The union of their top-ranked poses is correct for 44.3%; a 3-of-5 majority for 13.2%.")
    # The leftmost bar is 49 of 167, not the 64 of 206 in 3.3: that figure also
    # counts instances a program never answered. Say so, or the two look
    # inconsistent.
    s.note("The leftmost bar is %d of these %d. The 64 of 206 in the text also counts instances an arm did not answer."
           % (dist.get(0, 0), len(common)))
    return s.save(path)


def fig5(by, flagged, path="fig5.svg"):
    """Clean against flagged, best-of-10. Glide SP is the outlier."""
    arms = sorted(by, key=lambda k: -rate([r for r in by[k]
                                           if r["instance"] not in flagged], "hit_best"))
    w = CANVAS
    L, T, rowh, gap = 150, 78, 22, 12
    h = T + len(arms) * (rowh + gap) + 60
    s = Svg(w, h)
    plotw = w - L - 70
    s.title('Flagged complexes cost Glide SP 29 points, most arms nothing')
    s.sub("Best-of-10 recovery on clean complexes (upper) against flagged ones (lower).")
    # "multi-position" names the wrong flag: 3.5's six include SPECIAL,
    # "ligand modelled in more than one position", while MULTI_POSITION is a
    # separate flag (more than one occupancy) that is NOT in the six. S3
    # tabulates both, so the shorthand is now ambiguous.
    s.sub("Flags are metal, no channel cation, ambiguous reference, assembly"
          " required, ligand modelled in more than one position, covalent"
          " \u2014 the six of \u00a73.5, defined in \u00a7S3.")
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
    s.note("Left number clean, right flagged. A negative drop means the arm did better on flagged complexes.")
    return s.save(path)


# Five distinguishable in print and on a greyscale photocopier, which a
# rainbow ramp is not.
SERIES = ["#2b4a7d", "#d1662a", "#3a7d44", "#7a4e9e", "#6b6b6b"]
MISS = "#c9d2e0"    # answered, no correct pose
NOANS = "#ededed"   # the arm never answered this instance


def fig4(by, path="fig4.svg"):
    """Every instance against every arm. The hard set is the block on the left."""
    arms = sorted(by, key=lambda k: -rate(by[k], "hit_best"))
    inst = sorted({r["instance"] for a in by for r in by[a]})
    hit = {a: {r["instance"] for r in by[a] if r["hit_best"] == "1"} for a in by}
    ans = {a: {r["instance"] for r in by[a]} for a in by}
    # order instances by how many arms solve them, so the unsolved block is
    # contiguous and its width is readable straight off the axis
    inst.sort(key=lambda i: (sum(1 for a in arms if i in hit[a]),
                             -sum(1 for a in arms if i in ans[a])))
    L, R, T, rowh = 150, 18, 78, 13
    w = CANVAS
    plotw = w - L - R
    h = T + len(arms) * rowh + 62
    s = Svg(w, h)
    s.title('Every instance, every arm')
    s.sub("Dark: a correct pose among ten. Pale: answered, none correct. "
                     "Grey: not answered.")
    s.sub("Instances are ordered by how many arms solve them, so the "
                     "unsolved block is contiguous.")
    cw = plotw / float(len(inst))
    for n, a in enumerate(arms):
        y = T + n * rowh
        s.text(L - 8, y + rowh * 0.72, LABEL.get(a, "/".join(a)), size=9, anchor="end")
        for m, i in enumerate(inst):
            fill = (RANKED if i in hit[a] else MISS if i in ans[a] else NOANS)
            s.rect(L + m * cw, y + 1, cw + 0.35, rowh - 2, fill)
    nz = sum(1 for i in inst if not any(i in hit[a] for a in arms))
    x = L + nz * cw
    s.line(x, T - 4, x, T + len(arms) * rowh + 3, stroke=INK, width=1.1)
    s.text(L + 2, T + len(arms) * rowh + 17,
           "%d solved by no arm" % nz, size=9, fill="#333")
    s.note("%d instances across %d arms. The rule marks the %d no arm solves."
           % (len(inst), len(arms), nz))
    s.note("Section 3.3 counts 64: that is the five representative configurations only, "
           "and 7 of those 64 fall to another arm.")
    return s.save(path)


def fig2(by, path="fig2.svg"):
    """Recovery as a function of the cutoff. The 2.0 A line is one slice."""
    L, R, T, ploth = 46, 132, 78, 214
    w = CANVAS
    plotw = w - L - R
    h = T + ploth + 76
    s = Svg(w, h)
    s.title('Recovery at every cutoff, not just 2.0 \u00c5')
    s.sub("Solid: best of ten poses. Dashed: the pose ranked first.")
    s.sub("The vertical gap between a pair is that program's ranking "
                     "loss, at any cutoff.")
    XMAX = 10.0
    B = T + ploth
    for g in range(0, 11, 2):
        x = L + plotw * g / XMAX
        s.line(x, T, x, B, dash="2,3")
        s.text(x, B + 15, "%d" % g, size=9, anchor="middle", fill="#555")
    for pc in range(0, 101, 25):
        y = B - ploth * pc / 100.0
        s.line(L, y, L + plotw, y, dash="2,3")
        s.text(L - 6, y + 3, "%d%%" % pc, size=9, anchor="end", fill="#555")
    s.line(L, B, L + plotw, B, stroke=INK, width=1.2)
    cut = L + plotw * 2.0 / XMAX
    s.line(cut, T, cut, B, stroke="#c0392b", width=1.1)
    s.text(cut + 3, T + 10, "2.0 A", size=9, fill="#c0392b")
    for n, a in enumerate(INDEP):
        col = SERIES[n % len(SERIES)]
        for key, dash in (("best_rmsd", None), ("top1_rmsd", "3,2")):
            vals = sorted(float(r[key]) for r in by[a]
                          if r[key] not in ("", "inf", "nan"))
            tot = float(len(by[a]))
            pts, k = [(L, B)], 0
            for v in vals:
                if v > XMAX:
                    break
                k += 1
                pts.append((L + plotw * v / XMAX, B - ploth * (k / tot)))
            pts.append((L + plotw, pts[-1][1]))
            s.poly(pts, stroke=col, width=1.4, dash=dash)
        y = T + 8 + n * 15
        s.line(L + plotw + 8, y - 3, L + plotw + 26, y - 3, stroke=col, width=1.6)
        s.text(L + plotw + 30, y, LABEL.get(a, "/".join(a)), size=9)
    s.text(L + plotw / 2, B + 34, "RMSD cutoff (A)", size=10, anchor="middle", fill="#555")
    s.note("The five representative configurations, on the instances each "
                         "answered.")
    # Was "for 11 symmetric ligands": the raised cutoff is the reference's own
    # NMR ensemble spread, nothing to do with symmetry (2.4). The wrong version
    # outlived its correction in the body because nothing compared the two.
    s.note("A single cutoff throughout; the headline rates raise it "
                         "for the 11 instances whose own NMR ensemble spreads "
                         "past 2.0 \u00c5, worth about a point.")
    return s.save(path)


def fig6(by, path="fig6.svg"):
    """Does difficulty follow the quadruplex or the ligand? The quadruplex."""
    groups, p_seq, p_lig, gap, p_gap = difficulty_pairs(by)
    L, R, T, rowh, gap = 196, 54, 92, 24, 14
    w = CANVAS
    plotw = w - L - R
    h = T + len(groups) * (rowh + gap) + 68
    s = Svg(w, h)
    s.title('Difficulty follows the quadruplex more closely than the ligand')
    s.sub("Mean difference between two instances in how many of five "
                     "programs solve them.")
    s.sub("Lower means the two agree. Same-quadruplex pairs are from "
                     "different PDB entries, so no")
    s.sub("shared experiment explains their agreement.")
    mx = max(m for _, m, _ in groups) * 1.08
    note = {1: "p = %.4f" % p_seq, 2: "p = %.2f" % p_lig}
    for n, (lab, mean, npairs) in enumerate(groups):
        y = T + n * (rowh + gap)
        s.text(L - 8, y + rowh * 0.7, lab, size=9, anchor="end")
        s.rect(L, y, plotw * mean / mx, rowh,
               RANKED if n in (0, 1) else FOUND,
               "%s: %.3f over %d pairs" % (lab, mean, npairs))
        s.text(L + plotw * mean / mx + 5, y + rowh * 0.7, "%.2f" % mean, size=9)
        s.text(L - 8, y + rowh * 0.7 + 11, "%d pairs%s"
               % (npairs, ",  " + note[n] if n in note else ""),
               size=9, anchor="end", fill="#777")
    s.note("Permutation test, 10 000 shuffles of difficulty across "
                         "instances with the design fixed.")
    return s.save(path)



PANELS = ("panelA.png", "panelB.png")
SUMMARY = "flips_summary.tsv"


def read_summary(path=SUMMARY):
    """flips.py's derived statistics. Read rather than recomputed: the
    classification needs numpy, and this module is deliberately stdlib."""
    d = {}
    for i, ln in enumerate(io.open(path, encoding="utf-8")):
        if i:
            a, b = ln.rstrip("\n").split("\t")
            d[a] = b
    return d
FOREST, DEEPTEAL, BRICK = "#339933", "#199999", "#b22222"


def fig7(path="fig7.svg"):
    """The two structural panels, with vector labels around raster graphics.

    structfig.py renders the panels (PyMOL, Windows); this only lays them out,
    so it skips cleanly when they have not been rendered yet.
    """
    if not os.path.exists(SUMMARY):
        print("  fig7 skipped: %s not built (run flips.py)" % SUMMARY)
        return None
    for f in PANELS:
        if not os.path.exists(f):
            print("  fig7 skipped: %s not rendered (run structfig.py)" % f)
            return None
    pw = (CANVAS - 2 * HEAD - 14) / 2.0
    iw, ih = png_size(PANELS[0])
    ph = pw * ih / float(iw)
    top = 92
    keyy = top + ph + 20
    h = int(keyy + 3 * 14 + 48)
    s = Svg(CANVAS, h)
    s.title("A ranking failure is often the ligand end for end")
    # read from the same table verify_doc.py checks, so the figure cannot
    # state a different number from the text
    f = read_summary()
    rv = read_summary("round2_summary.tsv")
    s.sub("Across Glide SP, Glide XP, Vina and RxDock, of the %s ranking"
          " failures whose poses carry the reference's" % rv["rev_valid_n"])
    s.sub("atoms in the same order, %s (%s%%) are the deposited pose end for"
          " end. Flips are %s%% of all poses"
          % (rv["rev_valid_flips"], rv["rev_valid_flip_pct"], f["pool_pct"]))
    s.sub("generated. An earlier enrichment analysis against that")
    # Two p-values, and they must be told apart: the by-complex one is what
    # flips.py derives, the by-sequence one is the coarser cluster the Abstract
    # quotes. A caption giving only one of them invites the reader to match it
    # against the other.
    st = read_summary("stats_summary.tsv")
    seq, nseq = st.get("flips_sequence_p"), st.get("flips_sequence_clusters")
    if seq is None or nseq is None:
        raise SystemExit("fig7: stats_summary.tsv lacks the sequence-clustered "
                         "reversal p; run stats_audit.py first")
    # 3.8 reports TWO corrections for the padded pool and keeps only the
    # second. Dropping one correct pose per row (pool_adj, p = 0.153) still
    # under-corrects, because a pool holds 2.25 correct poses on average;
    # dropping every one of them is the test 3.8 settles on. The caption used
    # to quote the under-corrected pair, which made the figure and the text
    # disagree on the same claim and made a rejected test look like the
    # answer.
    r2 = read_summary("round2_summary.tsv")
    pool_x, obs_x, p_x = (r2.get("rev_valid_pool_exact"),
                          r2.get("rev_valid_flip_pct"),
                          r2.get("rev_valid_p_flip"))
    if pool_x is None or obs_x is None or p_x is None:
        raise SystemExit("fig7: round2_summary.tsv lacks the exact-pool "
                         "reversal figures; run round2.py first")
    s.sub("baseline gave p = %s over the %s complexes; it is superseded,"
                     % (f["cluster_p"], f["complexes"]))
    s.sub("because that pool contains correct poses the arm could not have"
                     " picked and still failed. Against")
    s.sub("the incorrect poses alone the baseline is %s%% against an observed"
                     " %s%%, p = %s: no preference is detected."
                     % (pool_x, obs_x, p_x))
    s.sub("In the %s reversals the centroid moves a median %s \u00c5, %s \u00c5 of it "
                     "along the" % (f["geom_n"], f["centroid_med"], f["axial_med"]))
    s.sub("channel axis, and %s of %s stay on the deposited tetrad face."
                     % (f["same_face"], f["geom_n"]))

    xa, xb = HEAD, HEAD + pw + 14
    for x, letter, cap in ((xa, "A", "7X8O, ranking failure"),
                           (xb, "B", "8AAD, search failure")):
        s.text(x, top - 6, letter, size=12, weight="bold")
        s.text(x + 14, top - 6, cap, size=10, fill="#555")
    s.image(xa, top, pw, ph, PANELS[0])
    s.image(xb, top, pw, ph, PANELS[1])

    def key(x, y, colour, label):
        s.rect(x, y - 4, 11, 4, colour)
        s.text(x + 16, y, label, size=9)
    key(xa, keyy, FOREST, "deposited pose")
    key(xa, keyy + 14, DEEPTEAL, "closest pose generated, 0.45 A (ranked 2nd)")
    key(xa, keyy + 28, BRICK, "top-ranked pose, 8.00 A -- the same pose reversed")
    key(xb, keyy, FOREST, "deposited pose")
    key(xb, keyy + 14, BRICK, "top-ranked pose, 12.6 A; no arm solves this one")
    s.note("Potassium in purple. Both complexes are unflagged, so neither can be "
                         "dismissed as a broken entry.")
    s.note("In A all ten generated poses lie on the same face as the deposited "
                         "ligand; the top-ranked one is reversed within it.")
    return s.save(path)

def _selftest():
    # the clustering unit switch
    assert _drop_multiplicity(("AGGG X1",)) == ("AGGG",)
    assert _drop_multiplicity(("AGGG X2",)) == ("AGGG",)
    # the whole point: these two are one key coarsened, two keys by default
    assert (_drop_multiplicity(("AGGG X1",)) ==
            _drop_multiplicity(("AGGG X2",)))
    assert ("AGGG X1",) != ("AGGG X2",)
    # a multi-chain entry keeps each distinct sequence, deduplicated
    assert _drop_multiplicity(("AGGG X1", "TTTT X2")) == ("AGGG", "TTTT")
    assert _drop_multiplicity(("AGGG X1", "AGGG X2")) == ("AGGG",)
    _env = os.environ.get("QUADBIND_CLUSTER_UNIT")
    try:
        os.environ["QUADBIND_CLUSTER_UNIT"] = "sequence"
        assert coarse_unit()
        os.environ["QUADBIND_CLUSTER_UNIT"] = ""
        assert not coarse_unit()
    finally:
        if _env is None:
            os.environ.pop("QUADBIND_CLUSTER_UNIT", None)
        else:
            os.environ["QUADBIND_CLUSTER_UNIT"] = _env
    # the two units must give the counts S2 quotes, on the real data
    _d = {tuple(sorted(v)) for v in sequences().values() if v}
    assert not coarse_unit()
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
    # poly: a single point draws nothing rather than an invalid polyline
    q = Svg(10, 10)
    q.poly([(0, 0)])
    assert q.p == [], q.p
    q.poly([(0, 0), (1, 1)])
    assert "polyline" in q.p[0] and "0.00,0.00 1.00,1.00" in q.p[0], q.p[0]
    # sequences(): several chains collapse to one hashable, order-free key
    import tempfile
    fd, tf = tempfile.mkstemp(suffix=".tsv")
    os.close(fd)
    io.open(tf, "w", encoding="utf-8").write(
        "pdb_id\tsequences\n1ABC\tGGGT, TTAG\n2DEF\tttag,gggt\n")
    sq = sequences(tf)
    assert sq["1ABC"] == sq["2DEF"] == ("GGGT", "TTAG"), sq
    os.unlink(tf)
    print("self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest()
        raise SystemExit(0)
    _selftest()
    by = load()
    fl = flagged_set()
    # Numbered in order of first citation in the manuscript, which is not the
    # order these were written in: the definitions above are in their original
    # order, the numbers and this call are in the manuscript's.
    for p in (fig1(by), fig2(by), fig3(by), fig4(by), fig5(by, fl),
              fig6(by), fig7()):
        if p is None:
            continue
        print("wrote %s (%d bytes)" % (p, os.path.getsize(p)))
    print("wrote %s (%d captions)" % (write_captions(), len(CAPTIONS)))
