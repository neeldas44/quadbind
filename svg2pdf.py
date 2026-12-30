"""Convert the manuscript SVGs to vector PDF, 1:1, with no page furniture.

No new dependency: this drives the Chrome that is already installed. Chrome's
print-to-PDF keeps paths as paths and text as text, so the result is a true
vector figure with selectable labels, not a raster.

The page is set to the SVG's own size (CSS px -> pt at 0.75) with zero margin,
so the PDF's media box is the artwork and nothing has to be cropped later.

Run:  python3 svg2pdf.py            (converts fig1-7)
      python3 svg2pdf.py --self-test

shortcut: Chrome only, found at the usual Windows paths; add Linux/macOS
locations, or rsvg-convert, if this ever has to run elsewhere.
"""
import io
import os
import subprocess
import sys
import tempfile

FIGS = ["fig1", "fig2", "fig3", "fig4", "fig5", "fig6", "fig7"]
PX_TO_PT = 0.75
# Emit at the width the figures were laid out for (figures.CANVAS), so the
# journal places them 1:1 and nothing reduces the type below MIN_PT. Printing
# at the SVG's nominal px size instead would hand over a 153 mm figure that
# then gets scaled, which is exactly the trap this pipeline exists to avoid.
PRINT_MM = 170.0

CHROMES = [
    r"C:\Program Files\Google\Chrome\Application\chrome.exe",
    r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe",
    r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
]


def chrome():
    for p in CHROMES:
        if os.path.exists(p):
            return p
    raise SystemExit("no Chrome or Edge found; looked in:\n  " + "\n  ".join(CHROMES))


def size_of(svg):
    """width, height in px from the root <svg> tag."""
    head = svg[:400]
    out = []
    for attr in ('width="', 'height="'):
        i = head.index(attr) + len(attr)
        out.append(float(head[i:head.index('"', i)]))
    return out[0], out[1]


DOCX_DPI = 300          # what a journal asks for on a raster figure


def to_png(stem):
    """Rasterise one figure for the .docx at DOCX_DPI across PRINT_MM.

    Word will not reliably render an SVG in a package assembled by hand, and
    a figure that fails to draw in the editor's copy is worse than a raster
    one. The PDFs remain vector; this is for the manuscript file only.
    """
    svg = io.open(stem + ".svg", encoding="utf-8").read()
    w, h = size_of(svg)
    px = int(round(PRINT_MM / 25.4 * DOCX_DPI))
    scale = px / float(w)
    out = os.path.abspath(stem + ".png")
    if os.path.exists(out):
        os.unlink(out)
    cmd = [chrome(), "--headless", "--disable-gpu", "--hide-scrollbars",
           "--default-background-color=FFFFFFFF",
           "--force-device-scale-factor=%.6f" % scale,
           "--window-size=%d,%d" % (int(round(w)), int(round(h))),
           "--screenshot=" + out,
           "file:///" + os.path.abspath(stem + ".svg").replace("\\", "/")]
    subprocess.run(cmd, capture_output=True, timeout=180)
    if not os.path.exists(out):
        raise SystemExit("%s.png was not written" % stem)
    return out, px, int(round(px * h / w))


def page_pt(svg):
    """Page size in points: PRINT_MM wide, the artwork's own aspect ratio."""
    w, h = size_of(svg)
    wpt = PRINT_MM / 25.4 * 72
    return wpt, wpt * h / w


def wrap(svg):
    """An HTML page whose printed page IS the artwork, at PRINT_MM wide."""
    wpt, hpt = page_pt(svg)
    # Chrome rounds the page box down, which clips the last device pixel of a
    # full-bleed drawing; the 1pt pad is cheaper than a clipped axis rule.
    return ("<!DOCTYPE html><meta charset=utf-8><style>"
            "@page{size:%.2fpt %.2fpt;margin:0}"
            "html,body{margin:0;padding:0}"
            "svg{display:block;width:100%%;height:auto}"
            "</style>%s" % (wpt + 1, hpt + 1, svg))


def convert(stem):
    svg = open(stem + ".svg", encoding="utf-8").read()
    out = os.path.abspath(stem + ".pdf")
    fd, html = tempfile.mkstemp(suffix=".html")
    os.close(fd)
    open(html, "w", encoding="utf-8").write(wrap(svg))
    try:
        subprocess.run([chrome(), "--headless=new", "--disable-gpu",
                        "--no-pdf-header-footer", "--run-all-compositor-stages-before-draw",
                        "--print-to-pdf=" + out, "file:///" + html.replace("\\", "/")],
                       check=True, capture_output=True, timeout=120)
    finally:
        os.unlink(html)
    if not os.path.exists(out):
        raise SystemExit("%s: Chrome wrote no PDF" % stem)
    blob = open(out, "rb").read()
    if not blob.startswith(b"%PDF"):
        raise SystemExit("%s: output is not a PDF" % stem)
    wpt, hpt = page_pt(svg)
    return out, len(blob), b"/Font" in blob, wpt, hpt


def _selftest():
    s = '<svg xmlns="http://www.w3.org/2000/svg" width="900" height="578" viewBox="0 0 900 578">x</svg>'
    assert size_of(s) == (900.0, 578.0), size_of(s)
    page = wrap(s)
    wpt, hpt = page_pt(s)
    # 170 mm is 481.9 pt, whatever the SVG's nominal px size says.
    assert abs(wpt - 481.89) < 0.1, wpt
    assert abs(hpt - 481.89 * 578 / 900.0) < 0.1, hpt
    assert "size:482.89pt" in page, page[:200]
    assert "margin:0" in page
    assert "width:100%" in page, "the artwork must fill the page, not sit at nominal size"
    # the artwork must survive into the page verbatim
    assert s in page
    print("svg2pdf self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest()
        raise SystemExit
    _selftest()
    if "--png" in sys.argv:
        for stem in FIGS:
            if not os.path.exists(stem + ".svg"):
                continue
            f, pw, ph = to_png(stem)
            print("  %-10s %7d bytes  %d x %d px at %d dpi"
                  % (os.path.basename(f), os.path.getsize(f), pw, ph, DOCX_DPI))
        raise SystemExit(0)
    for stem in FIGS:
        out, n, has_text, wpt, hpt = convert(stem)
        print("  %s.pdf  %6d bytes  %.0f x %.0f pt (%.0f x %.0f mm)  text: %s"
              % (stem, n, wpt, hpt, wpt / 72 * 25.4, hpt / 72 * 25.4,
                 "embedded fonts" if has_text else "NO FONTS - check it rasterised"))
