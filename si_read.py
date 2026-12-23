"""Pull the measurement lines out of supplementary files saved under si/<pmid>/.

The SI files themselves cannot be downloaded by script -- NCBI gates them with a
proof-of-work challenge and OUP with Cloudflare -- so si/SI_URLS.txt lists the
links to save by hand. This reads whatever is there.

Needs pdftotext (poppler) on PATH. Run: python si_read.py [pmid ...]
"""
import glob
import os
import re
import subprocess
import sys
import zipfile

SI = "si"
HIT = re.compile(r"(K\s*[dabi]\b|K\s*_?D\b|[IE]C\s*-?\s*50|Δ\s*T\s*m|ΔT|delta\s*Tm"
                 r"|dissociation|binding constant)", re.I)
NUM = re.compile(r"[0-9]")


def text_of(path):
    if path.lower().endswith(".pdf"):
        out = subprocess.run(["pdftotext", "-layout", path, "-"],
                             capture_output=True)
        return out.stdout.decode("utf-8", "replace")
    if path.lower().endswith((".txt", ".csv", ".tsv")):
        return open(path, encoding="utf-8", errors="replace").read()
    return ""


def unpack(path):
    """Extract a supplementary zip beside itself, once."""
    d = path[:-4] + "_files"
    if not os.path.isdir(d):
        os.makedirs(d, exist_ok=True)
        with zipfile.ZipFile(path) as z:
            z.extractall(d)
    return sorted(glob.glob(os.path.join(d, "**", "*"), recursive=True))


def lines(text):
    out = []
    for line in text.splitlines():
        line = " ".join(line.split())
        if len(line) > 8 and HIT.search(line) and NUM.search(line):
            out.append(line[:400])
    return out


def selftest():
    assert lines("Kd was 36 nM\nnothing\n") == ["Kd was 36 nM"]
    assert lines("Kd but no digits here") == []
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    pmids = sys.argv[1:] or sorted(
        d for d in os.listdir(SI) if os.path.isdir(os.path.join(SI, d)))
    for pmid in pmids:
        files = sorted(glob.glob(os.path.join(SI, pmid, "*")))
        paths = []
        for f in files:
            paths.extend(unpack(f) if f.lower().endswith(".zip") else [f])
        print("\n" + "=" * 68 + "\n== PMID %s  (%d file(s))" % (pmid, len(paths)))
        if not paths:
            print("   nothing saved yet -- see si/SI_URLS.txt")
        for p in paths:
            if os.path.isdir(p):
                continue
            ls = lines(text_of(p))
            print("\n -- %s  (%d candidate lines)" % (os.path.basename(p), len(ls)))
            for s in ls:
                print("    ", s)


if __name__ == "__main__":
    main()
