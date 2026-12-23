"""Read whatever lands in paywall/si/ and jump to the number each file is for.

The ten outstanding supplementary files are being fetched by hand, so they will
arrive under publisher filenames in no particular order. This identifies each by
the DOI printed inside it -- the same trick paywall_map.py uses for the articles,
since a filename says nothing reliable -- and then prints the region around the
table that file was requested for, rather than the whole document.

The first version matched on the DOI printed inside, as paywall_map.py does for
the articles. That was wrong, and the real files proved it: supplementary
documents almost never reprint the article's DOI, and the one that contained a
DOI at all had picked up a cited reference. For SI the publisher's own filename
is the reliable identifier -- anie202106256-sup-0001, jm201140v_si_001 -- so the
filename is matched first and the DOI inside is only a fallback.

TARGET records what each paper owes, so a file can be read without going back to
si_request.md for context.

Handles PDF, DOCX and ZIP. A number inside a bitmap figure needs pdfimg.py; this
says so rather than printing nothing.

Run: python si_ingest.py [--all]
"""
import os
import re
import subprocess
import sys
import zipfile

from paywall_map import norm, DOI
from paywall_read import interesting, COND

SI_DIR = os.path.join("paywall", "si")

# doi -> (pmid, entries, what to look for, what is wanted)
TARGET = {
    "10.1002/anie.202106256": ("34288320", "7EL7", r"Table S1|MYT1L",
                               "FRET dTm of MYT1L with L1Pt(dien)"),
    "10.1002/anie.202305645": ("37464955", "8IJC", r"Table S[12]|MYT1L|cispt",
                               "dTm of MYT1L with L1-cispt alone"),
    "10.1002/anie.202104624": ("33899272", "6LNZ", r"Table S10|VEGF",
                               "dTm of VEGF-G4 with Pt1"),
    "10.1002/anie.202012520": ("33090592", "6XCL", r"Table S2|22AG|log ?K|\bbeta\b",
                               "1:1 and 2:1 binding constants for Pt(L)2 with 22AG"),
    "10.1002/anie.202002422": ("32173994", "6KFI;6KFJ",
                               r"Table S4|Figure S(28|29|30)|wtTel26|Tel26",
                               "Ka and dTm of NBTE for wtTel26 and Tel26 separately"),
    "10.1002/anie.201606877": ("27577037", "5LIG", r"CMA3|CMA5|\bK ?D\b",
                               "KD for CMA3 and CMA5"),
    "10.1016/j.ijbiomac.2022.05.033": ("35561865", "7QVQ", r"Table S3|\bT ?m\b|melting",
                                       "exact Tm for Tel24 alone and with product (I)"),
    "10.1039/c0ob00886a": ("21221451", "3NYP;3NZ7", r"FRET|sequence|buffer|cacodylate",
                           "WHICH DNA the FRET used, and in what buffer"),
    "10.1021/jm201140v": ("22112241", "3QSC;3QSF", r"FRET|cacodylate|buffer",
                          "the FRET melting buffer"),
    "10.1002/cmdc.200600286": ("17385760", "2JWQ", r"FRET|cacodylate|buffer",
                               "the standard FRET buffer"),
    "10.1021/ja405843r": ("23909929", "2MB3", r"\bK ?[dab]\b|\bT ?m\b|titrat",
                          "any binding constant or dTm for ligand L2H"),
    # De Cian et al. Methods 2007 answers the buffer question for 2JWQ on its own.
    "10.1016/j.ymeth.2006.10.0004": ("17385760", "2JWQ", r"cacodylate|LiCl|buffer",
                                     "the standard FRET-melting buffer"),
}


def text_of(path):
    """Plain text, whatever the container. Empty string if it cannot be read."""
    low = path.lower()
    if low.endswith(".pdf"):
        for mode in ("-raw", "-layout"):
            try:
                r = subprocess.run(["pdftotext", mode, path, "-"], timeout=300,
                                   capture_output=True, text=True, errors="replace")
                if r.stdout.strip():
                    return r.stdout
            except (OSError, subprocess.SubprocessError):
                pass
        return ""
    if low.endswith(".docx"):
        try:
            with zipfile.ZipFile(path) as z:
                xml = z.read("word/document.xml").decode("utf-8", "replace")
            return re.sub(r"<[^>]+>", " ", xml)
        except (OSError, KeyError, zipfile.BadZipFile):
            return ""
    if low.endswith(".txt"):
        return open(path, encoding="utf-8", errors="replace").read()
    return ""


def doi_in(text):
    """The first DOI in the text, normalised. A weak signal for SI files."""
    m = DOI.search(text or "")
    return norm(m.group(0)) if m else ""


def squash(s):
    """Lower-case, letters and digits only, for comparing filenames to DOIs."""
    return re.sub(r"[^a-z0-9]", "", (s or "").lower())


def identify(filename, text=""):
    """Which target this file belongs to: filename first, DOI inside second.

    Three filename shapes all appear in practice: the DOI suffix (anie202106256,
    jm201140v, c0ob00886a), the PMID (35561865.docx), and a truncated form that
    keeps only the numeric tail (f600286_s.pdf for cmdc.200600286, which drops
    the leading 200). Six digits is the shortest run trusted; shorter would start
    colliding between papers.
    """
    name = squash(filename)
    for doi, (pmid, _, _, _) in TARGET.items():
        suffix = squash(doi.split("/", 1)[1])
        tail = re.sub(r"^[a-z]+", "", suffix)
        if suffix and suffix in name:
            return doi
        if pmid in name:
            return doi
        if len(tail) >= 6 and (tail in name or tail[-6:] in name):
            return doi
    d = doi_in(text)
    return d if d in TARGET else ""


def regions(text, pattern, before=2, after=28):
    """Line windows around each pattern hit, so a table arrives with its header."""
    lines = text.splitlines()
    pat = re.compile(pattern, re.I)
    spans, last = [], -1
    for i, l in enumerate(lines):
        if pat.search(l) and i > last:
            lo, hi = max(0, i - before), min(len(lines), i + after)
            spans.append((lo, hi))
            last = hi - after // 2
    return [(lo, lines[lo:hi]) for lo, hi in spans]


def selftest():
    assert doi_in("foo 10.1002/ANGE.202106256 bar") == "10.1002/anie.202106256"
    assert doi_in("nothing here") == ""
    # The filenames the publishers actually served.
    for fn, want in (
            ("anie202106256-sup-0001-misc_information.pdf", "10.1002/anie.202106256"),
            ("anie202305645-sup-0001-misc_information.pdf", "10.1002/anie.202305645"),
            ("jm201140v_si_001.pdf", "10.1021/jm201140v"),
            ("ja405843r_si_001.pdf", "10.1021/ja405843r"),
            ("c0ob00886a_suppl.pdf", "10.1039/c0ob00886a"),
            ("f600286_s.pdf", "10.1002/cmdc.200600286"),
            ("35561865.docx", "10.1016/j.ijbiomac.2022.05.033")):
        assert identify(fn) == want, (fn, identify(fn))
    # A cited DOI inside an unrelated file must not claim a slot.
    assert identify("random.pdf", "see 10.1107/s0108767391001071") == ""
    assert identify("random.pdf") == ""
    t = "a\nb\nTable S1 header\nrow 1\nrow 2\nc"
    (start, block), = regions(t, "Table S1", before=1, after=3)
    assert start == 1 and block[1].startswith("Table S1"), (start, block)
    assert regions(t, "Table S99") == []
    # Every target names a real PDB entry and a real question.
    for doi, (pmid, ents, pat, want) in TARGET.items():
        assert pmid.isdigit() and ents and want and re.compile(pat)
    assert text_of("no_such_file.xyz") == ""
    # The loose patterns must not fire on ordinary prose.
    tm = TARGET["10.1016/j.ijbiomac.2022.05.033"][2]
    assert not re.search(tm, "a team of chemists", re.I)
    assert re.search(tm, "the Tm value was", re.I)
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    show_all = "--all" in sys.argv[1:]
    if not os.path.isdir(SI_DIR):
        os.makedirs(SI_DIR, exist_ok=True)
    files = sorted(f for f in os.listdir(SI_DIR)
                   if not f.startswith(".") and
                   os.path.isfile(os.path.join(SI_DIR, f)))
    if not files:
        print("nothing in %s yet. Still wanted:\n" % SI_DIR)
        for doi, (pmid, ents, _, want) in sorted(TARGET.items(),
                                                 key=lambda kv: kv[1][0]):
            print("  PMID %-9s %-12s %s" % (pmid, ents, want))
        return 0

    seen = set()
    for f in files:
        path = os.path.join(SI_DIR, f)
        txt = text_of(path)
        doi = identify(f, txt)
        print("\n" + "=" * 78)
        if not txt:
            print("%s -- could not read as text" % f)
            print("  If the numbers are inside a figure: python pdfimg.py '%s' <page>"
                  % path)
            continue
        if doi not in TARGET:
            print("%s -- not on the request list "
                  "(filename matched nothing, DOI inside: %s)"
                  % (f, doi_in(txt) or "none"))
            continue
        pmid, ents, pat, want = TARGET[doi]
        seen.add(doi)
        print("%s\nPMID %s  entries %s\nWANTED: %s" % (f, pmid, ents, want))
        print("=" * 78)
        hits = regions(txt, pat)
        if not hits:
            print("  no match for /%s/ -- the numbers may be in a figure." % pat)
            print("  Try: python pdfimg.py '%s' <page>" % path)
        for start, block in hits[:6]:
            print("  --- line %d ---" % start)
            for j, l in enumerate(block):
                l = l.rstrip()
                if show_all or interesting(l) or re.search(pat, l, re.I):
                    print("  %5d|%s %s" % (start + j,
                                           "*" if COND.search(l) else " ", l[:150]))

    missing = sorted(set(TARGET) - seen)
    if missing:
        print("\n\nstill wanted (%d):" % len(missing))
        for d in missing:
            print("  PMID %-9s %-12s %s" % (TARGET[d][0], TARGET[d][1], TARGET[d][3]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
