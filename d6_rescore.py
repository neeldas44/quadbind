"""Re-rank a DOCK 6 rescored mol2 by its GB/SA score.

dock6 writes rescored poses in INPUT order, not score order -- verified on
2JT7_DMY_B7, whose output ran -28.15, -28.47, -26.16, -23.92. Without this
step the GB/SA arm's top-1 pose would simply be the grid arm's top-1 with a
GB/SA number attached, so the arm would test nothing.

Note what this arm can and cannot show. The ten poses are the grid arm's ten,
so best-of-10 is identical BY CONSTRUCTION and only top-1 carries information.
That is the point: it asks whether a better scoring function picks the right
pose out of an unchanged sample, which is exactly the sampling-versus-scoring
question, and it is the one comparison here that isolates scoring completely.

  python3 d6_rescore.py <rescored.mol2> <out.mol2> [--self-test]
"""
import re
import sys

KEY = "Hawkins_GBSA_Score:"


def split_molecules(text):
    """Each record starts at @<TRIPOS>MOLECULE, keeping any comment above it."""
    parts = text.split("@<TRIPOS>MOLECULE")
    out = []
    for p in parts[1:]:
        out.append("@<TRIPOS>MOLECULE" + p)
    return out


def score_of(block):
    m = re.search(re.escape(KEY) + r"\s*(-?\d+\.?\d*)", block)
    # A pose with no score sorts last rather than crashing the run; it is
    # reported by the caller, not silently dropped.
    return float(m.group(1)) if m else float("inf")


def rerank(text):
    mols = split_molecules(text)
    scored = [(score_of(m), i, m) for i, m in enumerate(mols)]
    # Lower (more negative) is better. The original index breaks ties so the
    # order is deterministic rather than dependent on sort implementation.
    scored.sort(key=lambda t: (t[0], t[1]))
    missing = sum(1 for s, _, _ in scored if s == float("inf"))
    return "".join(m for _, _, m in scored), len(mols), missing


def self_test():
    doc = ""
    for s in (-20.0, -50.0, -35.0):
        doc += "@<TRIPOS>MOLECULE\nlig\n##### %s %.6f\n" % (KEY, s)
    out, n, missing = rerank(doc)
    assert n == 3 and missing == 0, (n, missing)
    got = [float(x) for x in re.findall(re.escape(KEY) + r"\s*(-?\d+\.\d+)", out)]
    assert got == [-50.0, -35.0, -20.0], got
    # A record with no score must survive and sort last, not vanish.
    out2, n2, miss2 = rerank(doc + "@<TRIPOS>MOLECULE\nlig\n")
    assert n2 == 4 and miss2 == 1, (n2, miss2)
    assert out2.count("@<TRIPOS>MOLECULE") == 4
    assert out2.rstrip().endswith("lig"), "unscored record should sort last"
    print("self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        self_test()
    else:
        src, dst = sys.argv[1], sys.argv[2]
        with open(src) as f:
            text = f.read()
        out, n, missing = rerank(text)
        with open(dst, "w") as f:
            f.write(out)
        print("reranked %d poses by GB/SA%s"
              % (n, " (%d had no score)" % missing if missing else ""))
