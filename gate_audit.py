"""Mutation audit of the gate itself: would a check notice a wrong number?

`verify_doc.py` re-derives every figure in the manuscript and reports what
does not match. That only protects the paper if each check would actually
FAIL on a wrong value. A check can pass for the wrong reason, and two in this
project did:

  * an either() whose first alternative derived the sequence count over all
    320 triage rows instead of the 123 scored entries. It could never match
    the abstract, and the second alternative asked only for the entry count,
    so the broken half was never reached and nothing said so.
  * a check named for 3.6 whose phrasing existed only in 5, so cutting 5
    removed its only guard while the label still claimed 3.6 was covered.

Neither was found by reading. Both were found by moving prose underneath
them. This runs the test directly instead: every needle-based check is
re-evaluated with its figures corrupted, and any that still passes is
reported. Numbers spelled as words are corrupted too, since four checks
state theirs that way.

Checks written as inline `c.ok += 1` assertions are not needle matches and
cannot be corrupted generically; the count of those is reported so the
coverage is honest rather than implied.

    python3 gate_audit.py            report, exit non-zero if any check is weak
    python3 gate_audit.py --self-test
"""
import re
import sys

WORDS = ["one", "two", "three", "four", "five", "six", "seven", "eight",
         "nine", "ten", "eleven", "twelve", "thirteen", "fourteen", "fifteen",
         "sixteen", "seventeen", "eighteen", "nineteen", "twenty", "thirty",
         "forty", "fifty", "sixty", "seventy", "eighty", "ninety", "hundred",
         "twenty-nine", "thirty-one", "thirty-two", "thirty-eight",
         "thirty-nine", "forty-one", "forty-four"]
WRX = re.compile(r"\b(" + "|".join(sorted(WORDS, key=len, reverse=True)) +
                 r")\b", re.I)
NEEDLE = ("text", "flow", "either")
NUMERIC = ("row", "rates", "triples")


def bump(t):
    """Return `t` with every figure in it changed to a different one."""
    t = re.sub(r"\d", lambda m: str((int(m.group()) + 5) % 10), t)

    def w(m):
        s = m.group(1)
        r = "ninety-seven" if s.lower() != "ninety-seven" else "eleven"
        return r.capitalize() if s[0].isupper() else r
    return WRX.sub(w, t)


def shift(v):
    """Add 11 to every number in a nested expectation, keeping its shape."""
    if isinstance(v, (list, tuple)):
        return type(v)(shift(x) for x in v)
    return v + 11.0 if isinstance(v, (int, float)) else v


def mutable(t):
    return bool(re.search(r"\d", t)) or bool(WRX.search(t))


def audit():
    sys.path.insert(0, ".")
    import verify_doc as V
    strong, weak, inert = [], [], []

    def wrap(name):
        orig = getattr(V.Check, name)

        def f(self, what, *a, **k):
            before = self.ok
            orig(self, what, *a, **k)
            if self.ok <= before:
                return                      # already failing; the gate says so
            if name in NEEDLE:
                src = a[0] if name != "either" else a[0]
                ok = mutable(src) if name != "either" else any(
                    mutable(n) for n in src)
                if not ok:
                    inert.append((name, what))
                    return
                probe = (bump(a[0]),) if name != "either" else (
                    [bump(n) for n in a[0]],)
            elif name in NUMERIC:
                # triples() nests its expectations one level deeper than
                # row() and rates(), so shift numbers wherever they sit.
                probe = (a[0], shift(a[1])) + tuple(a[2:])
            else:
                return
            ok0, bad0 = self.ok, list(self.bad)
            orig(self, "PROBE", *probe, **k)
            survived = self.ok > ok0
            self.ok, self.bad = ok0, bad0   # the probe must leave no trace
            (weak if survived else strong).append((name, what))
        setattr(V.Check, name, f)

    for n in NEEDLE + NUMERIC:
        wrap(n)
    c = V.Check()
    try:
        V.run(c)
    except SystemExit:
        pass
    return c.ok, strong, weak, inert


def _selftest():
    assert bump("20.8% and 44") == "75.3% and 99", bump("20.8% and 44")
    assert bump("Thirty-eight p-values") == "Ninety-seven p-values"
    assert bump("four sequences") == "ninety-seven sequences"
    assert mutable("48.1%") and mutable("Twenty-two") and not mutable("the fold")
    # a corrupted needle must differ, or the probe proves nothing
    for t in ("p = 0.027", "64 of 206", "Thirty-eight"):
        assert bump(t) != t, t
    assert shift([1.0, [2.0, 3.0]]) == [12.0, [13.0, 14.0]], shift([1.0])
    assert shift(("a", 1)) == ("a", 12.0)
    print("gate_audit self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest()
        raise SystemExit
    _selftest()
    total, strong, weak, inert = audit()
    reached = len(strong) + len(weak) + len(inert)
    print("%d checks in the gate; %d are needle or table matches, audited here"
          % (total, reached))
    print("  %d fail when their figure is corrupted" % len(strong))
    print("  %d still pass with a wrong figure" % len(weak))
    print("  %d have no figure to corrupt" % len(inert))
    print("  %d are inline assertions, not reachable by this method"
          % (total - reached))
    for n, w in weak + inert:
        print("    %-8s %s" % (n, w))
    raise SystemExit(1 if weak or inert else 0)
