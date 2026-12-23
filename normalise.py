"""Put every binding constant on one scale, and check the table's shape.

affinities.tsv was filled in over many papers, each using its own units -- uM-1,
M-1, nM, uM, mM -- because changing a paper's own units while transcribing is
how transcription errors happen. The conversion belongs here, once, where it
can be tested.

Dissociation and association constants are reciprocals, so both become Ka in
M-1 and anything comparable lands in one column. Ranges ("11.2-12.6") and
bounds (">=20") are carried through as text and left out of the numeric column:
a range is not a measurement, and averaging it would invent precision.

Writes affinities_norm.tsv. Run: python normalise.py
"""
import re
import sys

PER_M = {"M-1": 1.0, "uM-1": 1e6, "mM-1": 1e3, "nM-1": 1e9}
MOLAR = {"M": 1.0, "mM": 1e-3, "uM": 1e-6, "nM": 1e-9, "pM": 1e-12}
NUM = re.compile(r"^-?\d+(\.\d+)?([eE][-+]?\d+)?$")


def scalar(text):
    """The value as a float, or None when it is a range, a bound or blank."""
    t = (text or "").strip()
    return float(t) if NUM.match(t) else None


def ka_per_M(value, unit):
    """Association constant in M-1, from either a Ka or a Kd."""
    v = scalar(value)
    if v is None or v == 0:
        return None
    if unit in PER_M:
        return v * PER_M[unit]
    if unit in MOLAR:
        return 1.0 / (v * MOLAR[unit])
    return None


def selftest():
    assert scalar("1.72e6") == 1.72e6 and scalar("-2") == -2.0
    assert scalar("11.2-12.6") is None and scalar(">=20") is None
    assert scalar("") is None
    # 1 uM-1 is 1e6 M-1; a Kd of 1 uM is the same affinity.
    assert ka_per_M("1", "uM-1") == 1e6
    assert abs(ka_per_M("1", "uM") - 1e6) < 1
    # 54 nM binds ~18.5 million times more tightly than 1 M.
    assert abs(ka_per_M("54", "nM") - 1.85e7) < 1e5
    assert ka_per_M("1.71", "mM") is not None
    assert ka_per_M("9.1", "C") is None     # a melting shift is not an affinity
    assert ka_per_M("", "nM") is None
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    rows = [l.rstrip("\n").split("\t") for l in open("affinities.tsv",
                                                     encoding="utf-8") if l.strip()]
    head, body = rows[0], rows[1:]
    bad = [i + 2 for i, r in enumerate(body) if len(r) != len(head)]
    if bad:
        print("rows with the wrong field count: %s" % bad)
        return 1
    ci = {c: i for i, c in enumerate(head)}

    out, n_ka, n_tm = [], 0, 0
    for r in body:
        assay, val, unit = r[ci["assay"]], r[ci["value"]], r[ci["unit"]]
        ka = tm = ""
        if assay.lower() in ("kd", "ka", "kb", "logk", "k"):
            if assay.lower() == "logk":
                v = scalar(val)
                if v is not None:
                    ka = "%.3g" % (10 ** v)
            else:
                k = ka_per_M(val, unit)
                if k is not None:
                    ka = "%.3g" % k
            if ka:
                n_ka += 1
        elif assay.lower().startswith(("dtm", "dt1", "tm")):
            v = scalar(val)
            if v is not None:
                tm = "%g" % v
                n_tm += 1
        out.append(r + [ka, tm])

    with open("affinities_norm.tsv", "w", encoding="utf-8") as fh:
        fh.write("\t".join(head + ["Ka_per_M", "dTm_C"]) + "\n")
        for r in out:
            fh.write("\t".join(r) + "\n")

    print("\nrows %d over %d entries" % (len(body),
          len({r[0] for r in body})))
    print("comparable association constants : %d" % n_ka)
    print("comparable melting shifts        : %d" % n_tm)
    print("text-only (ranges, bounds)       : %d" % (len(body) - n_ka - n_tm))
    cats = {}
    for r in body:
        cats[r[ci["cation"]]] = cats.get(r[ci["cation"]], 0) + 1
    print("\ndistinct ionic conditions: %d" % len(cats))
    for k, v in sorted(cats.items(), key=lambda kv: -kv[1]):
        print("  %-45s %d" % (k or "(blank)", v))
    print("\nwrote affinities_norm.tsv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
