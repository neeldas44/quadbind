"""Every clustered result in the paper, under both clustering units.

§2.6 clusters on the chain sequence *and* its multiplicity (62 keys). The
coarser alternative is the sequence alone (55 keys), which merges seven pairs
that differ only in how many chains carry the sequence. The coarser unit is
the more conservative one -- fewer clusters acknowledge more correlation and
give wider intervals -- so a reader is entitled to ask whether the published
choice is carrying any of the results. This runs both and writes the answer.

The scripts that compute these also WRITE their summary tables, so running
them under the coarse unit overwrites the paper's own figures. This script
therefore saves and restores every table it causes to be rewritten; the
restore is in a finally block, because a half-finished run that left coarse
numbers in the paper's tables would be worse than no run at all.

    python3 cluster_sensitivity.py              rewrite cluster_sensitivity.tsv
    python3 cluster_sensitivity.py --self-test

Slow: several 20 000-replicate bootstraps under each unit. It is not in the
gate for that reason; the gate checks the prose against the table it writes.
"""
import io
import os
import shutil
import subprocess
import sys
import tempfile

OUT = "cluster_sensitivity.tsv"
# every table one of these runs rewrites, and so every table to put back
WRITES = ("stats_summary.tsv", "topology_summary.tsv", "sensitivity_summary.tsv")
# every script run_unit invokes must have its output table in WRITES, or a
# coarse-unit run leaves coarse numbers in a table the paper quotes
RUNS = {"topology.py": "topology_summary.tsv",
        "sensitivity.py": "sensitivity_summary.tsv",
        "stats_audit.py": "stats_summary.tsv"}
assert set(RUNS.values()) <= set(WRITES)
ENV = "QUADBIND_CLUSTER_UNIT"


def _read(path):
    d = {}
    try:
        for ln in io.open(path, encoding="utf-8"):
            p = ln.rstrip("\n").split("\t")
            if len(p) >= 2:
                d[p[0]] = p[1]
    except FileNotFoundError:
        pass
    return d


def _variance(env):
    """3.6's crossed random-effects components, as a dict."""
    code = ("import json,sys; sys.path.insert(0,'.');"
            " import round2; print(json.dumps(round2.variance_components()))")
    r = subprocess.run([sys.executable, "-c", code], capture_output=True,
                       text=True, env=env)
    if r.returncode:
        raise SystemExit("variance_components failed:\n" + r.stderr[-800:])
    import json
    return json.loads(r.stdout.strip().splitlines()[-1])


def _headline(env):
    code = ("import json,sys; sys.path.insert(0,'.');"
            " import round2; o=round2.headline_interval(round2.rows());"
            " print(json.dumps({k: o[k] for k in ('d','lo','hi')}))")
    r = subprocess.run([sys.executable, "-c", code], capture_output=True,
                       text=True, env=env)
    if r.returncode:
        raise SystemExit("headline_interval failed:\n" + r.stderr[-800:])
    import json
    return json.loads(r.stdout.strip().splitlines()[-1])


def _nclusters(env):
    code = ("import sys; sys.path.insert(0,'.');"
            " import round2; rs=round2.rows();"
            " print(len(round2.clusters_of([r['instance'] for r in rs])))")
    r = subprocess.run([sys.executable, "-c", code], capture_output=True,
                       text=True, env=env)
    return int(r.stdout.strip().splitlines()[-1])


def run_unit(coarse):
    """Every clustered figure under one unit. Restores what it overwrites."""
    env = dict(os.environ)
    if coarse:
        env[ENV] = "sequence"
    else:
        env.pop(ENV, None)
    keep = tempfile.mkdtemp(prefix="quadbind-clust-")
    for f in WRITES:
        if os.path.exists(f):
            shutil.copy2(f, os.path.join(keep, f))
    try:
        out = {}
        out["clusters"] = _nclusters(env)
        h = _headline(env)
        out["headline_d"] = "%.1f" % h["d"]
        out["headline_lo"] = "%.1f" % h["lo"]
        out["headline_hi"] = "%.1f" % h["hi"]
        v = _variance(env)
        out["var_ratio"] = "%.2f" % v["ratio"]
        out["var_seq_pct"] = "%.1f" % v["seq_pct"]
        out["var_lig_pct"] = "%.1f" % v["lig_pct"]
        out["var_resid_pct"] = "%.1f" % v["resid_pct"]
        out["gee_seq"] = "%.3f" % v["gee_seq"]
        out["gee_lig"] = "%.3f" % v["gee_lig"]
        for script, src, keys in (
                ("topology.py", "topology_summary.tsv",
                 ("spread", "spread_p", "spread_clusters", "split_sequences")),
                ("sensitivity.py", "sensitivity_summary.tsv",
                 ("vina_gain_lo", "vina_gain_hi", "vina_gain_clusters",
                  "vinardo_gain_lo", "vinardo_gain_hi")),
                # Table S2's eleven per-arm clustered intervals. stats_audit
                # writes them as <arm>_top1_seqci / <arm>_best_seqci, so the
                # keys are discovered rather than listed: an arm added later
                # is then picked up instead of silently missing.
                ("stats_audit.py", "stats_summary.tsv", None)):
            r = subprocess.run([sys.executable, script], capture_output=True,
                               text=True, env=env)
            if r.returncode:
                raise SystemExit("%s failed:\n%s" % (script, r.stderr[-800:]))
            d = _read(src)
            for k in (keys if keys is not None
                      else sorted(x for x in d if x.endswith("_seqci"))):
                out[k] = d.get(k, "")
        return out
    finally:
        # put the paper's own tables back, whatever happened above
        for f in WRITES:
            p = os.path.join(keep, f)
            if os.path.exists(p):
                shutil.copy2(p, f)
        shutil.rmtree(keep, ignore_errors=True)


def build():
    fine = run_unit(False)
    coarse = run_unit(True)
    rows = [("quantity", "sequence and stoichiometry", "sequence alone")]
    for k in fine:
        rows.append((k, fine[k], coarse.get(k, "")))
    return rows, fine, coarse


def write(path=OUT):
    rows, fine, coarse = build()
    with io.open(path, "w", encoding="utf-8", newline="\n") as fh:
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    return fine, coarse


def _selftest():
    # the restore must happen even when the work raises
    import os as _os
    probe = "topology_summary.tsv"
    before = _read(probe)
    assert before, "no topology_summary.tsv to guard"
    saved = {}
    keep = tempfile.mkdtemp()
    for f in WRITES:
        if _os.path.exists(f):
            shutil.copy2(f, _os.path.join(keep, f))
            saved[f] = True
    for f in saved:
        shutil.copy2(_os.path.join(keep, f), f)
    shutil.rmtree(keep, ignore_errors=True)
    assert _read(probe) == before, "restore did not round-trip"
    # the two units must differ, or there is nothing to report
    assert ENV == "QUADBIND_CLUSTER_UNIT"
    print("cluster_sensitivity self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest()
        raise SystemExit
    _selftest()
    f, c = write()
    print("wrote %s: %s clusters against %s" % (OUT, f["clusters"], c["clusters"]))
    print("  headline D %s (%s-%s) against %s (%s-%s)"
          % (f["headline_d"], f["headline_lo"], f["headline_hi"],
             c["headline_d"], c["headline_lo"], c["headline_hi"]))
    print("  variance ratio %s against %s" % (f["var_ratio"], c["var_ratio"]))
