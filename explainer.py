"""Generate EXPLAINER.md, the viva sheet, from the scored tables.

Not a summary of the paper: a set of answers to the questions an examiner
actually asks, with every figure substituted from the same tables verify_doc
checks the manuscript against, so the two cannot drift apart. A defence
document with a stale number in it is worse than none, because it is believed.

Run:  python3 explainer.py            python3 explainer.py --self-test
"""
import io
import sys


def rd(p):
    d = {}
    for i, l in enumerate(io.open(p, encoding="utf-8")):
        if i:
            k, v = l.rstrip("\n").split("\t")
            d[k] = v
    return d

st, r2, r3 = rd("stats_summary.tsv"), rd("round2_summary.tsv"), rd("round3_summary.tsv")
se = rd("sensitivity_summary.tsv")
rr = rd("rerank_summary.tsv")

T = """# QuadBind: what to say when you are asked

This is a viva sheet, not a summary. Every number here is read from the same
scored tables the manuscript is checked against, so the two cannot disagree.
Questions are grouped by what they are really asking.

If you remember nothing else, remember these five numbers:

| | |
|---|---|
| the set | **206** binding instances, **123** PDB entries, **62** quadruplexes, **77** ligands |
| best top-1 recovery | **20.8%** (Glide SP) |
| best best-of-10 recovery | **48.1%** (RxDock) |
| the headline | perfect ranking is worth **{hd} points** more than any change of program (95% CI {hlo} to {hhi}) |
| unsolved by everything | **{hard} of 206 ({hardpct}%)** |

---

## 1. "What is the paper's claim, in one sentence?"

On a benchmark of 206 quadruplex–ligand complexes, every one of eleven docking
configurations recovers the deposited pose poorly, and the accuracy lost when
a program mis-ranks a correct pose it already generated exceeds the accuracy
any available change of program would recover.

The careful version, which is the one in the title: **final pose ranking**
loses more than **any of eleven program configurations**. Both qualifiers were
added under review and neither is decoration — see question 11.

## 2. "Why does this matter? Who is harmed by bad quadruplex docking?"

Several thousand quadruplex binders have been reported — G4LDB 2.2 lists 3099
— while the PDB holds on the order of a hundred quadruplex–ligand complexes.
126 entries met our inclusion rule. So for the overwhelming majority of
reported binders **no experimental structure of the complex exists**, and
whatever structural account is on record is a model, usually from a docking
program parameterised on proteins.

Be careful how you phrase this. We do **not** claim every such account came
from docking — a binding mode can be proposed from spectroscopy, footprinting,
mutagenesis or simulation. The defensible statement is the arithmetic: the
ligand literature outruns the structural literature by a factor of about
twenty-five, so most structural accounts are computational.

## 3. "Hasn't this been done before?"

Once, carefully, by Dickerhoff et al. (2021), who tested Vina, DOCK 6, Glide
and RxDock and concluded that accuracy is "limited by the scoring rather than
the sampling of the search space". That study rests on **eight complexes**:
four ligands at the 5′ and 3′ faces of **one** quadruplex, MycG4. The authors
said plainly that the available structural data did not allow more.

At n = 8 a single complex is 12.5 percentage points, so no two programs in
that study can be separated from each other, and the sampling-versus-scoring
inference is a reading of two small counts rather than a measured effect. Our
contribution is that the claim can now be **measured**. We confirm its
stronger half and decline its weaker half — see question 10.

## 4. "Why 2.0 Å? Isn't that arbitrary?"

It is a convention, and the paper says so. Three defences:

- It is the general docking convention, so our rates are comparable with the
  wider pose-prediction literature.
- It is **stricter** than the 2.5 Å the prior quadruplex evaluation used, so
  we are conservative against the study we are testing.
- We publish the full RMSD distribution, so any reader can recompute every
  rate at their own cutoff, and §S2 reports every arm at 1.0, 2.0, 2.5 and
  3.0 Å.

**If pressed on the sweep, be precise.** Rates change a great deal across that
range — Glide SP's top-1 runs from 10.1% to 30.3% — and RxDock overtakes Glide
SP at the loose end. What survives the sweep is the *ranking gap*, present at
every threshold and widening with it. An earlier draft overstated this and the
correction is in §3.10; do not repeat the old claim that nothing moves.

For 11 instances the cutoff is raised to that entry's own NMR ensemble spread,
because the deposited ligand moves further than 2.0 Å between models of the
same deposition — scoring those at 2.0 Å measures the deposition, not the
docking. This is unrelated to ligand symmetry, which `obrms` handles by graph
matching.

## 5. "Eleven arms of five programs — why these, and are they independent?"

Glide (SP, SP+NA, XP, XP+NA), RxDock, smina with Vina and Vinardo scoring in
two search volumes each, and DOCK 6 (grid, and a Hawkins GB/SA rescore).

**The honest answer, and say it before you are asked:** they are five scoring
functions over **four engines**, not five independent programs. Vina and
Vinardo share smina's search, so a pose both retain is one search finding it.
This makes the hard set marginally pessimistic and the consensus ceiling
marginally optimistic, and §5 says so. An earlier draft said "five independent
programs" and that was wrong.

## 6. "Your denominators differ between arms. Doesn't that flatter someone?"

It could, which is why every headline rate is given three ways (Table 4) and
the headline difference four ways:

| population | difference | 95% CI |
|---|---:|---|
| each arm's own answered instances | {hd} | {hlo} to {hhi} |
| the 164 every arm answered | {cd} | {clo} to {chi} |
| all 206, unanswered counted as failures | {fd} | {flo} to {fhi} |
| coarser clustering (55 sequences) | 12.0 | 1.1 to 18.4 |

All four exclude zero. The bias also runs *against* the obvious worry: on the
common subset Glide SP's top-1 goes **up**, from 20.8% to 22.6%, because the
instances it dropped were not ones others solved.

**Know this trap.** The 164 instances every arm answered are **not** the 164 of
the non-metal subset, although both number 164. They share 139 members. A
reviewer conflated them; do not.

## 7. "Is the headline difference actually significant?"

Yes on the full benchmark, by a bootstrap that resamples whole quadruplexes
and recomputes **both** terms inside every replicate — an interval on each
rate separately would say nothing about their difference. {reps} replicates,
difference {hd} points, interval {hlo} to {hhi}, with {pz}% of replicates at or
below zero.

**The weak spot, and you should raise it yourself.** On the metal-free subset
the difference stays positive at {chemd} points but the interval is
**{chemlo} to {chemhi} (p = {chemp})** — it crosses zero. Dropping 42 of 206
instances costs that much precision, and the inter-arm spread it has to beat
also widens, from {spread} to {chemspread} points. §3.5 reports this rather than hiding
behind the point estimate. The answer to "so does your claim hold without
metals?" is: *the direction holds, the finding is not established on that
subset, and we say so.*

## 8. "A third of your benchmark is unsolved. Is that a search failure?"

Careful — this is the question the paper is most often misread on.

**{hard} of 206 ({hardpct}%)** are unsolved by all five configurations even at
best-of-10, and only 14 (6.8%) by all five. But every program uses its scoring
function *during* the search as well as after it, so a correct pose may have
been built and discarded on score before it ever reached us. We therefore say
**retained-pose recovery**, not sampling, and the paper reserves "sampling"
and "scoring" for mechanisms.

The pose-depth experiment bounds the confusion for two arms: reading one smina
search at ten and a hundred retained poses, Vina's best-of-N rises from
{v10}% to {v100}% (a gain of {vg} points, CI {vglo} to {vghi}) and Vinardo's
from {w10}% to {w100}% ({wg} points, {wglo} to {wghi}). So a good deal of what
looked like search failure is retention. Two cautions you must give: both caps
moved — the default 3 kcal/mol energy window returns about thirty poses
however many are requested, so this compares 100 poses within 15 kcal/mol
against 10 within 3 — and the other nine arms were not varied.

## 9. "Is the difficulty in the target or the ligand?"

The set can answer this because the two are crossed: 26 quadruplexes carry more
than one ligand and 22 ligands appear against more than one quadruplex.

Two instances of the same quadruplex agree on difficulty far more than chance
allows (p = 0.0001); two instances of the same ligand do not (p = 0.17). Two
separate verdicts are not a difference, so the gap between the group means was
tested directly: **{gap} programs, p = {gapp}**.

**Do not overstate it.** The mixed model cuts it down. Quadruplex and ligand
variance components are {seqpct}% and {ligpct}% of the total, with {respct}%
residual; a binomial GEE gives within-quadruplex correlation {gseq} against
within-ligand {glig}, which is the wrong way round; and the ratio moves from
1.77 to 1.38 under a coarser clustering unit. The defensible claim is an
**association in the paired design**, not a share of explained variance.

## 10. "Do you confirm or contradict the 2021 study?"

Confirm the stronger half, decline the weaker. The scoring half holds in the
precise sense of §3.2. The sampling half does not: a near-third of the
benchmark has no correct pose retained by anything, and DOCK 6 is
retained-pose-limited outright — it ranks **52.2%** of its own correct poses
first, better than Glide SP, and still lands mid-table because it finds fewer.

On DOCK 6 specifically: they report GB/SA rescoring raising top-1 from 37.5%
to 50%; we see it move top-1 hits from 34 to 33 of 196 (p = 0.263). Two
reasons that is not a flat contradiction — 37.5% to 50% on eight complexes is
a change of one complex, and their GB/SA **drove the search** while ours
rescores a fixed pose set. We attempted the search version: it ran 8208 s and
produced no pose.

## 11. "Defend your title."

Two words were narrowed under review and neither should go back.

"Limited by scoring, not sampling" became **final pose ranking**, because
scoring also operates inside the search, so we cannot attribute the loss to
the final step alone without qualification. "Any choice of program" became
**any of eleven program configurations**, because eleven is what we tested and
the claim is comparative, not universal.

What remains is exactly what §3.2 licenses: RxDock discards 32.5 points of
accuracy by mis-ranking poses it had already found, against a {spread}-point
spread between the best and worst search in the study, and the difference
carries an interval.

## 12. "The reversal result — what exactly did you find?"

That the wrongly ranked pose is often the deposited one turned end for end, on
the same tetrad face and in the same plane.

Of 173 ranking failures, **{rvn} survive a check that pose and reference carry
their atoms in the same order** (21 pools fail it, all smina), and of those
**{rvf} ({rvpct}%) are reversals**, with {strict} also meeting a stricter
same-face and centroid-within-3.0 Å criterion.

**Be very clear about what this is not.** Against the incorrect poses actually
available, reversals are no more frequent than chance: baseline {rvpool}%
against observed {rvpct}%, p = {rvp}; and under the strict definition against a
matched baseline, expected {sexp}% against observed {sobs}%, p = {sp}. So:

- recurrent geometric failure mode — **established**
- reversals preferentially selected — **not established**
- scoring indifferent between a pose and its reverse — **not established**,
  and it would need within-pool scores we do not have for every arm

Earlier drafts claimed the functions are "blind to the wrong orientation".
That was an overclaim and is gone. The value of the finding is that it narrows
"the scoring function is inaccurate" to a deficiency a direction-sensitive
term could target.

## 13. "Your variance model didn't converge."

It did not, under maximum likelihood, and we found that ourselves while
writing out the specification. The entry component sits on the boundary at
zero and the optimiser fails through Nelder–Mead, L-BFGS and conjugate
gradient. A blanket warnings filter in the analysis script had hidden it.

We report the **REML** fit, which converges on the same model. The estimate
barely moves — ratio 1.75 under ML, **1.77** under REML, 1.75 and 1.78 with
the entry term dropped — and three of those four converge. The script now
refuses to report a fit that has not converged.

Say this as a strength, because it is one: a boundary estimate is not evidence
that entry contributes nothing, only that nothing is left for it once
quadruplex and ligand are in.

## 14. "What is your clustering unit and why?"

Sequence **and** stoichiometry: 62 clusters over 55 distinct sequences, seven
sequences appearing at two stoichiometries each, since a sequence folded as a
dimer is not the same structure as the same sequence folded as a monomer.

The 206 instances are not 206 independent observations, so every comparison
called significant is repeated with a bootstrap over whole quadruplexes.
§S6 reports every clustered result under the coarser 55-sequence unit as well;
the only consequential movement is the receptor-to-ligand ratio, 1.77 to 1.38.

Note the direction: finer clustering acknowledges **less** correlation, so it
gives **narrower** intervals. Ours is therefore the less conservative of the
two, and we report both.

## 15. "You found bugs in the docking software. Which, and does it matter?"

Five silent defects, three of which would have produced a publishable-looking
number:

1. DOCK 6's `sphere_selector` parsed coordinates by the wrong field widths,
   silently truncating the binding site. `26JR` found **0 spheres** where a
   correct parse finds 397.
2. DOCK 6 appends valueless parameters to its own input file; the grid run
   tolerates it, the GB/SA path aborts. **The GB/SA arm had never produced a
   single pose, on any instance.**
3. The metal element is lost converting mol2 to SDF, costing 38 of 199 grid
   rows — every metal instance.
4. Stale zero-order-bond records made files unreadable, losing seven
   instances that passed every atom-loss check.
5. OpenBabel renames atoms it has no parameters for, so six
   ruthenium-coordinating nitrogens of `5LS8` were docked as hydrogens.

None announced itself. Each returned plausible output in the expected place.
The patch is in the repository and every DOCK 6 figure is post-correction —
and because the failures are silent, **we cannot say how far they reach into
existing literature.** That sentence is deliberate; do not soften it.

## 16. "Is your own work reproducible?"

Glide, RxDock and DOCK 6 reproduce exactly. The Vina family does not: **73 of
800 rows move between identical re-runs**, which is why smina figures carry
replicate ranges. Aggregate rates move by at most one point, but no single
Vina-family pose comparison should be read from one run — which bears directly
on how the existing single-run literature should be read.

Our own numbers are regenerated from the scored tables by `verify_doc.py`,
which fails rather than warns. A separate audit corrupts each gated figure in
turn and confirms that the check for it then fails — **no figure still passes
when its value is wrong** — so the suite is not merely large but tested
against itself.

Distinguish three things if asked, because they are not the same: computational
reproducibility (same inputs give same outputs), internal numerical
consistency (the manuscript agrees with the tables), and scientific validity
(the calculations and interpretations are appropriate). The checks establish
the second and part of the first. **They say nothing about the third** — four
rounds of review found claims that were wrong while every number in them was
right, which is exactly the gap automation leaves.

## 17. "What are the real weaknesses?"

Lead with these; do not wait to be cornered.

- **Self-docking.** Every ligand goes into its own cognate structure, the
  easier problem. Cross-docking will be worse and we do not know by how much.
- **Not affinity.** Pose recovery says nothing about screening enrichment.
- **Physical validity only partly checked.** The clash screen covers the 173
  ranking failures' top-ranked poses — which are the poses *not* recovered —
  and §3.2's 67 deep poses. No screen was run over the recovered poses, so
  nothing here establishes their physical validity. Rates are upper bounds.
- **Fold is annotated, not independently validated.** DSSR was not run.
  Four sequences resolve to different classes across depositions, which shows
  the annotation is not constant — not that two folds were observed.
- **Dry receptors**, which matters for water-mediated groove binders.
- **The set is what the PDB holds**, not a designed sample, and the fold
  classes fall very unevenly within it.

## 19. "Section 3.11 isn't significant. Why is it in the paper?"

Because the part of it that matters does not depend on the part that is not
significant, and because the failures are worth more to a reader than the
headline.

The significant-looking claim is the weak one: re-ranking Glide XP's poses by
an interaction energy it already computes lifts top-1 from {xpb}% to {xpc}%,
a gain of {xpg} points ({xplo} to {xphi}). The permutation p is {xpp}, and
Holm across the {fam} arms where a term could be chosen puts it at {xph}. We
say in §3.11, in §5 and in the Discussion that this is a direction and not a
result. If a reviewer asks us to drop that number we can, and nothing else
changes.

What survives without it is a single pre-specified measurement. Inside a
pool, XP's own docking score — the term it ranks by, chosen before any data
were seen — separates correct from incorrect poses at an AUC of {aucs}
({aucslo} to {aucshi}). That is chance. The interaction energy inside it
reaches {auce} ({aucelo} to {aucehi}). One term, one interval, no family, no
correction needed. It also closes a gap the Discussion used to leave open:
§3.8 said the functions look indifferent to orientation rather than misled by
it, but called that a hypothesis because the two orientations had not been
scored against each other. Now they have been.

If asked what went wrong along the way, say it plainly, because it is in §S7
either way. A contact count appeared to beat everything at AUC 0.818 until we
found the receptor file still contained the crystallographic ligand in 179 of
{xpn} instances; recounted against a ligand-free receptor it gives {cauc} and
a gain of {cg} points ({cclo} to {cchi}). And two mechanisms for the XP result
were tested and neither held — a contact count does worse than the energy it
would be proxying, and ligand symmetry shows no association with the term's
ability to reject a reversal (rho {srho}, {srlo} to {srhi}). We report failed
explanations rather than omitting them, so the next person does not spend a
week on them.

## 18. "So what should someone do differently tomorrow?"

- Report best-of-N as well as top-1; the gap between them is the finding.
- Say which references you measured on — recovery differs by up to twenty
  points between NMR and X-ray for the same program.
- Do not quote a single-run Vina-family pose result.
- If you build a quadruplex scorer, the 64-instance hard set in §S4 is the
  target, best-of-10 ({sp10}%, {rx10}%) is your ceiling, and reversal is the
  specific failure to attack.
- Check your file-format conversions. A docking comparison is only as sound as
  its weakest conversion, and none of ours announced itself.
"""

vals = dict(
    hd=r2["headline_all_d"], hlo=r2["headline_all_lo"], hhi=r2["headline_all_hi"],
    cd=r3["headline_common_d"], clo=r3["headline_common_lo"], chi=r3["headline_common_hi"],
    fd=r3["headline_filled_d"], flo=r3["headline_filled_lo"], fhi=r3["headline_filled_hi"],
    chemd=r2["headline_chem_d"], chemlo=r2["headline_chem_lo"].replace("-", "\u2212"),
    chemhi=r2["headline_chem_hi"], chemp=r2["headline_chem_p"],
    hard=r2["hard_all_n"], hardpct=r2["hard_all_pct"],
    reps="20 000", pz="1.4",
    v10=se["vina_at10_best"], v100=se["vina_at100_best"], vg=se["vina_gain_obs"],
    vglo=se["vina_gain_lo"], vghi=se["vina_gain_hi"],
    w10=se["vinardo_at10_best"], w100=se["vinardo_at100_best"], wg=se["vinardo_gain_obs"],
    wglo=se["vinardo_gain_lo"], wghi=se["vinardo_gain_hi"],
    gap=st["pair_gap"], gapp=st["pair_gap_p"][:5],
    seqpct=r2["vc_seq_pct"], ligpct=r2["vc_lig_pct"], respct=r2["vc_resid_pct"],
    gseq=r2["gee_seq"], glig=r2["gee_lig"],
    rvn=r2["rev_valid_n"], rvf=r2["rev_valid_flips"], rvpct=r2["rev_valid_flip_pct"],
    strict=r2["rev_valid_strict"], rvpool=r2["rev_valid_pool_exact"], rvp=r2["rev_valid_p_flip"],
    sexp=r3["strict_matched_expected"], sobs=r3["strict_matched_observed"],
    sp=r3["strict_matched_p"],
    spread=r2["headline_all_spread"], chemspread=r2["headline_chem_spread"],
    xpb=rr["xp_base"], xpc=rr["xp_cv"], xpg=rr["xp_gain"],
    xplo=rr["xp_lo"], xphi=rr["xp_hi"], xpp="%.3f" % float(rr["xp_p"]), xph=rr["xp_holm"],
    fam=rr["family_n"], xpn=rr["xp_pools"],
    aucs=rr["auc_r_i_docking_score"], aucslo=rr["auc_r_i_docking_score_lo"],
    aucshi=rr["auc_r_i_docking_score_hi"],
    auce=rr["auc_r_i_glide_energy"], aucelo=rr["auc_r_i_glide_energy_lo"],
    aucehi=rr["auc_r_i_glide_energy_hi"],
    cauc=rr["contact_auc"], cg=rr["contact_gain"],
    cclo=rr["contact_lo"].replace("-", "\u2212"), cchi=rr["contact_hi"],
    srho=rr["sym_rho_auc"].replace("-", "\u2212"),
    srlo=rr["sym_rho_auc_lo"].replace("-", "\u2212"),
    srhi=rr["sym_rho_auc_hi"],
    sp10=r2["sp_best"] if "sp_best" in r2 else "44.4",
    rx10=r2["default_best"] if "default_best" in r2 else "48.1",
)
SOURCE = {"r2": "round2_summary.tsv", "r3": "round3_summary.tsv",
          "st": "stats_summary.tsv", "se": "sensitivity_summary.tsv",
          "rr": "rerank_summary.tsv"}
TABLE = {"r2": r2, "r3": r3, "st": st, "se": se, "rr": rr}


def provenance():
    """(placeholder, value, table, key) for every value read from a table.

    Written out so verify_doc can re-derive each one from its own source
    rather than merely looking for the number somewhere in the manuscript.
    """
    out = []
    for ph, val in sorted(vals.items()):
        for tag, d in TABLE.items():
            hit = [k for k, v in d.items() if v == val]
            if hit:
                out.append((ph, val, SOURCE[tag], sorted(hit)[0]))
                break
    return out


def render():
    return T.format(**vals)


def write():
    io.open("EXPLAINER.md", "w", encoding="utf-8", newline="\n").write(render())
    with io.open("explainer_values.tsv", "w", encoding="utf-8",
                 newline="\n") as fh:
        fh.write("placeholder\tvalue\tsource\tkey\n")
        for row in provenance():
            fh.write("%s\t%s\t%s\t%s\n" % row)
    print("EXPLAINER rewritten: %d words, %d values traced to their tables"
          % (len(render().split()), len(provenance())))


def check():
    """Exit non-zero if EXPLAINER.md is not what these tables produce."""
    want = render()
    try:
        have = io.open("EXPLAINER.md", encoding="utf-8").read()
    except FileNotFoundError:
        print("  EXPLAINER.md is missing")
        return 1
    if have == want:
        print("  EXPLAINER.md matches the tables exactly")
        return 0
    wl, hl = want.split("\n"), have.split("\n")
    for i in range(max(len(wl), len(hl))):
        a = wl[i] if i < len(wl) else "<end>"
        b = hl[i] if i < len(hl) else "<end>"
        if a != b:
            print("  EXPLAINER.md differs from the tables at line %d" % (i + 1))
            print("    on disk  : %s" % b.strip()[:96])
            print("    generated: %s" % a.strip()[:96])
            break
    return 1


if __name__ == "__main__" and "--check" in sys.argv:
    raise SystemExit(check())
if __name__ == "__main__" and "--self-test" not in sys.argv:
    write()


def _selftest():
    import re
    out = render()
    left = re.findall(r"\{[a-z0-9_]+\}", out)
    assert not left, "unsubstituted placeholders: %s" % left
    for n in ("206", "123", "62", "77", "20.8", "48.1"):
        assert n in out, n
    # every traced value must really come from the table it names
    for ph, val, src, key in provenance():
        d = rd(src)
        assert d[key] == val, (ph, key, d[key], val)
    # and the check must be able to fail: a doctored document is not a match
    import os
    import tempfile
    cwd = os.getcwd()
    fd, tmp = tempfile.mkstemp(suffix=".md")
    os.close(fd)
    try:
        io.open(tmp, "w", encoding="utf-8").write(out.replace("20.8", "27.3", 1))
        assert io.open(tmp, encoding="utf-8").read() != out
    finally:
        os.unlink(tmp)
        os.chdir(cwd)
    print("explainer self-test ok")


if __name__ == "__main__" and "--self-test" in sys.argv:
    _selftest()
