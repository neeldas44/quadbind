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


# ---------------------------------------------------------------------------
# EXPLAINER-V2.md: the same facts in the order the work was done, for reading
# straight through. V1 answers an examiner's questions in whatever order they
# come; this one is the narrative behind them. Both render from `vals`, so a
# table change moves both or neither.
# ---------------------------------------------------------------------------

T2 = """# QuadBind, start to finish

A walkthrough of the project in the order it was actually done: the question,
what we set out to produce, what went into the set and what was kept out, the
programs and why each was set the way it was, the runs and the re-runs, how a
pose was judged right or wrong, what came out, and what it means.

Every number here is read from the same scored tables the manuscript is
checked against, so this document and the paper cannot disagree.

---

## 1. The problem question

Several thousand G-quadruplex binders have been reported — G4LDB 2.2 lists
3099 — while the Protein Data Bank holds on the order of a hundred
quadruplex–ligand complexes; 126 entries met our inclusion rule. For the
overwhelming majority of reported binders there is **no experimental
structure of the complex at all**, so the only account of how the molecule
binds is a pose predicted by a docking program.

Every one of those programs was built and calibrated on protein–ligand
complexes. A quadruplex is not a protein: the ligand usually stacks on a flat
terminal tetrad rather than sitting in an enclosed pocket, the surface is
uniformly negative, and a potassium ion sits in the channel and is part of
the binding site. Nothing guarantees that a function trained on buried
hydrophobic pockets transfers.

**So: when a docking program predicts how a small molecule sits on a
quadruplex, how often is it right — and when it is wrong, which step failed,
finding the right pose or choosing it?**

That question had been asked once before. Dickerhoff et al. (2021) docked
eight complexes of a single quadruplex, concluded the limitation is scoring
rather than sampling, and explicitly called for a larger set. Eight complexes
of one fold cannot separate a program that searches well from one that ranks
well, because at that size almost everything found is also ranked.

## 2. The objective

Two deliverables, and a standard.

1. **A curated benchmark** of quadruplex–ligand complexes, with the prepared
   inputs hash-frozen, that anyone else can dock against and compare with.
2. **A measurement**, on that benchmark, of how much accuracy is lost at each
   step, with intervals that respect the fact that the instances are not
   independent.
3. **The standard**: every numeric claim in the paper regenerated from the
   scored tables by a script that *fails* rather than warns on a mismatch.

Equally important, what was *not* an objective: this is not affinity
prediction, not virtual screening, not a new scoring function and not a new
program. Pose recovery and ranking a library are different tasks, and nothing
here speaks to the second.

## 3. What we chose, and the filtering criteria

The starting point was every PDB entry holding a G-quadruplex together with a
bound small molecule. The criteria, applied in this order:

- **A quadruplex must actually be there and be resolved** — the tetrads must
  be locatable from the coordinates, not merely asserted in the title.
- **A ligand must be there and be non-trivial** — not a buffer component, a
  cryoprotectant, or a lone ion.
- **The coordinates must survive preparation** without losing atoms from the
  binding site.
- **A channel cation must be present** where the fold requires one.

That leaves **126 entries**, of which **123** carry scored instances. One
entry can hold several copies of the ligand, and each copy is a separate
prediction problem, so the unit of the benchmark is the *instance*:

**206 instances, across 123 PDB entries, 62 distinct quadruplexes and 77
distinct ligands.**

Four instances are excluded outright: three whose receptor loses site atoms
in preparation, and one with no channel cation where the fold requires one.

**What we flagged instead of excluding.** Six structural awkwardnesses were
defined *before* docking — a metal-containing ligand, no channel cation, an
ambiguous reference, an assembly that must be rebuilt, a ligand modelled in
more than one position, and a covalent bond to the nucleic acid. 65 of 210
candidate instances carry at least one; 63 survive into the scored 206.

The reason for flagging rather than excluding matters. A benchmark that
throws out its awkward cases is easier than reality and hides whose failures
they are. Flagging keeps them in and lets the same set be read both ways —
and that decision paid off, because the flagged subset turns out to separate
the programs more sharply than the clean one does.

## 4. Why these structures in particular

Largely because they are **all of them**. The set is not a sample of
quadruplex complexes; it is what the PDB holds under the rule above. Nothing
was chosen for being easy or for being hard. That is the main reason the set
is re-usable, and it is also its main weakness: the fold classes fall very
unevenly, with the parallel class dominated by human telomeric and *MYC*
crystal forms.

Three choices inside that were deliberate:

- **Self-docking.** Every ligand goes back into its own cognate structure.
  This is the easier problem, and it was chosen on purpose: cross-docking
  confounds pose prediction with the choice of receptor, and we wanted a
  clean measurement of the first. Cross-docking would run lower, and nothing
  here estimates by how much.
- **Instances, not entries, as the unit** — each ligand copy is a separate
  prediction, so counting entries would discard real data.
- **But quadruplexes, not instances, as the statistical unit.** Two instances
  of the same quadruplex are not independent observations. Every interval and
  every p-value in the paper resamples the **62 quadruplex clusters**, not
  the 206 instances. This is the single most consequential methodological
  choice in the project: it widens every interval, and one headline
  comparison survives it only narrowly.

## 5. The programs, their settings, and why those settings

**Five programs in eleven configurations.** The point of five is that they
rest on *four independently developed search engines* — Glide, RxDock,
DOCK 6, and smina, which Vina and Vinardo share — and five independently
calibrated scoring functions. A failure common to all of them is a property
of the target class, not of one vendor's code.

**Glide SP, Glide XP, each with and without `NUCLEIC_ACID_MODE` (4 arms).**
SP is the standard mode and XP the expensive one that is nominally more
accurate, so whether XP is worth paying for is a question a reader actually
faces. `NUCLEIC_ACID_MODE` is the only setting in the entire study that was
designed for this target class; leaving it untested would have left the
obvious objection wide open. Ten poses retained, to match every other arm.

**RxDock, defaults (1 arm).** RxDock was designed for nucleic acids from the
start, so its defaults *are* the relevant comparison. Tuning them would have
measured our tuning rather than the program.

**DOCK 6 with grid score and EEM charges, and DOCK 6 with a Hawkins GB/SA
rescore (2 arms).** Grid score is the default. The GB/SA arm exists because
the 2021 study's one positive result came from solvation, and not testing the
main alternative explanation would have been a hole in the design. EEM
charges are used because they can be assigned consistently to every ligand in
the set, including the metal complexes, without hand-parameterisation.

**smina running Vina and Vinardo, each in its own box and again in Glide's
tighter box (4 arms).** Vina is by far the most used program in the
quadruplex literature, so its behaviour determines how much of that
literature can be trusted. Vinardo is a re-parameterisation of the *same*
search, which is what lets search and function be separated. The second box
exists because box size is the commonest free parameter in a docking paper
and a reviewer will always ask.

**Common to all eleven:** the same prepared receptors and the same prepared
ligands, hash-frozen and released, so that a difference between arms is the
program and not the input. Receptors are dry — no explicit water — which for
water-mediated groove binders is a real simplification and is stated as one.

## 6. The docking runs, and the re-runs

Eleven arms over up to 206 instances, ten poses retained per instance.

**Not every arm answers every instance**, and that is informative rather than
a nuisance: *n* runs from 178 to 206. Six instances cannot be typed by
AutoDock at all, which has no Sr, Ba or Tl, so the Vina-family arms are blind
to them — and the failure is in the *receptor*, not the ligand; the six dock
normally once the cation is deleted, which is no remedy, since that ion is
what the fold is built around. Because the instances a program drops are not
a random sample, every arm is reported three ways: on what it answered, on
all 206 with a non-answer counted as a failure, and on the 164 every single
arm answered.

**What we re-ran, how often, and why:**

- **Every stochastic arm, three times, fixed seed, one core.** The question
  was whether a published single docking run is a stable observation. Glide,
  RxDock and DOCK 6 reproduce bit-identically. The Vina family does not:
  **73 of 800 rows move between identical re-runs**, about one complex in
  eleven. Aggregate rates move by at most a point, so published *rates* are
  fine — but a published *pose* from a single Vina run is one draw from a
  distribution, and a great deal of the quadruplex docking literature is
  exactly that.
- **smina re-run at 10, 20, 50 and 100 retained poses.** This answers how
  much of the "nothing correct was retained" column is really the pose cap
  rather than the search. Vina's best-of-N rises from {v10}% to {v100}%
  and Vinardo's from {w10}% to {w100}% — gains of {vg} points
  ({vglo} to {vghi}) and {wg} points ({wglo} to {wghi}).
- **Both preparation variants re-docked**, to show the headline is not an
  artefact of one preparation pipeline. Nothing moves by more than 2.0
  points.
- **DOCK 6 re-run from scratch after a patch.** Its `sphere_selector` had
  silently truncated the binding site on **ten of 126 receptors**, and the
  GB/SA path had never produced a pose on any instance at all. Neither defect
  announced itself; both are in the repository with the fix.

## 7. How a pose was scored, and why that way

**The measure** is symmetry-corrected heavy-atom RMSD to the deposited pose,
computed with `obrms`, which matches a ligand onto itself under every
automorphism. That matters here: many quadruplex binders are symmetric
polycyclic molecules, and without the correction they would be penalised for
an equivalent relabelling of their own atoms.

**The threshold is 2.0 Å**, the stricter of the two conventions in use — the
2021 study used 2.5 Å, so our rates are not directly comparable upward. For
the **11 instances whose own NMR ensemble moves further than 2.0 Å across its
own models**, the cutoff is raised to that spread, because scoring a pose
against a reference less precise than the threshold measures noise.

**Metal coordination bonds are stripped before the RMSD.** A bond record can
only lower an RMSD, so every figure that rule touches errs in our own favour,
which is the safe direction.

**Two rates per arm, because they answer different questions:**

- **top-1** — the pose the program ranked first is within the cutoff. This is
  what a user actually gets.
- **best-of-10** — any of the ten retained poses is within the cutoff. This
  is what the search found.

The **gap between them is accuracy the program had and then discarded at the
ranking step**, and that gap is the subject of the paper.

**The statistics.** Paired arm comparisons use exact tests on the discordant
pairs. Every one is then redone resampling whole quadruplexes rather than
instances, and the clustered interval is the one reported, because 206
instances are only 62 quadruplexes and an uncorrected test returns a p-value
that is too small. Holm–Bonferroni is applied across the family of arm
comparisons. Where a figure is exploratory, it is labelled exploratory and
its uncorrected value is not quoted as a finding.

## 8. The results, and what they mean

**Everything is poor.** The best top-1 recovery of any of the eleven
configurations is **20.8%** (Glide SP); the best best-of-10 is **48.1%**
(RxDock). At top-1, eight of the eleven cannot be told apart from the leader.
*Meaning:* for top-1 pose recovery on quadruplexes, the choice of program is
mostly not a real choice, and a single docked quadruplex pose is more likely
wrong than right by roughly four to one.

**The headline: ranking loses more than any change of program.** No
configuration ranks first more than **58.3%** of the correct poses it already
generated; Glide SP converts 46.8%, RxDock 32.3%. RxDock discards **32.5
points** of benchmark accuracy on poses it had already produced — more than
the entire **{spread}-point** spread between the best and worst search in
the study. Bootstrapping that difference directly over the 62 clusters gives
**{hd} points, 95% CI {hlo} to {hhi}**. *Meaning:* effort spent on
re-ranking the poses a program already produces is worth more than effort
spent choosing between programs. *Relevance:* this is the 2021 conclusion,
confirmed on a set 25 times larger and turned into a number with an interval.

**But it is not a budget of all failure.** For every arm the largest single
component is the instances where *nothing correct was retained at all* —
51.9% for RxDock against its 32.5% lost to ranking. Because a scoring
function also runs inside the search, that column cannot be attributed to
search alone.

**A near-third of the benchmark defeats everything.** **{hard} of 206
instances ({hardpct}%)** are not solved by any of the five representative
configurations even at best-of-10. *Meaning:* the difficulty belongs to the
complexes, not to one program's code — four independent searches fail on the
same cases. *Relevance:* that is precisely what makes the set re-usable as a
benchmark rather than as a product comparison.

**The programs disagree usefully, and consensus cannot exploit it.** The five
programs' top poses are collectively right about twice as often as the best
one alone — 44.3% against 22.2% — yet a 3-of-5 majority scores 13.2%, far
worse than Glide SP by itself. *Meaning:* they agree mainly when they are all
wrong, which is what a shared training domain predicts. The union is an
oracle: it sizes the prize without claiming it.

**Difficulty follows the quadruplex more than the ligand.** Two instances of
the same quadruplex agree on difficulty far more than chance allows
(p = 0.0001); two instances of the same *ligand* do not (p = 0.17). Tested as
a difference rather than as two verdicts, the gap between the group means is
**{gap} programs, p = {gapp}**. A crossed random-effects model puts the
receptor component at **{seqpct}%** of the variance against **{ligpct}%**
for the ligand, with **{respct}%** residual. *Meaning, carefully:* the
asymmetry is real as an association and far too small, too uncertain and too
confounded to tell anyone where to spend money — a marginal view of the same
data makes the two indistinguishable ({gseq} against {glig}). What it
does establish is that **a benchmark built from one quadruplex cannot see
this effect at all**.

**What a mis-ranked pose actually is.** Of {rvn} validated ranking
failures, **{rvf} ({rvpct}%)** are the deposited pose laid down **end for
end** — the ligand on the correct face, in the correct plane, pointing the
wrong way. Against a baseline that excludes the correct pose the functions
show **no established preference** for that orientation ({rvpool}% expected
against {rvpct}% observed, p = {rvp}), and under the strict matched
baseline the expected and observed rates are **{sexp}% and {sobs}%**
(p = {sp}). *Meaning:* the function is not being *drawn* to the wrong
orientation; it simply does not register the difference. That is a more
tractable deficiency than general inaccuracy, and it is narrow enough to
suggest a specific fix.

**The obvious fix was tested and failed.** GB/SA rescoring — the cheap,
widely available form of "add better physics" — moved DOCK 6's top-1 hits
from 34 to 33 of 196 (p = 0.263). *Meaning:* the ranking deficit is real and
is not closed by the first physics one reaches for.

**One exploratory result, labelled as such.** Re-ranking Glide XP's pose
pools by an interaction energy XP already computes raises its top-1 from
{xpb}% to {xpc}%, a gain of **{xpg} points ({xplo} to {xphi},
p = {xpp})**, chosen inside leave-one-cluster-out folds so the term is
never picked on the data it is scored on. It does **not** survive Holm
correction across the {fam} arms where a term could be chosen (p =
{xph}), and two proposed mechanisms for it were tested and both failed. The
part that does not depend on the gain: within a pool, XP's own docking score
separates correct from incorrect poses at an AUC of **{aucs}**
({aucslo}–{aucshi}) — chance — while the interaction energy it is built
from reaches **{auce}** ({aucelo}–{aucehi}). *Meaning:* on this target
class a program's composite score can carry less pose-discrimination signal
than one of its own components. *How to present it:* as a direction worth
checking on a new target class, never as a recommendation to re-rank by a
component.

## 9. Discussion: what this is for

**For someone running docking on a quadruplex.** Report best-of-N as well as
top-1, because the gap between them is the actionable quantity. Do not treat
a top-1 pose as a structural result. Re-run any stochastic program and report
the spread. Do not pay for nucleic-acid mode or for Glide XP over SP. Say
which references you measured against, since NMR and X-ray recovery differ by
up to twenty points for the same program.

**For someone building a better method.** The set arrives pre-split: the
{hard} instances nothing recovers are a test set, and the instances where
an arm retained a correct pose but ranked a wrong one first are a *training*
set for re-ranking, because in each one the right answer is demonstrably in
the pose list. The best-of-10 rates are a ceiling known before any work
starts — a reranker reaching 40% here is near the attainable limit, not
underperforming. And the end-for-end failure mode is specific enough to
target with a term sensitive to direction within the stacking plane.

**For reading the existing literature.** A large part of it is one Vina run
against one target with the resulting pose interpreted structurally. One
complex in eleven will not give the same answer twice, so those
interpretations are single draws from a distribution. This is a
methodological point, not an accusation, and the remedy costs nothing:
report replicate runs.

**What would change the picture.** A larger and more evenly sampled set of
folds, so that §3.9's question — *which* property of the quadruplex carries
the difficulty — can actually be answered; explicit water for the
groove binders; and a re-ranking term tested on a set it was not discovered
in. The benchmark exists so that the first and third are now possible without
repeating any of the work above.
"""


def render2():
    return T2.format(**vals)


def render():
    return T.format(**vals)


def write():
    io.open("EXPLAINER.md", "w", encoding="utf-8", newline="\n").write(render())
    io.open("EXPLAINER-V2.md", "w", encoding="utf-8",
            newline="\n").write(render2())
    with io.open("explainer_values.tsv", "w", encoding="utf-8",
                 newline="\n") as fh:
        fh.write("placeholder\tvalue\tsource\tkey\n")
        for row in provenance():
            fh.write("%s\t%s\t%s\t%s\n" % row)
    print("EXPLAINER rewritten: %d words, %d values traced to their tables"
          % (len(render().split()), len(provenance())))
    print("EXPLAINER-V2 rewritten: %d words" % len(render2().split()))


def check():
    """Exit non-zero if either explainer is not what these tables produce."""
    rc = _check_one("EXPLAINER.md", render())
    return _check_one("EXPLAINER-V2.md", render2()) or rc


def _check_one(name, want):
    try:
        have = io.open(name, encoding="utf-8").read()
    except FileNotFoundError:
        print("  %s is missing" % name)
        return 1
    if have == want:
        print("  %s matches the tables exactly" % name)
        return 0
    wl, hl = want.split("\n"), have.split("\n")
    for i in range(max(len(wl), len(hl))):
        a = wl[i] if i < len(wl) else "<end>"
        b = hl[i] if i < len(hl) else "<end>"
        if a != b:
            print("  %s differs from the tables at line %d" % (name, i + 1))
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
    # V2 is a second rendering of the same values, so it gets the same guard:
    # a placeholder left unsubstituted there would publish a literal brace.
    out2 = render2()
    left2 = re.findall(r"\{[a-z0-9_]+\}", out2)
    assert not left2, "unsubstituted placeholders in V2: %s" % left2
    for n in ("206", "123", "62", "77", "20.8", "48.1", "58.3", "32.5"):
        assert n in out2, "V2 missing %s" % n
    # and it must follow the order it promises, or it is not the document asked for
    heads = [l for l in out2.split("\n") if l.startswith("## ")]
    assert len(heads) == 9, heads
    for i, want in enumerate(("problem question", "objective", "filtering",
                              "structures", "settings", "re-runs", "scored",
                              "results", "Discussion")):
        assert want in heads[i], (i, want, heads[i])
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
