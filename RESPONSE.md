# Response to the reviewers

Second round. Every analysis the reviewer listed as essential has been
performed; none needed new docking. Three changed a conclusion, and those come
first. Section and table numbers refer to the revised manuscript. Every figure
quoted here is re-derived from the data by `verify_doc.py`, which now runs 335
checks and fails the build on any mismatch.

---

## 1. Conclusions that changed

### The receptor-versus-ligand variance claim is withdrawn

The reviewer wrote that the Discussion claimed a share of variance no model
had estimated. Correct. We fitted the crossed model (§3.6): recovery at
best-of-10 for each of five independent programs on each of the 167 instances
they all answered, 835 observations, with quadruplex sequence, ligand and PDB
entry entered together as crossed random effects.

| component | variance | share |
|---|---:|---:|
| quadruplex sequence | 0.053 | 22.1% |
| ligand | 0.030 | 12.6% |
| PDB entry | 0.000 | 0.0% |
| residual | 0.158 | 65.3% |

The direction agrees with the paired test, a ratio of 1.75 to 1, but two
thirds of the variance is neither factor, and a marginal view reverses the
order: a binomial GEE gives an exchangeable within-sequence correlation of
0.201 against a within-ligand correlation of 0.219. §3.6 now claims the
asymmetry as an association in the paired design and not as explained
variance; §4 states the withdrawal and draws no spending priority from it.
Statsmodels has no crossed logistic mixed model, so this is a linear mixed
model on a binary outcome; §3.6 says so and reads the components as relative
sizes only.

### The reversal baseline is now exact, and the finding is weaker still

The reviewer was right that removing one correct pose per pool under-corrects:
a pool holds 2.25 correct poses on average. Discarding every correct pose and
counting reversals among the incorrect ones alone moves the baseline from the
29% first reported, through the 33% of the first revision, to **34.6%** against
an observed 37.6% — an enrichment of 1.09-fold, p = 0.395 clustered by
sequence.

### Atom correspondence failed for 21 pools

The reviewer called this a prerequisite for the projection correlation. It is.
Checking all 1600 poses rather than one exemplar found **21 of the 173 pools,
every one of them smina**, in which at least one pose carries the reference's
heavy atoms in a different order. Those pools are excluded. They hold 3 of the
65 reversals, and on the 152 validated rows the finding is slightly stronger:
62 reversals, 40.8%, against an exact baseline of 37.9%, p = 0.388. Under the
strict in-place definition the reviewer specified — same tetrad face and
centroid within 3.0 Å — 52 of 152 qualify, 34.2%, p = 0.720.

Neither definition on either pool approaches significance. §3.8 reports no
preference and states what it has *not* shown: indifference itself would need
within-pool score comparisons the stored output does not carry for every arm.

---

## 2. Analyses added

### The headline comparison now carries an interval (§3.2)

Bootstrapped as specified, recomputing both terms inside every replicate and
resampling whole quadruplex sequences:

> D = 12.0 points, 95% CI 1.5 to 18.6, over 62 sequence clusters and 20 000
> replicates; 1.4% of replicates put D at or below zero.

The interval excludes zero.

### Metal and covalent complexes excluded (§3.5, Table 6b)

Removing all 42 metal-containing and covalently bound instances leaves 164.
Every conclusion survives and two sharpen: Glide SP rises from 20.8% to 24.1%
at top-1 while RxDock falls from 15.5% to 11.6%, and RxDock's ranking deficit
grows from 32.5 to 34.1 points, with D still positive at 10.0.

The result we did not expect is the hard set: with the metal complexes gone the
share of the benchmark no program solves **rises from 31.1% to 35.4%**. The
difficulty of this benchmark is not its metal chemistry.

### Recovery by experimental method (§S2, Table S3)

The set holds 110 X-ray and 96 NMR references, and every arm but Glide
recovers NMR references substantially better: Vinardo 4.8% against 24.0% at
top-1, Vina 6.7% against 16.7%, DOCK 6 grid 12.5% against 24.2%, RxDock's
best-of-10 41.8% against 55.2%. Glide SP is flat. The effect survives the metal
exclusion (Vinardo 3.7% against 20.0%). We report it as an association: method
travels with fold, crystal packing, deposition era and how tightly the ligand
is defined, and §3.9 has already shown fold cannot be separated from those at
this size. A sixth recommendation in §4 now tells readers to state the
composition of their reference set.

### Clash screen (§S2)

Every top-ranked pose of the 173 ranking failures was measured against its own
prepared receptor. The closest heavy-atom contact has a median of 2.91 Å and a
minimum of 2.43 Å; none falls below 2.0 Å. This is intermolecular clash only,
not internal geometry or stereochemistry, and §5 says so; the rates remain
upper bounds.

### Literature (§1)

A paragraph now covers the RNA docking literature and its convergence on
scoring as the limiting step — Zhou et al. (2021) for the review position,
AnnapuRNA (Stefaniak & Bujnicki, 2021) and RmsdXNA (Tan et al., 2024) for
nucleic-acid-specific functions, RNAPosers (Chhabra et al., 2020) for
re-ranking, Wang et al. (2026) for the dependence on binding mode and ligand
class — and says why the quadruplex case is distinct rather than a corollary.

---

## 3. Inconsistencies

Every item on the reviewer's list was checked. All were real; all are fixed.

| location | correction |
|---|---|
| Abstract, opening | Rewritten to the arithmetic the Introduction supports, with no claim about what fraction of reported ligands were posed by docking |
| Abstract, reversals | Now 63 of 65 on the correct face, not all 65 |
| Table 1 footnote | No longer says topology was not annotated; points to §3.9 |
| Table 2 caption | "Up to ten poses", matching §2.3 |
| §3.1 | "The table separates almost nothing" replaces "barely a ranking at all" |
| §3.1 | Nucleic-acid mode "produces no detectable change", with the interval width stated |
| §3.1 | The counterfactual about dropped Glide instances is removed |
| **Figure 2 caption** | **The symmetry explanation is corrected at source in `figures.py`** |
| §3.8 heading | "A recurrent wrongly ranked pose" |
| Table 10 caption | States that the rows cover 82 entries and 136 instances, and why 22 entries have no row |
| §4 | "Four independently developed searches", matching §5 |
| §4, recommendation 4 | Bounds the benefit rather than excluding it |
| §4 and §5 | Self-docking no longer asserted as an upper bound on cross-docking |
| This letter | 335 checks throughout |

The Figure 2 caption is the one that mattered, and the reviewer was right to
single it out: the previous letter opened by describing the correction of that
explanation in §2.4 while the wrong version survived in a figure caption,
because nothing compared the two. The caption is now generated from
`figures.py` with the correct rule, so the two cannot diverge again.

---

## 4. Title

Narrowed rather than replaced: *"...loses more accuracy to **final pose
ranking** than to **any of eleven program configurations**"*. That answers both
objections — scoring is broader than final ranking, and "any choice of program"
reached past what was tested — while keeping the comparative claim, which §3.2
now supports with an interval. The note under the title records both
narrowings, so neither is reversed later.

---

## 5. Outstanding

- **Charge-model sensitivity**: not run for the Vina-family arms, and it
  would be uninformative there — Vina and Vinardo score on atom types and do
  not read partial charges, so varying the charge model cannot change their
  output. It remains untested for DOCK 6, which does read charges.
- **Pose-count sensitivity for the other nine arms**: the experiment of §3.2
  varies the retained-pose count for the two smina arms only, because that is
  where it can be varied without re-gridding or re-licensing. The bound it
  gives on the "never retained" column does not transfer to Glide, RxDock or
  DOCK 6.
- **Full physical validity**: the clash screen covers intermolecular overlap
  only; internal geometry and stereochemistry were not tested. It now covers
  the deep poses of §3.2 as well as the top-ranked ones.
- **Independent topology annotation** by DSSR or manual inspection. Ours
  agrees with all 22 deposited titles that state a class, but the reviewer is
  right that this is not fully independent, since the classifier guards were
  added after a disagreement. Molecularity, tetrad count and channel cation
  were recorded and not analysed; they are now published per entry in
  Table S6, so a reader can analyse them without rerunning anything.
- **Core and Challenge releases**: not created under those names, but the
  substance is now released. The 64 instances no program solves are listed
  instance by instance in §S4, every structural flag is defined with its
  count in §S3, and §S5 gives all 123 entries with method, resolution, fold,
  tetrad count, channel cation, ligands and sequence.

We have not made uniform 2.0 Å the primary definition. The 11 raised cutoffs
are each deposition's own NMR ensemble spread, and scoring a pose against a
reference that does not meet the threshold itself measures the deposition.
§S2 reports every rate at uniform 1.0, 2.0, 2.5 and 3.0 Å, where no top-1
rate moves by more than 0.5 points, so no conclusion depends on the choice.

---

## 6. The two optional re-docking experiments

Both are now run, over all 206 instances rather than the subset the reviewer
allowed, since at about 74 s an instance the full set costs under an hour and
a subset would raise a question about selection.

**Pose count.** Smina's `--num_modes` governs only how many poses are
written, not the search, so we ran one search per scoring function at 100
poses and truncated to 10, 20, 50 and 100. Four separate searches would have
mixed the pose count with the irreproducibility of §S2; one search read at
four depths does not. Read at ten it reproduces the main arms to within half
a point. Recovery rises from 30.0% to 51.0% for Vina and 31.5% to 44.0% for
Vinardo, gains of 21.0 points (95% CI 14.3 to 28.7) and 12.5 (8.3 to 17.5)
over 61 sequence clusters, no replicate at or below zero.

One trap is worth reporting because it would have produced a confident wrong
answer. `--num_modes` is not the only cap: the default energy window of 3
kcal/mol returns about thirty poses however many are asked for. A sweep run
at the defaults would have shown recovery flattening after thirty and we
would have reported a ceiling that was an artefact of the window. We raised
the window to 15 kcal/mol and say so in the text, since both caps moved.

**The conclusion survives.** Never-retained is still the largest of the three
components at a hundred poses — 49.0% against 39.5% for Vina, 56.0% against
31.0% for Vinardo. What grows is the value of ranking, which more than
doubles for Vina. The claim the reviewer asked us to test holds, and §3.2 is
if anything conservative at ten poses.

**Preparation.** Two variants, each re-docked through both smina arms and
compared on the instances both runs answered: the channel cations stripped
from the receptor, and the ligand re-protonated at pH 7.4. No comparison
moves by more than 2.0 points at either top-1 or best-of-10, all inside the
replicate noise of §S2. The difficulty we report is not an artefact of our
preparation. We note in §S2 that the identical Vina figures under ion
stripping are a coincidence of counts, not stability: three instances are
gained and three lost.

**A by-product worth recording.** Stripping the cations let the six
Sr/Ba/Tl instances dock that AutoDock cannot otherwise type, which localises
that limitation to the receptor. We report it as a diagnosis and not a
remedy, since the deleted ion is the one the fold is built around, and the
six are excluded from every comparison above because the main arms never
answered them.

---

## 7. The clustering unit, checked both ways

Re-reading our own code for this revision showed that the unit we described
as "62 distinct quadruplex sequences" is the chain sequence **and** its
multiplicity: 62 keys over 55 distinct sequences, seven of which appear at
two chain stoichiometries. Counting a sequence folded as a dimer separately
from the same sequence folded as a monomer is defensible, and we keep it —
but it is the *finer* unit, and finer clustering acknowledges less
correlation and gives narrower intervals, which is the less conservative
direction. We have therefore done two things rather than argue the point.

First, the wording. Every place that called this unit "sequences" now calls
it "quadruplexes", with §2.6 carrying the one definition. One sentence keeps
"sequences" deliberately: "Four sequences are deposited in more than one
fold" is genuinely about sequences, and "quadruplexes" there would be
circular.

Second, the measurement. **Every clustered result in the paper has been
re-run under both units** and is reported side by side in §S6, Tables S7 and
S8. One quantity moves: §3.6's receptor-to-ligand variance ratio falls from
1.75 to 1.36. The direction survives, the GEE view stays the wrong way round
under both, and §3.6's conclusion is unchanged — but the ratio is sensitive
to a defensible change of unit, which is a further reason not to read a
spending priority into it, and §3.6 and §4 now say so with the figure.

Nothing else moves. The §3.2 headline difference is 12.0 points either way,
with intervals of 1.5–18.6 and 1.1–18.4; both pose-count gains keep intervals
clear of zero; §3.9's fold permutation is identical to three decimals; and
the separability verdicts of §§3.1, 3.5 and 3.7 are unchanged arm for arm.
Among the eleven per-arm intervals of Table S2, no interval changes width by
more than 2.6 points, and one pair — RxDock against smina Vinardo in Glide's
box at best-of-10 — moves from overlapping by 0.2 points to clearing by 0.5.
We name that pair rather than leave it to be found, while noting that
overlap between two marginal intervals is not a test of the difference
between them; the paired tests of §3.1 are, and those are identical.

The comparison is generated by `cluster_sensitivity.py`, which runs the whole
analysis twice and restores the paper's own tables afterwards, so the
reported figures and the comparison cannot drift apart.

---

## 8. A disagreement between a figure and its section

Reading §4 and the figure captions end to end for this revision found one
substantive inconsistency, which we report rather than quietly correct.

§3.8 tests whether scoring functions prefer the reversed pose, and the test
needs a baseline for how often a reversal was available to be chosen. Every
pool contains at least one correct pose, which is in the deposited
orientation and so pads the denominator. §3.8 corrects for this twice: first
by dropping one correct pose per row, which it then rejects because a pool
holds 2.25 correct poses on average and the correction is therefore still too
small; and then by dropping every correct pose, which is the test it settles
on and which gives a baseline of 34.6% against an observed 37.6%, p = 0.395.

**Figure 7's caption quoted the first of those, p = 0.153.** The figure and
the section therefore reported different tests of the same claim, and the
caption gave the rejected one, where a marginal-looking p could be read as
near-significance. The caption now carries §3.8's settled figures, and a
check fails if the caption and the section ever disagree on them again, or if
the caption quotes the under-corrected value.

The general form of that fault is now checked for **every** figure, not only
the one that failed: each caption's numbers are matched against the section it
illustrates, so a caption cannot state a figure its own section never states,
nor borrow one that belongs to a different test. The check is verified by
reintroducing the original defect and confirming it fails, by substituting a
number that exists elsewhere in the paper and confirming it also fails, and by
renaming a mapped section and confirming the check reports that rather than
passing silently.

The twenty table captions are checked the same way, with one deliberate
difference: a table caption may introduce its own table's coverage, as Table
10's does, so its numbers are matched against the whole manuscript rather
than against one section. Tables are also checked for ragged rows, which
render as a broken table rather than a wrong one, and every table must be
referred to somewhere and every reference must resolve. That last check found
three tables — 10, S5 and S6 — that no sentence pointed a reader to, and they
now have their pointers.

Section cross-references are checked the same way in both directions: every
§ reference must resolve to a section that exists, and every numbered
subsection must be referred to somewhere. That found §2.5 and §3.10 — the two
short summaries whose detail sits in §S1 and §S2 — reachable only by reading
straight through, because every pointer in the paper went to the
supplementary and skipped them. Both are now referenced from the methods
sections they summarise.

The reference checks were put through the same treatment, on the manuscript
itself rather than on a synthetic example. A citation with no entry, an entry
nothing cites, a year that disagrees with its entry and a list out of
alphabetical order are all caught. One fault was not: **the same work entered
twice passed silently**, because the citation sets still match and the entry
and DOI counts rise together. A repeated entry is an ordinary editing
accident and an obvious one to a referee, so it is now checked, with the
proviso that two genuinely different works by one author in one year carry
APA's a/b suffixes and so are not flagged.

Two smaller caption corrections: Figure 5 listed the flagged strata as
including "multi-position", which names a flag (`MULTI_POSITION`, more than
one occupancy) that is **not** one of §3.5's six; the stratum meant is
`SPECIAL`, a ligand modelled in more than one position. Now that §S3
tabulates both, the shorthand was ambiguous, and the caption spells the six
out. And §3.5's statement that Vina does better on the flagged subset could
not be checked against Table 6, which gives one arm per independent program
and so has no Vina row; the text now gives the figure, −3.8.

---

## 9. Length and structure

The manuscript was too long and in places read as a working record rather
than a paper. Two sections that document method rather than result have moved
to supplementary information: the silent toolchain defects (now §S1) and the
full robustness treatment and its tables (now §S2), each left in the
main text as a short paragraph that states the finding and points to the
detail. Section 5 is down from 1,264 words to 1,041 with every caveat kept,
checked by diffing the two versions rather than by assertion. Process
description has been removed throughout, including the note under the
reference list recording how the DOIs were checked, the provenance line under
§3.9, and the tour of the repository in §7. The body is 19,241 words down to
16,594, with the supplementary carrying 6,988 in eight tables.

Reading the supplementary through afterwards showed it was thinner than it
should be. Three things the manuscript refers to were not in either file.
§3.3 and §4 both say the 64 instances no program solves are released as a
reusable hard set; they were never listed. §3.5 names six structural flags
inside a parenthesis and the data hold eleven kinds, with nothing defining
them or giving their counts. And a benchmark paper carried no table of its
own contents. §S3, §S4 and §S5 now give the flags with counts, the hard set
instance by instance, and every entry with its method, resolution and
ligands. All three are generated from the scored tables rather than typed,
and the counts in them are checked against the figures the Results quote.
§S6 was added last, with the two-unit comparison described in §7 above.

---

## 10. On the previous letter

The reviewer found it defensive and recommended a rewrite. This is that
rewrite: the phrases they quoted are gone, and the conditional offers to run
analyses "if the editor considers them necessary" have been replaced by the
analyses.

---

## Response to the third round

We are grateful for a third careful reading. Every point is addressed below.
Three of them found real errors that our automated checking could not see,
because in each case the number was correct and only the claim attached to it
was wrong; a fourth emerged while answering one of them.

**The headline on a common denominator.** The reviewer is right that the
primary comparison used arm-specific answered-instance denominators. We now
report all three. Each arm's own answered instances give 12.0 points (95% CI
1.5 to 18.6); the 164 instances every arm answered give **12.8 (0.5 to
19.7)**; counting an unanswered instance as a failure over all 206 gives
**11.2 (2.0 to 17.3)**. All three exclude zero, and the middle one — the
least favourable — is now stated in §3.10. One clarification: the 164
instances every arm answered are *not* the 164 of the non-metal, non-covalent
subset, though both number 164; the two sets share 139 members. We have said
so in the text to stop the coincidence misleading a reader.

**The strict reversal baseline.** Also right, and the correction improves the
result. The observed strict statistic demanded same face and centroid within
3.0 Å while the null pool demanded neither, so the two counted different
events. We extended the geometry pass to record face and centroid for every
pose rather than only the top-ranked one, rebuilt the null from the incorrect
poses that would themselves qualify as strict, and gave each pool one draw, as
the single top-ranked pose does. The expected rate is **34.2%** against an
observed **34.2%**, p = **0.541**. The top-ranked pose is a strict reversal
almost exactly as often as a pose drawn at random from the incorrect poses of
its own pool, which is the cleanest statement of no preferential selection we
can make.

**The validated population now leads.** The Abstract and Figure 7 fronted
65 of 173 while §3.8 had already superseded it with the atom-validated 62 of
152. Both now carry the validated figures, and a check fails if the Abstract
ever quotes a population the text supersedes. Figure 7's self-contradiction —
all 65 "on the correct face", then 63 of 65 — is gone with it.

**Scoring indifference.** Removed from the Abstract and the Discussion. The
Abstract now says the orientation recurs without being preferred, and states
plainly that we do not show the functions cannot tell the two apart.

**The threshold sweep (found while checking).** §3.10 claimed that uniform
cutoffs of 1.0 to 3.0 Å move no top-1 rate by more than 0.5 points. That is
true only at a uniform 2.0 Å: across the full range Glide SP's top-1 runs
from 10.1% to 30.3%, and RxDock overtakes it at the loose end, so the
ordering claim was wrong too. Table S1 contained the refuting numbers
throughout. Corrected, and a check now derives the real swing from Table S1
and fails if the text claims a tighter one.

**The physical-validity screen.** The reviewer identified the mismatch
exactly. The screen reads the ranking failures' top-ranked poses, which are by
definition the poses *not* recovered, so it could not speak for recovered
poses. The claim is withdrawn and replaced by what the measurement supports:
a wrongly ranked pose is a plausible one the function preferred, not broken
geometry.

**The mixed model (and what specifying it revealed).** Writing out the full
specification showed that the fit we reported **had not converged**. The entry
component sits on the boundary at zero and maximum likelihood fails through
three optimisers; a blanket warnings filter in the analysis script had hidden
this. We now report the REML fit, which converges on the same model, and the
components move only slightly (ratio 1.75 to **1.77**; shares **22.4%**,
12.6%, **65.0%**). Three of four specifications converge and all four agree to
two decimal places, so the estimate was not distorted — but a non-converged
fit should not have been published, and the script now refuses to report one.
The full formula, estimator, grouping, observation structure and boundary
behaviour are given in §3.6.

**Terminology.** "Five independent programs" is replaced throughout by five
representative configurations over four engines; §2.3 already explained that
Vina and Vinardo share smina's search, and §3.3 now points there instead of
contradicting it.

**Remaining editorial points.** §3.2 no longer claims the two steps fail
independently; §3.5's "every conclusion survives" is limited to the
conclusions re-derived on that subset; Figure 6's caption matches §3.6's own
heading; §3.9 no longer presents parallel-plus-unresolved as two resolved
folds; §2.2's exclusion list is reconciled with §2.1 entry by entry (7QVQ
loses one instance of four and keeps three, which is why it remains in the
scored set); Wilson intervals are described as approximate, with
Clopper–Pearson named as the exact one; and the method comparison now
separates top-1 from best-of-10, since RxDock's top-1 goes the other way.

**On the title and the repository.** We have kept the current title. Two of
its words were narrowed in earlier rounds and we would not put either back.
"Limited by scoring, not sampling" was the 2021 framing, and the absolute went
first: 31.1% of the set is never found by any program even at best-of-10,
which is a sampling failure by definition, and DOCK 6 is sampling-limited
outright — it ranks a larger share of its own correct poses first than Glide
SP does and still lands mid-table because it finds fewer. Then "scoring"
became *final pose ranking* and "any choice of program" became *any of eleven
program configurations*, because scoring also operates inside the search (§5)
and because eleven configurations of five programs is what was tested. What
remains is what §3.2 licenses and no more. The repository and archive
verification is the one item we cannot self-certify and will confirm at
submission.

---

## Response to the fourth round

All ten corrections are made. We are grateful that none required new
computation, and we have not added any.

**The Abstract's opening.** Accepted; the inference did not follow. A binding
mode may equally be proposed from spectroscopy, footprinting, mutagenesis or
simulation. The sentence now says that for most reported ligands a structural
account of binding *rests on* computational pose prediction, without claiming
every such account is a docking pose.

**Reversal counts.** The Discussion quoted 38%, from the superseded 173-row
population; it now quotes 40.8% of the validated 152. The Abstract states that
the 52 satisfy both the same-face and the centroid criterion rather than the
face alone. Figure 7's caption now separates the superseded enrichment
analysis from the final result instead of running them together as "only
slightly … and not at all".

**The matched null's denominator.** Stated explicitly in §2.6: within each
pool the denominator is every incorrect pose and the numerator only those
incorrect poses satisfying all three conditions, with one draw per pool to
match the single top-ranked pose the observation counts.

**Topology.** The reviewer is right that our own paragraph refuted its own
opening sentence. "Four sequences are deposited in more than one fold" is
withdrawn in favour of inconsistent resolution across depositions, which is
what the annotation shows. The phrase appeared at **six** sites, including
§5, two generated supplementary strings and two analysis scripts; all are
changed, so the supplementary tables regenerate with the corrected wording.

**Receptor versus ligand.** §3.6's categorical sentence is replaced: quadruplex
identity shows the stronger pairwise association, ligand identity none
detectable in this design, and the complementary models do not establish a
robust predominance of receptor-associated variance. The non-zero ligand
component is named.

**Search versus retained-pose failure.** Corrected in the Discussion. The
near-third of the benchmark is now a failure of *retained-pose recovery*,
which this design cannot attribute to search alone, and DOCK 6 is described as
retained-pose-limited rather than sampling-limited.

**§2.5 against §S1.** A real discrepancy, and worse than the reviewer could
see from outside: §2.5 named "a charge-assignment path that drops formal
charges on re-reading", which is **not one of the five defects §S1
documents**. The nearest real defect is the charge round trip renaming atoms
it has no parameters for, so DOCK 6 docked six ruthenium-coordinating
nitrogens as hydrogens. §2.5 also said two of five change published-facing
results where §S1 says three. Both corrected, and §2.5 now enumerates the same
five.

**Editorial expressions.** All seven replaced, and the stray `**` in §S2 —
introduced by our own previous revision — is gone.

**One point worth reporting.** "Published rates are safe to ±1 point" had been
recorded as removed in an earlier round and was still present. So had several
others. The cause was mechanical: the documents are hard-wrapped, and a
line-oriented search does not match a phrase that spans a line break. The
check suite now holds a list of retired phrases and matches it against
whitespace-collapsed text; reintroducing one across a line break is caught
even where `grep` reports no hit, which we verified by doing exactly that.

The verification suite stands at **459 checks, 0 mismatched**, and the
abstract at **249 words**.

---

## Response to the final verification round

Eight verification steps were asked for before the manuscript is frozen, with
the instruction not to redefine statistical families or invent mechanisms in
order to reach significance. All eight are done. Two of them changed what the
new material claims, and one removed a result entirely.

### 1. The p-value, reconciled and documented

The re-ranking gain was first tested by doubling the lower tail of the cluster
bootstrap. That is not a test, and the reviewer was right to ask. It has been
replaced by a cluster sign-flip permutation — under the null that re-ranking
changes nothing, the sign of each cluster's paired difference is exchangeable
— and the two disagree: Glide XP's gain moves from 0.032 to **0.066**, so it
no longer reaches 0.05 even before correction. The old method is retained in
`rerank_summary.tsv` beside the new one and §S7.3 tabulates both for all five
arms, because one row makes the point better than any argument: for Glide SP
the doubled tail assigns a p-value of **0.000** to a *loss* of 1.7 points,
whose permutation p is **1.000**. Doubling an empty tail gives nothing.

### 2. Reversal enrichment, with cluster dependence

Done, and it overturns what we previously said. The earlier table compared the
reversal rate of a group's chosen pose against a cell that was structurally
forced: a rescued instance's new pose and a broken instance's displaced pose
are *correct* by definition, and a correct pose is not a reversal, so "0% to
43%" was an artefact of the comparison and not an effect. Only the wrong pose
of each pair is free. Tested against each instance's own pool reversal rate
with whole clusters resampled — the same construction §3.8 already uses — the
counts are 5 of 16 rescued (p = **0.648**) and 3 of 7 broken (p = **0.444**)
against a pool-wide rate of 33.7%. There is no enrichment. §S7.5 now says so,
and the three individual cases are reported as case studies rather than as a
mechanism.

### 3. The 139-instance subset

Done. On the instances shared by the common universe and the chemical subset
the direction and magnitude persist at **+5.0** points with the interval
widening to **−0.8 to +11.8** (p = **0.169**), and all 43 folds select the
same term. Reported in §3.11 with the interval, not only the point estimate.

### 4. Within-pool versus pooled AUC

Verified and documented in §2.6 and tabulated in §S7.1. Every AUC in the paper
is within-pool. The contrast justifies the choice rather than merely stating
it: pooled across instances, Glide XP's docking score reaches **0.630**, where
within pools it is **0.496**. The pooled figure is reading off which complexes
score favourably at all, and the Coulomb term inverts between the two. Nothing
in the paper uses a pooled AUC.

### 5. Cluster-level influence

Reported in §3.11. Sixteen of 52 clusters change at all, twelve gaining and
four losing; dropping any single cluster and recomputing leaves the gain
between **+3.8** and **+5.7** points, and in none of the 52 drops does it
reach zero. The gain is therefore not the work of one structure, which is the
one respect in which it is robust.

### 6. Uncertainty on the symmetry associations

Done, and it changes the wording. The symmetry measure's association with the
term's ability to reject a reversal is ρ = **−0.055** with a cluster bootstrap
interval of **−0.526 to +0.405**, and with the energy margin ρ = **+0.033**
(**−0.409 to +0.435**). Those intervals admit associations of either sign and
moderate size. §S7.5 accordingly says this is a failure to resolve any effect
at this size rather than evidence that symmetry is irrelevant — a weaker claim
than the one a p-value alone would have invited.

### 7. Scripts and negative results archived

`rerank.py` is in the repository, runs under the verification gate, and writes
every figure it produces to `rerank_summary.tsv` — the negative contact-count
result, the failed symmetry association and the withdrawn circular result
included. Its self-test checks the parts that are not a direct read of the
pose files, among them that a leave-one-cluster-out fold cannot see the
cluster it is scoring and that the sign-flip test is the more conservative of
the two. §S7.6 says how to reproduce the section.

### A result withdrawn

Not on the list, but it belongs in this letter. While testing whether the
interaction energy was merely counting buried atoms, a contact count appeared
to outperform every stored term at AUC 0.818, with a gain of 10.9 points. The
receptor file it counted against, `prep_work/<PDB>/<PDB>_in.mae`, is the
prepared **complex**: the deposited ligand is still in it for 179 of the 184
Glide XP instances, so poses were being scored by their overlap with the
answer. Recounted against a ligand-free receptor the same quantity gives AUC
**0.589** and **+2.7** points (**−1.1 to +6.2**, p = **0.277**), confirmed by
a second, independent way of excluding the ligand. The withdrawn figures are
recorded in §S7.4 rather than deleted, because nothing in the file's name
reveals what it contains.

### 8. Frozen

No further mechanisms have been pursued. The statistical family is the five
arms where a term could be chosen, which is a property of what the arms store
and not a choice made after seeing the result — and it does not rescue
significance in any case, Holm putting Glide XP's p at **0.331**. The one
claim the section makes without qualification is the one pre-specified test in
it: Glide XP's own docking score separates correct from incorrect poses within
a pool at an AUC of **0.496** (**0.405 to 0.594**).

The verification suite stands at **523 checks**, with the two outstanding
mismatches being the archive-freshness guard, which fires until a release is
cut from the revised manuscript, and the corresponding author's email.
