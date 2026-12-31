# Response to the reviewer

We are grateful for a review that engaged with the analysis rather than the
prose. Three of its comments changed what the paper claims, and in two of
those three the change was to weaken a claim we had been making. One comment
led us to a factual error in the Methods that had survived every internal
check. The manuscript is better for all of it.

Every number cited below is re-derived from the scored tables by
`verify_doc.py`, which now runs **253 checks** against the manuscript and
exits non-zero on any mismatch. Section and table numbers refer to the revised
manuscript.

---

## An error the review uncovered indirectly

**Major comment 9** asked why symmetry-corrected RMSD was not sufficient for
the 11 instances whose cutoff we raise. The answer is that symmetry has
nothing to do with it, and the Methods said otherwise.

§2.4 read: *"For 11 instances whose ligand has a symmetry axis that makes
2.0 Å unreasonably strict the cutoff is raised."* That is not the rule the
code applies. The cutoff is raised to **the entry's own NMR ensemble spread**
where that spread exceeds 2.0 Å, across seven NMR entries (`2MCC`, `2MGN`,
`5MVB`, `6KN4`, `6KXZ`, `7CPS`, `7CSK`) in which the deposited ligand moves
further than 2.0 Å between models of the same deposition. Scoring those at
2.0 Å measures the deposition, not the docking. Symmetry is handled
separately, by `obrms` graph matching, and needs no threshold change.

§2.4 now states the rule, names the entries, gives the range of raised values
(2.2 to 5.3 Å), and points to §3.10, where every rate is reported again at
uniform thresholds with the raised cuts set aside. We thank the reviewer: the
question found a sentence that had been wrong since the Methods were drafted.

---

## Major comments

### 1 — Sampling and scoring are not fully isolated. *Accepted; reframed.*

The reviewer is right that scoring operates inside the search as well as after
it, and that ten returned poses are not all poses explored. We have replaced
the mechanistic vocabulary with the measurable distinction throughout: the
paper now says **retained-pose recovery** and **final ranking** for the two
quantities it measures, and reserves *sampling* and *scoring* for the
mechanisms they bear on. §3.2 states explicitly that the "never retained"
column is not a clean measure of search failure because scoring contributes to
it by an amount we cannot separate.

We did **not** run the pose-count sensitivity experiment at 20, 50 and 100
retained poses. It needs re-docking, and we judged it outside what this
revision could support. §5 now names the experiment and says plainly that settling the
question requires it.

### 2 — The magnitude of retention failure challenges the headline. *Accepted; the claim is narrowed.*

This was the sharpest comment in the review and it was correct. We have added
**Table 5**, decomposing every arm into the three outcomes:

| arm | top-1 | recoverable by ranking | never retained |
|---|---:|---:|---:|
| RxDock | 15.5% | 32.5% | 51.9% |
| Glide SP | 20.8% | 23.6% | 55.6% |

For **every one of the eleven arms** the never-retained share exceeds the
ranking loss. §3.2 now says so in those words, and its heading has changed
from *"More accuracy is lost at the scoring step than to any choice of
program"* to **"Final ranking loses more accuracy than any available change of
program"** — which is the comparison the data support and, as it happens, what
the title claimed all along. A sentence in §3.7 that had asserted the opposite
("§3.2 shows sampling is not where most accuracy is lost") was found by this
change and corrected.

### 3 — Unequal denominators introduce selection bias. *Accepted; and the bias runs the other way.*

**Table 4** now scores every arm on three populations: the instances it
answered, the full 206 with an unanswered instance counted as a failure, and
the **164 instances every one of the eleven arms answered**.

The reviewer's concern was that a program might look better for having
dropped the hard cases. On the common subset **Glide SP's top-1 rate rises**,
20.8% to 22.6%, while RxDock's barely moves (15.5% to 15.9%) because RxDock
answered everything. The instances Glide dropped are not ones it would have
solved, so its top-1 lead is not an artefact of its 86% coverage. On the full
benchmark the picture changes in the other direction: counting unanswered
instances as failures costs Glide SP 2.8 points at top-1 and 6.1 at
best-of-10, and leaves **RxDock the clear best-of-10 performer, 48.1% against
38.3%**. Both readings are reported, with a note that the full-benchmark
column is the one a user should quote.

### 4 — The benchmark needs topology annotation. *Accepted; done, and it does not establish what we hoped.*

This is new **§3.10** and new script `topology.py`. Fold is derived from
coordinates rather than titles: the directions of the four G-tracts along the
channel axis, using the same axis and tetrad planes the binding-mode analysis
uses. A fold is reported only when all four tracts are complete, equal in
length to the number of resolved tetrad planes, and each rises at least 2.0 Å;
anything else is `unresolved` and excluded rather than guessed.

Of the 82 entries behind the five-program analysis set, **67 classify and 15
do not**. As validation, 22 of the 67 state a class in their PDB title and
**22 of 22 agree** — the (3+1) and hybrid-2 entries, the anti-parallel
*Oxytricha nova* series, the parallel human-telomeric crystal forms. That
agreement required two guards, which were added after `6KXZ`, titled
"HUMAN PARALLEL STRANDED", came out antiparallel on an axis fixed by two ions
with one tetrad plane unresolved. It is now `unresolved`, which is the correct
answer for a structure that will not support the measurement.

Parallel structures appear much the hardest (mean difficulty 1.80 of 5 against
hybrid's 3.17), a spread of 1.37 programs. **We report this as not
established.** Permuting class labels across instances gives p = 0.023, but
every instance of one sequence shares a fold by construction; permuting across
the 31 distinct quadruplex sequences gives **p = 0.134**. Both p-values are
now re-derived by `verify_doc.py` rather than quoted, which is how we found
that the instance-level figure had gone stale at 0.017 after the classifier
guards changed which entries resolve. With three classes
over 31 sequences and 38 of 67 entries parallel, fold is confounded with
crystal form and ligand chemotype here. The annotation is released so a larger
set can answer the question.

One by-product is worth the reviewer's attention: **four sequences are
deposited in more than one fold**, human telomeric among them. That is direct
evidence for a caveat the manuscript had been carrying on argument alone.

We did not compute syn/anti glycosidic angles and did not use DSSR. Tract
direction is the definition the three classes are named for; a torsion profile
would be a second and partly redundant line of evidence. Molecularity, tetrad
count and channel cation are recorded in `topology.tsv` but not analysed.

### 5 — The receptor-versus-ligand conclusion is overstated. *Accepted; tested directly, and it survives.*

The reviewer is right that a significant result for one factor beside a
non-significant result for the other does not establish a difference between
them. §3.6 now tests the quantity the claim needs: the **gap between the two
group means**, 1.76 for same-ligand pairs against 1.41 for same-quadruplex
pairs, a difference of **0.36 programs**. Under the same shuffle that gap is
reached by chance with **p = 0.027**. The asymmetry is therefore established
as a difference and not only as two separate verdicts.

We did not fit a crossed random-effects model. A permutation test on the gap
answers the question the reviewer posed, under the design the data actually
have, without importing a variance-components model whose assumptions we could
not check on 167 instances. The section states that the sequence effect itself
(p = 0.0001) is far stronger than the margin by which it beats the ligand
effect, and §3.10 adds that this set cannot say *which* property of the
quadruplex carries it.

### 6 — The reversal classification is not validated. *Accepted on both counts; the geometry holds, the preference does not.*

The reviewer made two distinct criticisms. The first was that Pearson
correlation is translation-invariant, so a displaced ligand could satisfy the
criterion. We measured the 65 reversals four further ways against the
deposited pose:

| measurement | median | 90th percentile |
|---|---:|---:|
| centroid displacement | 1.68 Å | 3.26 Å (max 4.85) |
| displacement along the channel axis | 0.31 Å | 1.49 Å |
| angle between ligand plane normals | 6.3° | 16.1° |

and **63 of the 65 sit on the same tetrad face** as the deposited ligand.
Requiring a reversal to be in place — centroid within 3.0 Å and same face —
keeps **53 of 65**; at 4.0 Å, 62 of 65. The −0.8 threshold is not
load-bearing: −0.9 gives 59 reversals and −0.7 gives 68, against 65 at −0.8.
These are reversals, not displacements.

The second criticism concerned the null, and it changes our conclusion. Every
pool counted the correct pose, which is in the deposited orientation and so is
counted as not reversed, padding the baseline's denominator. Since every row
is by definition a ranking failure, at least one retained pose is correct;
removing one per row — an over-correction of at most one, and therefore
conservative — raises the pool rate from **29% to 33%** and moves every
p-value: naive binomial 0.0071 → 0.096, clustered by complex 0.010 → **0.098**,
clustered by sequence 0.027 → **0.153**.

**We now report no preference.** §3.8 states that these functions do not
demonstrably favour the reversed orientation; what they do is fail to
distinguish it. We think this is the stronger version of the finding, not the
weaker one: indifference between a pose and its reverse is sufficient to lose
about half the pairs in which both are present, and it is a more specific
deficiency than inaccuracy.

Atom correspondence is still assumed to follow the input ligand's order, which
we confirmed for the exemplar but not row by row; this remains in
§5, together with the restriction to four arms.

### 7 — Metal-containing ligands are a confounder. *Partly addressed; the formal tiering is not.*

§3.5 already reports best-of-10 for every arm on the structurally clean and
flagged subsets separately (now **Table 6**), with the 63 flagged instances
identified by pre-specified criteria and 41 of them metal complexes. That
analysis is retained and its post-hoc framing is now stated explicitly: the
flags were fixed before docking, but the decision to analyse along them was
taken after the headline was seen.

We have **not** split the release into formal QuadBind-Core and
QuadBind-Challenge tiers. We take the point that it would make the dataset
more useful, and the flag table makes the split reproducible by anyone, but
re-presenting the whole results section around two tiers is a larger
restructuring than we were able to justify here. We would adopt it if the
editor considers it necessary.

### 8 — Receptor preparation needs sensitivity testing. *Accepted as a limitation; not performed.*

We agree that uniform preparation establishes consistency rather than physical
correctness, and that EEM charge conservation does not establish spatial
electrostatic accuracy. The test the reviewer proposes needs re-docking, which
this revision did not undertake. It is named in §5.

### 9 — The RMSD criterion needs consistency. *Accepted; and see the correction above.*

**Table 11** now reports every arm at uniform thresholds of 1.0, 2.0, 2.5 and
3.0 Å, with the raised cutoffs set aside. The headline definition is not
load-bearing: at a uniform 2.0 Å no arm's top-1 rate moves by more than 0.5
points and no best-of-10 rate by more than 1.0.

The **2.5 Å column** is the one the reviewer asked for, and it makes the
comparison with the 2021 study numerical for the first time: our DOCK 6 grid
arm recovers **23.1%** at top-1 there, against the 37.5% reported on eight
complexes of a single quadruplex. The ranking gap is present at every
threshold and widens with it.

### 10 — Physical validity is not assessed. *Accepted as a limitation; not performed.*

Retained in §5, with the explicit statement that our success rates should be
read as upper bounds for this reason. We agree that a
nucleic-acid-adapted validity filter rather than an uncritical application of
protein–ligand frameworks is the right approach, and we have not built one.

### 11 — Experimental uncertainty is insufficiently considered. *Partly addressed.*

The NMR ensemble is now handled explicitly and transparently in §2.4, as
described in the correction above: where a deposited ligand moves further than
2.0 Å across models of its own deposition, the cutoff becomes that spread. We
have **not** recorded crystallographic resolution, ligand occupancy or
alternative conformations, and we do not report recovery by experimental
method. §5 says so, and also notes the reviewer's point that
for the reversal analysis an orientation we score as wrong may in some cases
be compatible with the experimental restraints.

### 12 — The treatment of significance needs revision. *Accepted in full.*

Three changes. **Table 12** reports every headline rate with intervals from
20 000 resamples of whole quadruplex sequences, beside the Wilson intervals in
Table 3; they widen, but only slightly (Glide SP's top-1 interval 15.5–27.3
becomes 14.2–28.1), so the independence assumption was not carrying the
result. §3.10 now states explicitly that **no equivalence is claimed
anywhere**: where the paper says two settings cannot be told apart it means no
significant difference was detected, and establishing equivalence would need a
pre-stated margin and an equivalence test, neither of which we ran. The
statement that nucleic-acid mode "changes nothing" is covered by the same
disclaimer.

---

## Minor comments

| comment | response |
|---|---|
| Abstract: "eight of eleven" is ambiguous | Corrected to "eight settings including the leader cannot be told apart" |
| Abstract: 64 against 57 | The Abstract now gives both: 64 by none of the five independent programs, 57 by none of the eleven |
| Introduction: G4LDB count does not establish docking provenance | Rewritten. The paper now says only what the arithmetic supports — that for all but a small fraction of reported binders no experimental structure of the complex exists — and states that we do not know what fraction of the 3099 were posed by docking |
| Introduction: literature too dependent on one study | **Not addressed.** The reference list stands at 17 entries, all DOI-verified against Crossref. We accept that broader nucleic-acid docking and scoring coverage is needed and would add it on request |
| §2.1: reproducible PDB query and its completeness | **Not addressed** |
| §2.1: molecular weight is not drug-likeness | **Not addressed** |
| §2.1: four instances lacking a symmetry partner | **Not addressed** |
| §2.2: exclusion identifiers inconsistent between sections | **Not addressed**; we will reconcile `6PNK`, `7OTB`, `7QVQ`, `8G2N` and `26JR` before resubmission |
| §2.3: Vina and Vinardo are not independent programs | Rewritten. §2.3 now says "eleven arms over four docking engines" and explains that the five-way count counts independent scoring functions — a pose both retain is one search finding it, not two. This is also noted in §5 |
| §2.3: "ten poses" should be "up to ten" | Corrected, with the per-instance pose count noted as carried in `pose_rmsd.tsv` |
| §2.3: GB/SA abandonment establishes a practical limit, not infeasibility | **Not addressed** |
| §2.5: too detailed for the main text | **Declined.** The software faults are a contribution of this work and we would rather a reader meet them in the main text than in supplementary material |
| §3.4: majority consensus is not implementable without coordinates | **Not addressed** |
| §3.5: an interaction test is needed | **Not addressed**; the post-hoc framing is now stated |
| §3.7: "two independent factors" is too strong | Corrected to "size and flexibility carry separable signal", with the explicit statement that partial correlation does not establish independent action |
| Figure 7: p = 0.010 against the Abstract's 0.027 | The caption now gives both with their clustering named, and is generated from the same table the text is checked against so the two cannot drift. Both have since been superseded by the conservative baseline (major comment 6) |
| Discussion: cross-docking claim not demonstrated | **Not addressed** |
| §5: limitations need resolution, not acknowledgement | Four are now resolved rather than acknowledged (comments 2, 3, 5, 9), two were superseded by this revision, and the section has been rewritten from a numbered list of 21 items into grouped prose |

---

## Editorial matter

Every drafting annotation has been removed from the manuscript, including a
literal instruction to the author (*"Caveat to keep in the text:"*) in §3.5,
a parenthetical withdrawal note, and three script-provenance tags. We thank
the reviewer for catching these.

We have not adopted the suggested title. The current title claims a
comparison — that quadruplex docking loses more accuracy to scoring than to
any choice of program — and that comparison is exactly what Table 5 supports.
The body has been brought into line with the title rather than the reverse.

Tables now run to 12 and are cited in order; figures have been renumbered to
order of first citation.

---

## What we did not do, in one place

Four requests need docking runs this revision did not undertake, and each is
named in §5 rather than passed over: the pose-count sensitivity experiment
receptor-preparation sensitivity, a physical-validity filter, and recovery
reported by experimental method. We did not split the release into Core and Challenge tiers,
and we did not broaden the literature review. We would undertake any of these
if the editor considers them necessary for acceptance.

---

## A further audit, and what it found

The reviewer's comment 12 concerned how significance is reported. Acting on it
led us to ask a different question about the same material: not whether each
number is correctly computed, but whether anything re-derives it at all.

`verify_doc.py` re-derives figures from the scored tables and fails the build
on any mismatch. We audited it against itself — every number in the body of
the manuscript, checked against every value any check derives — and found 153
figures that no check reproduced. Most were properly outside its reach: the
2021 study's own rates, the PDB query, program configuration. Four were not,
and they mattered.

**The GB/SA rescore result** (34 top-1 hits falling to 33 of 196, 51 poses
closer and 64 further, mean shift +0.170 Å, p = 0.263) was stated in §4 and
derived nowhere. We discovered this while shortening the discussion: replacing
it with a pointer to §3.5 removed the sole evidence for a stated conclusion,
and no check objected. It is restored and now derived from the two DOCK 6
arms.

**The topology p-value for the wrong clustering unit** was stale. §3.9 quotes
the instance-level permutation result in order to reject it in favour of the
sequence-level one; that figure had been computed before the two classifier
guards were added and still read 0.017. Re-derived, it is **0.023**. The
argument is unaffected — 0.023 against 0.134 makes the same point — but the
number was wrong.

**The consensus comparison in §3.4 moved its denominator.** "Adding a fifth
program widened the prize (39.3% to 44.3%)" compared the four-program union
over the 173 instances those four answered against the five-program union over
the 167 all five answered. On a fixed denominator the figures are **40.7% to
44.3%**, a widening of 3.6 points rather than 5.0. This is the same error the
reviewer identified in comment 3, in a place neither of us had looked.

**Three figures in §3.1 and §3.2** — the discordant pairs and p-values behind
"eight settings cannot be told apart", the conversion rates, and the points
lost to ranking — were stated in prose and checked only where they also
appeared in a table.

`verify_doc.py` now runs **304 checks**, up from 231 at the start of this
revision. Everything it still cannot reach is named in its own output rather
than left implicit, including the four categories that audit identified as
genuinely underivable.

We report this because it bears on how much weight the reviewer should place
on the rest. The checks are why three of these were caught; the fourth was
caught only because we went looking for what the checks do not cover.
