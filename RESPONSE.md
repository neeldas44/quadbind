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

### Recovery by experimental method (§3.10, Table 13)

The set holds 110 X-ray and 96 NMR references, and every arm but Glide
recovers NMR references substantially better: Vinardo 4.8% against 24.0% at
top-1, Vina 6.7% against 16.7%, DOCK 6 grid 12.5% against 24.2%, RxDock's
best-of-10 41.8% against 55.2%. Glide SP is flat. The effect survives the metal
exclusion (Vinardo 3.7% against 20.0%). We report it as an association: method
travels with fold, crystal packing, deposition era and how tightly the ligand
is defined, and §3.9 has already shown fold cannot be separated from those at
this size. A sixth recommendation in §4 now tells readers to state the
composition of their reference set.

### Clash screen (§3.10)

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

- **Pose-count sensitivity** at 20, 50 and 100 retained poses, and
  **preparation and charge-model sensitivity**: both need re-docking, and the
  reviewer lists them as optional for this manuscript. Not run.
- **Full physical validity**: the clash screen covers intermolecular overlap
  only; internal geometry and stereochemistry were not tested.
- **Independent topology annotation** by DSSR or manual inspection. Ours
  agrees with all 22 deposited titles that state a class, but the reviewer is
  right that this is not fully independent, since the classifier guards were
  added after a disagreement. Molecularity, tetrad count and channel cation
  are recorded in `topology.tsv` and not analysed.
- **Core and Challenge releases**: not created. Table 6b and the flag table
  make the equivalent split reproducible.

We have not made uniform 2.0 Å the primary definition. The 11 raised cutoffs
are each deposition's own NMR ensemble spread, and scoring a pose against a
reference that does not meet the threshold itself measures the deposition.
§3.10 reports every rate at uniform 1.0, 2.0, 2.5 and 3.0 Å, where no top-1
rate moves by more than 0.5 points, so no conclusion depends on the choice.

---

## 6. On the previous letter

The reviewer found it defensive and recommended a rewrite. This is that
rewrite: the phrases they quoted are gone, and the conditional offers to run
analyses "if the editor considers them necessary" have been replaced by the
analyses.
