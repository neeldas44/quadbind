# QuadBind: a curated structural benchmark shows that quadruplex docking loses more accuracy to final pose ranking than to any of eleven program configurations

<!-- authors -->
Suhotra Das^1^ and Kushi Anand^1,*^

^1^Department of Life Sciences, School of Biological and Forensic Sciences,
Kristu Jayanti (Deemed to be University), K. Narayanapura, Kothanur Post,
Bengaluru 560077, Karnataka, India

*Corresponding author. Email: CORRESPONDING_EMAIL_TO_BE_SUPPLIED
<!-- end authors -->

**Draft 2, 26 December 2026.** Numbers in this draft are generated from
`pose_rmsd.tsv` and checked by `python3 verify_doc.py`; none is typed by hand.
Acknowledgements are deliberately left blank.

Target: *Briefings in Bioinformatics*; alternatives JCIM, *Biophysical Journal*,
JCTC, *Structure*.

**On the title.** Two words have been narrowed, each in response to a
reviewer, and neither should be put back. "Limited by scoring, not sampling"
was the 2021 framing and the absolute went first: thirty-one per cent of the
set is never found by any program even at best-of-10, which is a sampling
failure by definition, and DOCK 6 is sampling-limited outright — it ranks a
larger share of its own correct poses first than Glide SP does and still lands
mid-table because it finds fewer. Then "scoring" became **final pose ranking**
and "any choice of program" became **any of eleven program configurations**,
because scoring also operates inside the search (§5) and because eleven
configurations of five programs is what was tested. What remains is exactly
what §3.2 licenses: RxDock discards 32.5 points of accuracy by mis-ranking
poses it had already found, against a 20.6-point spread between the best and
worst search in the study, and §3.2 puts an interval on that
difference.

---

## Abstract

Reported G-quadruplex ligands far outnumber experimentally determined
structures of their complexes, so for most, binding is described by
computational pose prediction with programs parameterised on proteins. The
only systematic test of those on a quadruplex used eight complexes of one
(Dickerhoff et al., 2021). We assembled **QuadBind**: **206 quadruplex–ligand
instances from 123 PDB entries, 62 quadruplexes and 77 ligands**, re-docked
under eleven settings of five programs.

All eleven perform poorly: best top-1 recovery **20.8%** (Glide SP), best
best-of-10 **48.1%** (RxDock), and at top-1 **eight settings including the
leader cannot be told apart**. That gap is the result: **no setting ranks
first more than 58.3% of the correct poses it retained**, so perfect ranking
would buy more than any change of program, **12.0 points more (95% CI 1.5 to
18.6)**. Worse, **64 of 206 (31.1%) are solved by none of five configurations
over four engines**. DOCK 6, best in 2021, places mid-table.

Across four arms the wrongly ranked pose is often the deposited one end for
end: of **152 ranking failures with verified atom correspondence, 62 (40.8%)
are reversals**, 52 also on the deposited face and within 3.0 Å of its
centroid. Against the incorrect poses available they are **no more frequent
than chance** (p = 0.39; 0.54 strictly defined, against a matched baseline),
so the orientation recurs without being preferred. Difficulty tracks the
quadruplex more closely than the ligand (gap 0.36 programs, p = 0.027).
Vina-family results are **not reproducible per complex**; Glide, RxDock and
DOCK 6 are.

---

## 1. Introduction

G-quadruplexes are four-stranded nucleic acid structures formed by stacked
guanine tetrads and stabilised by monovalent cations held in a central channel.
They occur in telomeric repeats and in the promoters of oncogenes including
*MYC*, *KIT* and *BCL2* (Siddiqui-Jain et al., 2002; Varshney et al., 2020),
and the case for targeting them pharmacologically dates from the
demonstration that a quadruplex-interactive compound inhibits telomerase
(Sun et al., 1997). Several thousand quadruplex-binding small molecules have
been reported — G4LDB 2.2 catalogues 3099 (Wang et al., 2022) — while the
Protein Data Bank (Berman et al., 2000) holds on the order of a hundred
quadruplex–ligand complexes: 126 entries met the inclusion rule used here,
against which the ligand literature is larger by a factor of about
twenty-five. We do not know what fraction of those 3099 were posed by
docking, and we make no claim about it; what the arithmetic does establish is
that **for all but a small fraction of reported binders no experimental
structure of the complex exists**, so whatever structural account is on record
is a model. That is why docking accuracy on this target class matters.

The docking programs that produce those models were built and calibrated for
protein–ligand complexes, and a quadruplex differs from a protein pocket in
precisely the ways a scoring function is sensitive to. The binding surface is
an exposed, flat, highly polarisable stack of aromatic rings rather than an
enclosed cavity, so shape complementarity contributes little and the dominant
term is π-stacking, which empirical scoring functions represent crudely. The
backbone carries a dense negative charge, and the ligands are frequently
cationic, so the interaction is electrostatically dominated in a regime where
desolvation is both large and poorly modelled. One or more ordered cations sit
in the channel directly beneath the binding site, and whether a program treats
them as part of the receptor, as ions to be placed, or not at all changes the
electrostatics of the site materially. None of these is a defect peculiar to
one program; they are a systematic mismatch between the training domain and the
application domain.

**The same mismatch has been documented for RNA, and found to bite hardest at
scoring.** The nucleic-acid docking literature is substantially larger on the
RNA side, and it has converged on a conclusion close to the one this work
tests. Zhou et al. (2021) review the field and identify scoring accuracy, not
conformational search, as the principal limitation for RNA targets. The
responses have been of two kinds. One rebuilds the function on nucleic-acid
data: AnnapuRNA (Stefaniak & Bujnicki, 2021) is a knowledge-based potential
parameterised on protein, DNA and RNA complexes, and RmsdXNA (Tan et al.,
2024) predicts pose RMSD directly rather than scoring an interaction. The
other leaves the poses alone and re-ranks them, which is the intervention our
§3.2 ceiling bounds: RNAPosers (Chhabra et al., 2020) classifies poses as
native-like and separates native from decoy better than the docking scores
that generated them. How far RNA docking performance depends on the binding
mode and the chemical class of the ligand has also been measured directly
(Wang et al., 2026), which is the question §3.7 asks for quadruplexes. Two things make the
quadruplex case distinct rather than a corollary. The target is DNA, and
DNA-specific benchmarks remain thin enough that several RNA-trained pose
scorers exclude DNA altogether; and the quadruplex binding surface is a
terminal tetrad, an exposed and nearly planar stack, where RNA pockets are
more often grooves and internal loops that retain some enclosure. Whether the
RNA conclusion transfers is therefore an empirical question, and §3 answers it
for this target class.

### What has already been established

The question has been asked once, carefully. Dickerhoff et al. (2021)
performed what they describe
as the first systematic evaluation of docking for quadruplex–ligand pose
prediction, testing AutoDock Vina, DOCK 6, Glide and RxDock. Their conclusions
were that top-1 accuracy is low, that DOCK 6 performed best, that the
experimental pose is frequently present among the top five, and — the finding
that matters most here — that *"the docking accuracy is limited by the scoring
rather than the sampling of the search space"*. They recommended that docking
to quadruplexes be performed with caution.

That study rests on **eight complexes**: four ligands, each considered at the
5′ and 3′ faces of a **single** quadruplex, the parallel *MYC* promoter
structure MycG4. The authors were explicit about the constraint, writing that
"the limited structural data of G4 DNA compared to protein or RNA structures
did not allow for an exhaustive analysis", and that "an increase in NMR complex
structures (a larger data set) could help the future docking and evaluation".

The limitation is not a criticism of that work but a statement of what eight
observations can carry. At n = 8 a single complex is 12.5 percentage points, so
no two programs in that study can be separated from one another, and the
central sampling-versus-scoring inference — drawn from the contrast between
six or seven complexes sampled correctly and one to four ranked first — is an
informal reading of counts rather than a measured effect. It is a well-posed
hypothesis awaiting a test, and the authors said as much.

### What this work adds

**QuadBind** is that larger set and that test. We curate every quadruplex–ligand
complex in the PDB that meets a stated inclusion rule, prepare all of them
identically, and re-dock them under eleven settings of five programs. Against the
2021 study this is (**Table 1**):

**Table 1.** QuadBind against the one previous systematic test of docking
programs on a quadruplex target.

| | Dickerhoff et al. 2021 | this work |
|---|---|---|
| binding instances | 8 | **206** |
| distinct quadruplexes | 1 (MycG4) | **62** (in 123 PDB entries) |
| distinct ligands | 4 | **77** |
| topologies | parallel only | parallel, hybrid and antiparallel all presentⁱ |
| experimental method | NMR, first model | X-ray and NMR |
| success cutoff | 2.5 Å | **2.0 Å** (stricter) |
| statistical test | none | paired exact binomial, clustered by quadruplex, Holm-corrected |
| replicate runs | triplicate (Vina only) | three passes, all stochastic arms |

ⁱ By PDB entry title, 43 of the 123 entries name a topology — all three
classes among them — and the remaining 80 name none. Because titles cover so
few, §3.9 annotates the fold from coordinates instead and reports difficulty by
class; the counting rule for both is given there.

Our purpose is not to overturn the 2021 conclusion. It is the opposite: we find
that the central inference **holds**, and we report it as a confirmation. What
a set of this size adds is that the claim can now be measured rather than
inferred. We can state what fraction of the poses a program generates correctly
it then ranks first — between 32% and 58%, depending on the program — rather
than observing that the two counts differ. We can show the result survives on
crystal structures, which the original set did not contain, and on a set that
includes non-parallel topologies. And we can attach a p-value to each comparison between
programs, which is what distinguishes "A scored higher than B" from "A is
better than B".

Five results follow that the earlier set could not have produced. The
difficulty is concentrated in the complexes rather than the programs: a third
of the benchmark is unsolved by every program tested. The programs disagree far
more than their similar success rates suggest, leaving a large gap between the
best single program and the union of all of them — which, we show, no simple
consensus can close. Difficulty tracks the quadruplex more closely than the
ligand, although ligand size and flexibility each predict it. **When a program
generates a correct pose and ranks a wrong one first, the wrong one is
frequently the correct one end for end on the same tetrad face** — in 40.8%
of the validated cases, the single commonest identifiable form of the error,
though not a majority of it — a
failure of orientation rather than of placement, and a narrower target for
improvement than "the scoring function is inaccurate". And one widely used
program family does not return the same answer twice on the same input, which
bears directly on how the existing literature's single-run results should be
read.

## 2. Methods

### 2.1 Set assembly

Candidates were drawn from the PDB by full-text "quadruplex" restricted to
entries containing DNA and at least one non-polymer component (320 entries,
17 December 2026). Each was classified automatically on G-tract pattern, ligand
drug-likeness (MW ≥ 250 Da, excluding a named additive list — glycerol, PEGs,
MPD, sulfate, spermine and buffers, since molecular weight alone admits
spermine and PEG), chain count and the presence of protein. Automatic verdicts
were then checked by hand against the primary literature for every entry
retained, and the retained set reduced to **126 entries / 210 binding
instances**. An *instance* is one ligand copy in one chain at one residue
number: an entry with four symmetry-related ligand copies contributes four
instances, because each has its own binding site and its own reference pose.

Four instances were excluded before any score was examined, by a rule written
in advance and applied to all 210: an instance is excluded when its receptor is
not the deposited structure near the ligand. Three lose site atoms (`7OTB`,
`7QVQ`, `8G2N`, 5–34 atoms each) and one has no channel cation where one is
required (`26JR`). The scored benchmark is therefore **206 instances / 123
entries / 77 distinct ligands**, listed entry by entry in §S5. Sensitivity to this exclusion is reported in
§3.10, with the full treatment in §S2.

Four further instances are flagged but **kept**: their deposited pose does not
contact its own receptor. Measured as the closest heavy-atom distance from the
reference pose to the prepared receptor, the set is sharply bimodal — 206 of
the 210 lie between 1.30 and 3.38 Å (median 3.03), nothing at all falls
between 3.4 and 5.0 Å, and four sit at 5.07–6.30 Å. (That 206 is a count over
the 210, and not the 206-instance scored benchmark above; the two coincide.) The gap, not the 5.0 Å
line drawn through it, is what identifies them. All four (`3CCO_NII_A3`,
`3TVB_DM1_A10`, `3TVB_DM1_B11`, `3TVB_DM1_B12`) are entries whose true binding
partner is a symmetry mate that the deposited asymmetric unit does not
contain, so no program can succeed on them: they take 0 hits in the 36 rows
that scored them, against a mean best-of-10 of 7.62 Å versus 3.91 Å for the
rest. They are kept because removing them would be removing instances for
failing, and because it changes nothing — excluding all four moves no arm by
more than 1.0 point and alters no ranking.

### 2.2 Preparation

All receptors and ligands were prepared once, identically, and every arm docks
the same files; the inputs are hash-frozen (`inputs.sha256`, 2842 files) and
every docking entry point verifies the manifest before running. The manifest
also pins four tool versions — OpenBabel, RxDock, the Schrödinger Suite and
smina — the ones installed as packages and so automatically discoverable. **DOCK 6 is
not among them**, because it was built from source and its version cannot be
read the same way; it is pinned instead by the upstream commit and the patch
named in §2.3, both in the repository. We state this rather than leave the
word "frozen" to cover a program it does not cover.

- **Receptors**: Schrödinger PrepWizard (Suite 2025-3, Build 131). Waters
  deleted. Channel cations retained; where an entry deposits none but the fold
  requires them, K⁺ was placed at the tetrad centroid.
- **Ligands**: LigPrep, retaining the deposited stereochemistry and protonation
  where the primary literature specifies it. Formal charges on metal complexes
  were set from the originating paper rather than from perception, for 28
  instances.
- **References**: the deposited ligand coordinates from the prepared complex.

Three entries (`26JR`, `6PNK`, `7QVQ`) fail an automated preparation check
for genuine atom loss and are reported as a limitation rather than repaired.
This is a different test from §2.1's, and the two lists are not the same.
§2.1 drops four *instances* whose receptor is not the deposited structure
near that ligand; this check flags whole *entries* with atom loss anywhere.
The consequences differ per entry. `7OTB`, `8G2N` and `26JR` each had one
instance, so losing it removes the entry: none of the three is in the scored
set. `7QVQ` lost one instance of four and **keeps the other three**, so the
entry remains. `6PNK` is flagged here but loses no instance and keeps both.
That is why the scored set is 206 instances over 123 entries while two of
the three entries named in this paragraph are still in it.

### 2.3 Docking

Eleven arms over four docking engines. Where this paper counts **five
programs** it is counting scoring functions that are independent of one
another: Vina and Vinardo are distinct functions sharing smina as their search
engine, so a pose they agree on is not independent evidence about the *search*,
though their rankings of it are independent. §3.3 and §3.4 use the five-way
count, and §5 carries the caveat. **Table 2** groups the two on one row because
they were run the same way.

Each arm was asked for **up to ten poses** per ligand — Glide
`POSES_PER_LIG 10`, smina `num_modes 10`, RxDock and DOCK 6 their equivalents.
Several arms return fewer for some instances, so "ten" is a ceiling
throughout, and the realised count is recorded for every instance.

**Table 2.** The eleven docking arms of five programs.

| program | arms |
|---|---|
| Glide (2025-3; Friesner et al., 2004, 2006) | SP, SP + `NUCLEIC_ACID_MODE`, XP, XP + `NUCLEIC_ACID_MODE` |
| RxDock (2013.1.1; Ruiz-Carmona et al., 2014) | default |
| smina / AutoDock Vina 1.1.2 lineage (Trott & Olson, 2010; Koes et al., 2013; Quiroga & Villarreal, 2016) | Vina and Vinardo scoring, in two search volumes |
| DOCK 6 (6.13.1; Allen et al., 2015) | grid score; Hawkins GB/SA rescore of those poses |

Up to ten poses per ligand in every arm, so top-1 and best-of-10 are comparable
across programs. Grid and cavity definitions are centred on the reference
ligand. The two Smina volumes test whether a larger search box advantages the
Vina family: the "tight" arms use Glide's box verbatim. All runs are
single-threaded with a fixed seed where the program accepts one.

**DOCK 6** was built from source at commit `c690a48` of
`github.com/docking-org/dock6`, BSD-3-Clause; the README names the release
6.13.1 and the binary's own banner reports v6.13, released July 2025. **The
`sphere_selector` binary is patched**, for a parsing defect that silently
corrupted the binding site; the defect, the fix and its regression test are in
§S1, and the patch is in the repository (`dock/sphere_selector_fix.patch.txt`).
No other program was modified.

The pipeline is the documented one: molecular surface, `sphgen`,
`sphere_selector` at 10 Å about the deposited ligand, `showbox` with an 8 Å
margin, `grid` at 0.3 Å spacing with a distance-dependent dielectric
(factor 4, 6–12 van der Waals exponents), then `dock6` anchor-and-grow
(`conformer_search_type flex`, 1000 orientations, `simplex_random_seed 0`).
An instance is attempted only if `sphere_selector` returns at least five
spheres.

*Charges.* Partial charges are EEM (Mortier et al., 1986), assigned by Open Babel (O'Boyle et al., 2011). This is not a
preference: of the models available, Gasteiger and MMFF94 each convert **zero**
molecules for these receptors, and `ambcc` is not an OpenBabel model at all.
EEM is the only one that works on the full set, and it is checked rather than
assumed — on the 2JT7 receptor it sums to exactly −20.000 over 20 phosphates.
A second charge arm was planned and abandoned for this reason.

*Clustering.* `cluster_rmsd_threshold` is left at its default of 1.0 Å. This
was tested rather than accepted: re-running 40 instances at 1.0 and 2.0 Å
changed no top-1 pose at all (tied on 36 of 36 scored, p = 1.000), and moved
best-of-10 on 16 with no consistent direction. The parameter does not matter
here.

*The GB/SA arm is a rescore, not a search.* It re-ranks the grid arm's ten
poses rigidly — `conformer_search_type rigid`, `orient_ligand no`,
`minimize_ligand no` — under the Hawkins GB/SA score (Hawkins et al., 1996), with solvent
dielectric 78.5, GB offset 0.09 and no salt screen. It therefore shares a pose set with the grid
arm, and **best-of-10 is identical between the two arms by construction**, so
only top-1 carries information. That identity was checked as an invariant and
holds on 195 of 199 instances; on four, DOCK 6's GB/SA pass returns fewer
poses than it was handed (5, 5, 6 and 8 of 10) from a byte-identical input,
and on one of those, `5LS8_QHL_C102`, best-of-10 moves from 14.46 to 14.78 Å.
The four are flagged `GBSA_POSE_DROP` and kept.

This matters for comparison with the prior literature. The only previous
systematic evaluation reports GB/SA improving top-1 substantially, but there
the solvation model drives the search; here it re-ranks a fixed pose set, which
is the weaker intervention. The two numbers are not directly comparable, and we
do not treat our result as contradicting theirs. A primary GB/SA search was
attempted and abandoned: it ran 8208 s and produced no pose, failing with
"Could not complete growth".

### 2.4 Scoring

Pose recovery is symmetry-corrected heavy-atom RMSD to the deposited ligand,
computed in place — no superposition — with Open Babel's `obrms` (O'Boyle et al., 2011). A pose counts
as recovered below 2.0 Å. That threshold is a convention, not a measurement.
It is the general docking convention, and it is **stricter than the 2.5 Å the
prior quadruplex evaluation used**, so our rates are not directly comparable
with theirs and are conservative against them. We keep the stricter value
rather than theirs because 2.0 Å is what the wider pose-prediction literature
reports, and we give the full RMSD distribution so a reader applying either cut
can recompute every rate.

**Where the cutoff is raised, and why it is not about symmetry.** For 11
instances the cutoff is raised, by a rule fixed in advance of scoring: an
entry's cutoff becomes **its own NMR ensemble spread** where that spread
exceeds 2.0 Å. These are seven NMR entries — `2MCC`, `2MGN`, `5MVB`, `6KN4`,
`6KXZ`, `7CPS`, `7CSK` — in which the deposited ligand moves further than
2.0 Å between models of the same deposition. Scoring those at 2.0 Å measures
the deposition rather than the docking: no pose could pass a threshold the
reference itself does not meet. The raised values run from 2.2 to 5.3 Å and are
recorded per instance, so every rate can be recomputed with or without
them. **This has nothing to do with ligand
symmetry**, which `obrms` handles separately by graph matching and which
needs no threshold change; §S2 reports every rate again at uniform
thresholds with these raised cuts set aside, and the headline rates move by
about a point.

**Metal coordination.** Metal–ligand bonds are removed from the reference and
from every pose before comparison. This is not cosmetic: a pose's metal bonds
would otherwise be re-derived from its own coordinates against a distance
threshold while the reference's were fixed at preparation, so for ligands whose
donors sit near that threshold no single reference matches every pose, and
11 of 1730 rows were unscoreable for that reason alone. That count, and the
count of affected rows below, were measured over the nine arms in place when
the fault was found, before DOCK 6 was added; the eleven-arm table has 2125
rows. Removing every bond
that touches a metal makes both sides identical in treatment. The metal atom is
retained and still contributes to the RMSD. **This change can only lower an
RMSD, never raise one** — removing bonds enlarges the set of graph matchings
available to `obrms`, which returns the minimum over that set — and it is
therefore reported with its direction stated: of the 20 affected rows, all 20
improved. Instances carrying no structural flag — a set that by construction
contains no metal, since METAL is one of the flags — are bit-identical under
the two rules (0 of 143 moved). The scored set holds 41 metal instances and
165 without one. The previous rule remains available
(`METAL_RULE=repair`) and reproduces the earlier table exactly.

DOCK 6 writes poses as mol2 and is the only program here that does, so its
poses are converted to SDF before comparison. That conversion proved to be the
single largest source of error in this work. It lost the metal element, which
made **38 of 199 rows in the grid arm and 35 of 196 in the GB/SA arm**
unscoreable — every metal instance either arm answered — and it left bond
records pointing at bonds that no longer existed, which made a further seven
instances unreadable rather than merely unscored. Both are corrected and both
are documented in §2.5 and §S1, with the evidence that the correction touched
no other arm.

### 2.5 Silent defects in the docking toolchain

Cross-checking the DOCK 6 pipeline against its own outputs uncovered five
defects — two in DOCK 6 and three in the OpenBabel round trip that prepares
its input — none of which reports anything. Each returned plausible output in
the expected place and was detected only by one quantity contradicting
another. Three of the five would have produced a publishable-looking
number: a sphere-selection parse that silently truncates the binding site; a
valueless-parameter fault under which **the GB/SA arm had never produced a
single pose**; and two conversion faults that discarded DOCK 6's metal
complexes outright — the element lost in the mol2-to-SDF step, and stale
zero-order-bond records that made the file unreadable. A fifth, the charge
round trip renaming atoms it has no parameters for, had DOCK 6 docking six
ruthenium-coordinating nitrogens as hydrogens. All are corrected here, the
patch is in the repository, and every DOCK 6 figure in this paper is
post-correction.
Because the failures are silent, we cannot say how far they reach into
existing literature. §S1 gives each defect, how it was found and what it cost.

### 2.6 Statistics

Arms are compared pairwise on the instances both answered, with an exact
two-sided binomial test on the discordant pairs (McNemar's test without the
chi-squared approximation, the discordant counts being 14–72). The two
figures in §3.6 are not comparisons between arms and do not use that test:
they are permutation tests, in which difficulty is shuffled across instances
with the pairing design held fixed over 10 000 replicates, which needs no
distributional assumption.

**Clustering.** The 206 instances are not 206 independent observations: they
come from 123 PDB entries and only 62 distinct quadruplexes — 55 distinct
sequences, seven of which appear at more than one chain stoichiometry and are
counted once per stoichiometry, since a sequence folded as a dimer is not the
same structure as the same sequence folded as a monomer — and a
sequence contributing several instances contributes correlated ones. An exact
McNemar test over all 206 ignores this and returns a p-value that is too
small. Every comparison this paper calls significant is therefore repeated
with a bootstrap that resamples whole quadruplexes, 20 000 times, and both
figures are given where they disagree. The separability verdicts of §3.1 do
not change under it — three of ten arms separable from the leader at top-1 and
eight of ten at best-of-10, by either test — but two individual claims do, and
they are reported as not established rather than as findings.

**Pose re-ranking (§3.11).** A term's discrimination is measured *within* a
pool and never across pools: its AUC is the chance that a correct pose of one
instance is ranked ahead of an incorrect pose of the same instance, ties
counting a half, averaged over the pools that hold both. Throwing every pose
of every instance into one ranking measures something else and measures it
misleadingly — Glide XP's docking score reaches 0.630 that way against 0.496
within pools, because complexes differ in how favourably they score at all
and a pooled ranking is driven by that offset rather than by which pose is
right (§S7.1). Terms are chosen inside a leave-one-cluster-out fold on the
training clusters alone, so that a term picked after seeing the answer cannot
flatter the gain it produces; candidates are restricted to quantities the
program computed about the pose, which excludes a pose's own rank and its
internal conformer index.

Gains are tested by a cluster sign-flip permutation — under the null that
re-ranking changes nothing, the sign of each cluster's paired difference is
exchangeable — and not by doubling the tail of the cluster bootstrap, which
an earlier version of this analysis did. The two disagree, and the bootstrap
is the more permissive: for Glide XP the doubled tail gives 0.032 where the
permutation gives **0.066**, and for Glide SP it gives 0.000 for a loss of
1.7 points whose permutation p is **1.000**. A bootstrap describes where the
estimate would fall on resampled data, not how often a null would produce
something this large, and that SP value is what the confusion looks like once
the whole resampled distribution lies on one side of zero. Both are kept in
`rerank_summary.tsv`; only the permutation value is reported (§S7.3).
**Multiplicity.** Holm–Bonferroni across the family of arm comparisons is
reported alongside the raw p-value wherever a claim rests on a single test.
It is not applied to the headline rates, which are descriptive.

The classification in §3.8 uses neither. Each arm's count of reversed
top-ranked poses is tested against the reversal rate among the poses that
were actually available to be chosen instead — that is, that arm's own
**incorrect** poses for the same instance, every correct pose removed from
the pool, since a correct pose is not an alternative the arm could have
picked and still failed. The baseline is therefore neither a nominal half
nor the rate over all generated poses, which earlier drafts used and §3.8
sets aside. For the stricter definition, which also requires the same tetrad
face and a centroid within 3.0 Å, both sides narrow together: within each pool
the **denominator is every incorrect pose** and the **numerator only those
incorrect poses satisfying all three conditions** — reversed by correlation,
on the deposited face, and within 3.0 Å — so the expected rate is the chance
that one pose drawn from that pool qualifies. Each pool contributes a single
draw, matching the single top-ranked pose the observation counts, rather than
being weighted by how many poses it holds. The four arms are then
combined by resampling the 110 distinct complexes that lie behind their 173
ranking failures, 20 000 times, which is what stops a complex docked by several
arms from counting as several independent observations; the pooled binomial
that ignores this is reported alongside, and rejected, in §3.8.

Forty-seven p-values appear in the body, and §3.11's table reports five
more as bare column entries, one for each arm where a term could be chosen;
the Holm-adjusted value given beside Glide XP's is an adjustment of one of
those five and not a further comparison. They are of three kinds — exact
binomial tests on discordant pairs, permutation tests, and the cluster
bootstraps described above — and they are reported without multiplicity
correction except where a Holm-adjusted value is given beside them. The
Abstract repeats three and one figure caption one more; those repeats are not
further comparisons and are not counted. One of the forty-seven, the pooled
binomial in §3.8, is reported only in order to be set aside as invalid. P-values near 0.05 are treated as describing the data rather than
establishing a difference, and one such comparison is reported as not a
difference in §3.5.

---

## 3. Results

### 3.1 All eleven settings perform poorly, and most are not separable

Pose recovery under every arm is given in **Table 3**, at top-1 and at
best-of-10.

**Table 3.** Pose recovery under all eleven settings, with Wilson score
intervals. *n* is the number of the 206 benchmark instances that arm answered;
each arm is scored only on those. The best value in each column is in bold.

| program | setting | n | top-1 (95% CI) | best-of-10 (95% CI) |
|---|---|---:|---:|---:|
| Glide | SP | 178 | **20.8%** [15.5–27.3] | 44.4% [37.3–51.7] |
| Glide | SP + nucleic-acid mode | 178 | 20.2% [15.0–26.7] | 43.3% [36.2–50.6] |
| Glide | XP | 184 | 16.8% [12.1–22.9] | 33.7% [27.3–40.8] |
| Glide | XP + nucleic-acid mode | 184 | 19.0% [14.0–25.3] | 32.6% [26.3–39.7] |
| RxDock | default | 206 | 15.5% [11.2–21.1] | **48.1%** [41.3–54.9] |
| DOCK 6 | grid score, EEM charges | 199 | 18.1% [13.4–24.0] | 34.7% [28.4–41.5] |
| DOCK 6 | Hawkins GB/SA rescore | 196 | 16.8% [12.2–22.7] | 34.2% [27.9–41.1] |
| smina | Vinardo | 200 | 14.0% [9.9–19.5] | 32.0% [25.9–38.8] |
| smina | Vinardo, Glide's box | 200 | 10.0% [6.6–14.9] | 31.0% [25.0–37.7] |
| smina | Vina | 200 | 11.5% [7.8–16.7] | 29.5% [23.6–36.2] |
| smina | Vina, Glide's box | 200 | 9.0% [5.8–13.8] | 27.5% [21.8–34.1] |

**At top-1 the table separates almost nothing.** Eight of the eleven settings —
Glide SP itself and seven others — cannot be told apart at top-1:
SP+NA (13:12, p = 1.000), XP (19:12,
p = 0.281), XP+NA (20:17, p = 0.743), RxDock (27:17, p = 0.174), both DOCK 6
arms (19:14, p = 0.487; 24:15, p = 0.200) and Vinardo (26:15, p = 0.117). Only
the three weakest Smina arms are separable. A reader choosing a program for
top-1 pose recovery on this evidence has, for most of the table, no basis for
the choice.

**At best-of-10 the picture is sharper**, though not as sharp as the exact
tests alone make it look. Three settings form a top group that cannot be told
apart: Glide SP, Glide SP+NA and RxDock (SP against RxDock 27:30, p = 0.7914;
SP against SP+NA 8:6, p = 0.7905). **RxDock is separable from each of the remaining eight**, and stays
so when whole quadruplexes are resampled instead of instances
(RxDock against DOCK 6 51:21, p = 0.0005, clustered p = 0.002). **Glide SP is
separable from six of those eight.** Its margin over the two DOCK 6 arms
(38:20, p = 0.025) does not survive: resampling quadruplexes puts the difference
at +10.5 points with an interval from −1.1 to +22.2 (p = 0.084), and Holm
correction across this family of comparisons leaves it at 0.099. So the search
step does distinguish programs, more securely for RxDock than for Glide SP,
while the ranking step does not distinguish them at all.

Two negative results follow. Glide's `NUCLEIC_ACID_MODE`, the one setting in
the study designed for this target class, produces no detectable change
(SP vs SP+NA p = 0.791; XP vs XP+NA p = 0.845); with these interval widths an
effect of a few points would not have been detected either. And Glide XP, the more
expensive and nominally more accurate mode, is **significantly worse** than SP
on best-of-10 (31:12, p = 0.005).

**Figure 1** shows both metrics for all eleven arms, ordered by best-of-10.
**Figure 2** shows the same comparison as a function of the cutoff rather than
at 2.0 Å alone: the vertical gap between each program's solid and dashed curve
is its ranking loss, and that gap is wide at every threshold, not only at the
one we chose.

**The denominators differ, and that could flatter a program.** *n* in Table 3
runs from 178 to 206, so those rates are conditional on the program having
processed the input at all, and the instances a program drops are not a random
sample: they include unsupported atom types and the chemically awkward
complexes. A program that fails to load the hard cases would look better for
it. Table 4 therefore gives each arm three ways — on the instances it
answered, on the whole benchmark with an unanswered instance counted as a
failure, and on the **164 instances every one of the eleven arms answered**.

**Table 4.** Each arm scored on three populations, top-1 / best-of-10. The
first column is Table 3. The second counts an unanswered instance as a failed
prediction, which is what a user experiences. The third is the common subset,
which is the controlled comparison between programs.

| arm | answered | all 206 | common 164 |
|---|---:|---:|---:|
| Glide SP | 20.8 / 44.4 | 18.0 / 38.3 | **22.6** / 45.7 |
| Glide SP + NA | 20.2 / 43.3 | 17.5 / 37.4 | 22.0 / 44.5 |
| Glide XP | 16.8 / 33.7 | 15.0 / 30.1 | 18.3 / 34.1 |
| Glide XP + NA | 19.0 / 32.6 | 17.0 / 29.1 | 20.7 / 34.8 |
| RxDock | 15.5 / 48.1 | 15.5 / **48.1** | 15.9 / **48.2** |
| DOCK 6 grid | 18.1 / 34.7 | 17.5 / 33.5 | 17.7 / 34.1 |
| DOCK 6 GB/SA | 16.8 / 34.2 | 16.0 / 32.5 | 16.5 / 34.1 |
| smina Vinardo | 14.0 / 32.0 | 13.6 / 31.1 | 15.9 / 34.8 |
| smina Vinardo, Glide's box | 10.0 / 31.0 | 9.7 / 30.1 | 11.0 / 32.9 |
| smina Vina | 11.5 / 29.5 | 11.2 / 28.6 | 12.2 / 30.5 |
| smina Vina, Glide's box | 9.0 / 27.5 | 8.7 / 26.7 | 9.1 / 28.7 |

**Relative performance depends on the evaluation population.** On the common subset Glide SP's top-1 rate
goes *up*, from 20.8% to 22.6%, while RxDock's barely moves (15.5% to 15.9%)
because RxDock answered everything already. The instances Glide dropped were
not ones the other arms solved either, so its top-1 lead is not an artefact of its
coverage. On the whole benchmark the picture changes in the other direction:
counting an unanswered instance as a failure costs Glide SP 2.8 points at
top-1 and 6.1 at best-of-10, and leaves **RxDock the clear best-of-10
performer at 48.1% against Glide SP's 38.3%**. The two readings answer
different questions — how good a program is when it runs, and how much it gets
you across a real set — so both are reported. What follows uses the
answered-instance rates, since the paired tests discard an instance either arm
missed anyway; the full-benchmark column is the one to quote.

<!--FIG 1-->
<!--FIG 2-->

### 3.2 Final ranking loses more accuracy than any available change of program

Best-of-10 is what the search found; top-1 is what the function
ranked. **No setting ranks first more than 58.3% of the correct poses it
already generated.** Glide SP ranks 46.8%, RxDock 32.3%.

The size of that loss is the point. RxDock finds a correct pose for 99 of 206
instances and puts it first for 32: it **discards 32.5 points of benchmark
accuracy on poses it had already generated**, which is more than the entire
20.6-point spread between the best and worst search in the study. Glide SP
discards 23.6 points the same way. No change of program recovers as much as a
better ranking of what one program already finds.

**That difference carries an interval.** Setting 32.5 beside 20.6 compares two
uncertain numbers, so their difference was bootstrapped directly, resampling
whole quadruplexes and recomputing both terms inside every replicate.
Over 20 000 replicates of the 62 quadruplex clusters the difference is **12.0
points, 95% CI 1.5 to 18.6**, and 1.4% of replicates put it at or below zero.
The interval excludes zero, so the comparison is not an artefact of reading
two independent intervals side by side; its lower bound says only that the
ranking deficit exceeds the inter-arm spread by at least a point and a
half.

**That is a comparison between two remedies, not a budget of all failure.**
Decomposing each arm's instances into the three things that can happen to them
makes the limit of the claim explicit (Table 5). For every arm, the share with
no correct pose to rank is *larger* than the share lost in ranking: RxDock
loses 32.5 points to ranking and 51.9 points to never having retained a
correct pose at all. So the correct statement is that **perfect ranking of the
poses already retained would buy more than any available change of program**,
and not that ranking accounts for most docking failure. It does not: the
largest single component, for all eleven arms, is the instances where ten
retained poses contained nothing correct.

**Table 5.** Where each arm's accuracy goes, on the instances it answered.
*Top-1* is correct and ranked first. *Ranking* is correct among the ten but
not ranked first — recoverable by ranking alone. *Never retained* had nothing
correct among the ten to rank. The three sum to 100%.

| arm | top-1 | ranking | never retained |
|---|---:|---:|---:|
| Glide SP | 20.8% | 23.6% | 55.6% |
| Glide SP + NA | 20.2% | 23.0% | 56.7% |
| Glide XP | 16.8% | 16.8% | 66.3% |
| Glide XP + NA | 19.0% | 13.6% | 67.4% |
| RxDock | 15.5% | **32.5%** | **51.9%** |
| DOCK 6 grid | 18.1% | 16.6% | 65.3% |
| DOCK 6 GB/SA | 16.8% | 17.3% | 65.8% |
| smina Vinardo | 14.0% | 18.0% | 68.0% |
| smina Vinardo, Glide's box | 10.0% | 21.0% | 69.0% |
| smina Vina | 11.5% | 18.0% | 70.5% |
| smina Vina, Glide's box | 9.0% | 18.5% | 72.5% |

**Table 5b.** The same decomposition as Table 5, read at four pose counts
from a single re-run, for the two arms whose retained-pose count can be varied
directly. Columns as in Table 5. Because this is a separate run of a
stochastic search, its ten-pose row differs from Table 5 by up to a point —
the reproducibility margin of §S2 — rather than reproducing it exactly. Top-1
cannot move with the pose count, the first pose being the same pose at every
depth, which is a check on the truncation rather than a result.

| arm | poses retained | top-1 | ranking | never retained |
|---|---:|---:|---:|---:|
| smina Vina | 10 | 11.5% | 18.5% | 70.0% |
| smina Vina | 20 | 11.5% | 26.0% | 62.5% |
| smina Vina | 50 | 11.5% | 35.0% | 53.5% |
| smina Vina | 100 | 11.5% | **39.5%** | **49.0%** |
| smina Vinardo | 10 | 13.0% | 18.5% | 68.5% |
| smina Vinardo | 20 | 13.0% | 25.5% | 61.5% |
| smina Vinardo | 50 | 13.0% | 29.5% | 57.5% |
| smina Vinardo | 100 | 13.0% | **31.0%** | **56.0%** |

**And "retained" is not "generated".** Every program uses its scoring function
during the search as well as after it, so a correct pose may have been built
and dropped on score before it reached us. The "never retained" column is
therefore not a clean measure of search failure, and the paper reserves
*retained-pose recovery* and *final ranking* for what it measures.

**How much of that column is the pose count.** Smina's retained-pose count can
be raised without re-searching, so one search per scoring function was read at
four depths (Table 5b); read at ten it reproduces the main arms to within half
a point. Vina's best-of-N rises from 30.0% to 51.0% and Vinardo's from 31.5%
to 44.0%, gains of 21.0 points (95% CI 14.3 to 28.7) and 12.5 points (8.3 to
17.5) over 61 quadruplex clusters, with no bootstrap replicate at or below zero.
For 42 Vina instances and 25 Vinardo instances the first correct pose lies
beyond rank 10. Two cautions. Both caps moved: the default energy window of 3
kcal/mol returns about thirty poses however many are requested, so this
compares 100 poses within 15 kcal/mol against 10 within 3. And a deep pose is
only interesting if it is real — the closest receptor contact among those 67
deep poses is 2.18 Å, median 3.09 to 3.20 Å, and none falls below the 2.0 Å
screen of §S2.

**The conclusion holds at ten times the pose count.** Never-retained remains
the largest of the three components for both arms — 49.0% against 39.5% lost
to ranking for Vina, 56.0% against 31.0% for Vinardo — while the value of
ranking more than doubles for Vina. The deficit is if anything understated at
ten poses. The other nine arms, whose pose counts cannot be varied without
re-gridding or re-licensing, are untested.

**Where DOCK 6 qualifies this.** DOCK 6 is among the *better* rankers here,
putting 52.2% of its correct poses first, and still lands mid-table because
its search finds less (best-of-10 34.7% against RxDock's 48.1%). The two steps
therefore fail to different degrees in the same program, and a program can be
sampling-limited while ranking well: DOCK 6 is. We measure the two deficits
separately; that does not make them statistically independent, which these
data cannot show. What this work supports is not that sampling is adequate everywhere, but
that **no setting tested converts more than 58.3% of its own retained correct
poses into a first-ranked pose**, and that for the strongest arms this ceiling
costs more accuracy than any available change of program. That is the sense in
which the 2021 inference holds.

### 3.3 Just under a third of the benchmark defeats every program

The five are Glide SP, RxDock, smina Vina, smina Vinardo and DOCK 6 with EEM
charges: five scoring functions over **four engines**, since Vina and Vinardo
share smina's search (§2.3). Agreement among them is therefore weaker
evidence about the *search* than five separate implementations would give.

Over these five, **64 of 206 instances (31.1%) are not
solved by any, even at best-of-10**, and only 14 (6.8%) by all five. That
denominator counts an instance as unsolved when a program did not answer it as
well as when it answered and missed; restricted to the 167 instances all five
programs answered, the figure is 49 (29.3%). We quote both because they differ
and the choice is not obvious: the first is the share of the benchmark a user
gets no correct pose for, the second the share on which five programs were
genuinely compared. Figure 3 shows the second. Adding
DOCK 6 to the four-program comparison rescued 7 of the 71 previously
unsolved — a measurable contribution, and a small one against the size of the
residue. That the same complexes defeat every configuration points to a
shared, target-associated contribution rather than to any one program.
Taking all eleven arms rather than the five representative configurations, **57 of 206
are solved by no arm here**: seven of the 64 fall to a Glide variant or a
tight-box arm that the five-program count excludes. We report 64 as the
headline because five representative configurations is the defensible unit, and 57 as
the floor.

These are a defined, reusable hard set, listed instance by instance in
§S4. **Figure 3** gives the full distribution, and **Figure 4** shows every instance against every arm: the
hard set is the contiguous block at the left edge, and the vertical striping
to its right is the disagreement §3.4 quantifies.

<!--FIG 3-->
<!--FIG 4-->

### 3.4 The programs disagree usefully, and consensus cannot exploit it

On the 167 instances all five answered, the union of their top poses is correct
for **44.3%** against **22.2%** for the best single program. A 3-of-5 majority
is correct for **13.2%** — far worse than Glide SP alone, because the programs
agree mainly when they are all wrong. Adding a fifth program widened the prize
(40.7% to 44.3% on the same 167 instances) without making it any easier to
claim. The union is an oracle,
reported as the size of the prize and as an explicit negative result on naive
consensus.

### 3.5 Difficulty tracks identifiable structural features

65 of 210 instances carry at least one pre-specified flag (metal complex, no
channel cation, ambiguous reference, assembly required, ligand modelled in more
than one position, covalent); 63 of these survive into the 206-instance scored
benchmark. §S3 defines every flag and gives its count, including the five
recorded but not used in this split. Best-of-10 on the two subsets (**Table 6**):

**Table 6.** Best-of-10 recovery on the structurally clean and the flagged
instances, five representative configurations. *Drop* is the difference between the
two, in percentage points.

| arm | clean | flagged | drop |
|---|---:|---:|---:|
| Glide SP | 53.2% (n=124) | 24.1% (n=54) | **29.2** |
| Glide XP | 37.2% (n=129) | 25.5% (n=55) | 11.8 |
| RxDock | 49.0% (n=143) | 46.0% (n=63) | 2.9 |
| DOCK 6 grid | 34.5% (n=142) | 35.1% (n=57) | **−0.6** |
| smina Vinardo | 31.9% (n=141) | 32.2% (n=59) | −0.3 |

**Figure 5** plots both subsets for every arm. **Glide SP is the outlier, not
the rule.** It loses 29 points between the
subsets; RxDock loses three, and DOCK 6, Vinardo and Vina lose nothing at all —
DOCK 6 and Vina are marginally *better* on the flagged subset. Vina has no row
in Table 6, which gives one arm per independent program; its drop is −3.8,
the largest of the three. The headline tie
is therefore two opposite effects cancelling, though only one of the two is
established. **SP beats RxDock on clean complexes at top-1** (25:8,
p = 0.005), and that survives both resampling by quadruplex (p = 0.012) and
Holm correction (0.027). The opposite effect on the flagged subset points the
same way but is not established: RxDock leads SP there at best-of-10 by 4:13,
p = 0.049 on the exact test, but resampling quadruplexes gives an interval from
−43.2 to +6.8 points (p = 0.194) and Holm leaves it at 0.147. Seventeen
discordant pairs over a 63-instance subset cannot carry a conclusion. Since 41
of those 63 are metal complexes, the reading we favour is that Glide's
treatment of coordination chemistry, rather than the difficulty of the
complexes, drives the clean-subset gap — a reading the flagged-subset
comparison is consistent with and does not demonstrate. The flags were
specified before docking, but the decision to analyse along them was taken
after the headline was seen, so this is an exploratory analysis of
pre-specified strata and not a pre-registered test.

<!--FIG 5-->

RxDock over Vinardo on flagged complexes is not a difference (16:6,
p = 0.052), and turns on a single instance either way.

**The chemical exclusion on its own.** The clean-versus-flagged split pools
problems of different kinds — an absent channel cation, an ambiguous reference
and a coordinated ruthenium are not the same difficulty — so the chemically
defined exclusion is reported separately: every metal-containing and
covalently bound instance removed, 42 of 206, leaving **164 instances with no
metal and no covalent bond** (Table 6b). Most headline conclusions re-derive on this subset,
two sharpen, and one weakens; the weakening is reported here rather than left
to the point estimate. Glide SP rises
from 20.8% to **24.1%** at top-1 and RxDock falls from 15.5% to **11.6%**, so
the top-1 gap between them widens rather than closing; RxDock's ranking deficit
grows from 32.5 to **34.1 points**. The headline difference of §3.2 stays
positive at **10.0 points** but **its interval now crosses zero, −4.6 to 18.0
(p = 0.096)**, against 1.5 to 18.6 on the full set. Dropping 42 of 206
instances costs enough precision that the comparison is no longer established
on what remains, so on this subset we report the direction and not the
finding. The inter-arm spread also widens, from 20.6 to 24.1 points, which is
most of why: the quantity being exceeded grows while the sample shrinks. The result that moves most is the hard set, and it
moves the wrong way for the comfortable reading: with the metal complexes gone,
the share of the benchmark no program solves **rises from 31.1% to 35.4%**, and
on the subset all five answered from 29.3% to 32.4%. So the metal complexes do not explain the
benchmark's poor recovery: removing them leaves a set that is harder, not
easier. That is weaker than saying the metal chemistry is irrelevant, and
deliberately so — removing a chemical class also changes the distribution of
receptors, ligand sizes and binding modes, so what this comparison licenses
is that metal chemistry is not the explanation, not that it has no effect.

**Table 6b.** Headline rates with metal-containing and covalent complexes
excluded, against the full benchmark. *n* is the number of instances each arm
answered within the stated set.

| arm | n (all) | top-1 | best-10 | n (no metal) | top-1 | best-10 |
|---|---|---|---|---|---|---|
| Glide SP | 178 | 20.8% | 44.4% | 145 | **24.1%** | 47.6% |
| Glide SP+NA | 178 | 20.2% | 43.3% | 145 | 24.8% | 46.9% |
| Glide XP | 184 | 16.8% | 33.7% | 150 | 15.3% | 32.7% |
| Glide XP+NA | 184 | 19.0% | 32.6% | 150 | 17.3% | 31.3% |
| RxDock | 206 | 15.5% | 48.1% | 164 | **11.6%** | 45.7% |
| DOCK 6 grid | 199 | 18.1% | 34.7% | 158 | 17.1% | 31.6% |
| DOCK 6 GB/SA | 196 | 16.8% | 34.2% | 158 | 15.2% | 31.6% |
| Vinardo | 200 | 14.0% | 32.0% | 162 | 11.7% | 27.8% |
| Vinardo, tight box | 200 | 10.0% | 31.0% | 162 | 8.0% | 27.2% |
| Vina | 200 | 11.5% | 29.5% | 162 | 9.3% | 25.3% |
| Vina, tight box | 200 | 9.0% | 27.5% | 162 | 8.0% | 23.5% |

### 3.6 Difficulty follows the quadruplex more closely than the ligand

§3.5 shows that difficulty tracks pre-specified flags. That leaves the more
basic question open: is a hard instance hard because of the *fold* it is
docked into, or because of the *ligand* being docked? The set can answer it,
because the two are crossed — 26 quadruplexes carry more than one
ligand, and 22 ligands appear against more than one quadruplex.

Take difficulty to be the number of the five representative configurations that recover
a correct pose, and ask how much two instances differ in it, grouped by what
they share (**Table 7**, **Figure 6**):

**Table 7.** Mean difference in difficulty between the two instances of a
pair, grouped by what the pair shares. Difficulty is the number of the five
representative configurations that recover a correct pose.

| the two instances share | mean difference | pairs |
|---|---:|---:|
| the same PDB entry | 1.16 | 109 |
| the same quadruplex, a different entry | **1.41** | 269 |
| the same ligand, a different quadruplex | 1.76 | 218 |
| nothing | 1.92 | 13 255 |

<!--FIG 6-->

Two instances of the same quadruplex agree on difficulty far more than chance
allows (permutation test over 10 000 shuffles of difficulty across instances
with the design held fixed, p = 0.0001). **Two instances of the same ligand do
not** (p = 0.17). The asymmetry is the result: quadruplex identity shows the stronger pairwise
association with difficulty, while ligand identity shows none detectable in
this design. The complementary models of the next paragraphs do not establish
a robust predominance of receptor-associated variance, and the ligand
component they estimate is not zero.

**Those two p-values do not by themselves establish the asymmetry, so it is
tested directly.** A significant result for one factor beside a
non-significant result for the other is not a significant difference between
them — the two could sit either side of 0.05 with overlapping effects. The
quantity the claim needs is the **gap between the two group means**, which is
**0.36 programs** (1.76 for same-ligand pairs against 1.41 for
same-quadruplex pairs), and under the same shuffle that gap is reached by
chance with **p = 0.027**. The asymmetry is therefore established as a
difference and not only as two separate verdicts. It is the weaker of the two
statements available: the quadruplex effect itself is far stronger (p = 0.0001)
than the margin by which it beats the ligand effect.

The same-quadruplex pairs are deliberately restricted to *different* PDB
entries. Two ligands in one deposited structure share an experiment, a
resolution and a preparation, and that would explain their agreement without
the fold explaining anything; excluding them moves the figure from 1.42 to
1.41 and the p-value from 0.0002 to 0.0001, so the effect is not an artefact
of shared provenance. Pairs from the same entry agree most of all (1.16),
as expected, since they share everything.

**A model puts the asymmetry in proportion, and cuts it down.** A permutation
test on pairwise agreement establishes an association but estimates no share
of variance. Fitting
the outcome directly — recovery at best-of-10 for each of the five representative
configurations on each of the 167 instances they all answered, 835 observations,
with quadruplex, ligand and PDB entry entered together as crossed
random effects — gives variance components of **0.055 for the quadruplex and
0.031 for the ligand**, a ratio of **1.77 to 1**, with the entry contributing
nothing once the other two are in. The direction agrees with the paired test.
The magnitude does not support much: those components are **22.4% and 12.6%**
of the total, and **65.0% is residual** — neither the quadruplex nor the
ligand. Seen marginally rather than as variance, the two are not separable at
all: a binomial GEE gives an exchangeable within-quadruplex correlation of
**0.201** against a within-ligand correlation of **0.219**, which is the wrong
way round. The ratio is also sensitive to the
clustering unit: grouping on the sequence alone rather than on sequence and
stoichiometry takes it from 1.77 to **1.38** (§S6), a defensible change of
unit that moves it by a fifth. We therefore claim the asymmetry as an
association in the paired design and not as a share of explained variance,
and §4 draws no priority between receptor representation and
ligand-specific scoring from it.
Statsmodels has no crossed logistic mixed model, so this is a linear mixed
model on a binary outcome; the components are on the probability scale and are
read as relative sizes rather than as logit variances.

The specification in full, so it can be repeated or disputed: the response is
best-of-10 recovery coded 0/1; configuration enters as a fixed effect
(`hit ~ C(arm)`); quadruplex, ligand and PDB entry enter as crossed random
intercepts, fitted as a single group with `vc_formula` in statsmodels'
`MixedLM`, by **restricted** maximum likelihood; the 835 observations are the
167 instances all five configurations answered, so each instance contributes
five correlated rows and no instance-level random effect sits on top of them
— the residual therefore absorbs both instance effects and configuration
noise, which is part of why it is large.

**Convergence, and why REML.** The entry component is estimated at the
boundary, at zero, and with maximum likelihood this model **does not
converge**: the optimiser fails through Nelder–Mead, L-BFGS and conjugate
gradient and returns a gradient norm of 0.37. We report the REML fit, which
converges on the same model. The choice does not move the answer — the
quadruplex-to-ligand ratio is 1.75 under ML, 1.77 under REML, 1.75 with the
entry term dropped and ML, and 1.78 dropped and REML, and three of those four
converge. A boundary estimate is not evidence that entry contributes nothing,
only that nothing is left for it once quadruplex and ligand are in. The
analysis script now refuses to report any fit that has not converged.

This sharpens §3.3. The hard set is not a collection of awkward molecules, it
is a collection of awkward *targets*, and a ligand that defeats every program
against one quadruplex may be recovered against another.

This is a statement about ligand *identity*, which is the only thing a paired
design can test. It does not say that nothing about the ligand matters, and
§3.7 shows that two of its continuous properties do. Nor does it say which
property of the quadruplex carries the effect: §3.9 annotates the fold and
finds that this set cannot establish it as the carrier.

### 3.7 Which ligands are hard: size and flexibility, not flatness

§3.6 asks whether difficulty follows
the quadruplex or the ligand and answers: the quadruplex. It asks that of
ligand *identity*, and identity is not all a ligand has. Four descriptors
were computed from the deposited coordinates for **136 of the 167 instances
that all five representative configurations answered** — the 136 for which at least
two tetrad layers resolve from the receptor, so that position relative to the
stack is measured rather than guessed — and each correlated against
difficulty, the number of those five recovering a correct pose, with
intervals from resampling whole quadruplexes. The 31 excluded are
those whose stack could not be resolved; they are not a random sample of the
set, and §5 carries the caveat. The four are given in **Table 8**.

**Table 8.** Ligand descriptors against difficulty, over the 136 instances
whose tetrad stack resolves. ρ is Spearman's rank correlation; intervals come
from resampling whole quadruplexes.

| descriptor | median | Spearman ρ | 95% CI | p |
|---|---|---|---|---|
| heavy atoms | 32 | **−0.42** | −0.59, −0.23 | <0.001 |
| rotatable bonds | 1 | **−0.40** | −0.59, −0.16 | 0.002 |
| planarity, Å | 0.45 | −0.37 | −0.55, −0.15 | 0.001 |
| longest span, Å | 13.47 | −0.38 | −0.56, −0.17 | <0.001 |

Every one is negative: larger, more flexible, less flat and longer ligands are
solved by fewer programs. Four descriptors are not four findings, though.
Heavy atoms, span and planarity intercorrelate between 0.54 and 0.75, and once
heavy-atom count is partialled out, planarity falls to −0.12 and span to
−0.07. Rotatable bonds does not behave that way: its correlation with size is
0.05, and it holds at −0.41 with size removed. **Size and flexibility
therefore carry separable signal**, while the apparent planarity effect is
attenuated to nothing once molecular size is controlled for. Partial
correlation shows that the two are not redundant in these data; it does not
establish that they act independently, and with four intercorrelated
descriptors over 136 instances we do not claim they do. Taking the planarity
row at face value would support "flat ligands dock better", which these data
do not show.

Flexibility surviving on its own is the more useful half. Size is in part a
statement that scoring gets harder with more atoms, which is true of docking
anywhere. Flexibility is a statement about conformational search, and it says
that for quadruplex ligands the sampling problem is not solved — which agrees
with §3.2, where for every arm the largest component is the instances no
correct pose was retained for: a ligand with several rotatable bonds is
measurably less likely to be recovered by any of the five.

**Binding mode cannot be separated from the receptor.** Classifying each
deposited ligand by where it sits relative to the G-tetrad planes — located by
grouping guanine O6 atoms into layers along the channel axis — gives 104
end-stacked complexes, 23 in a groove or off the side, and 9 within the stack.
End-stacked complexes are easier, 2.36 of five programs against 1.26, which is
the expected direction. The difference is not significant (p = 0.410), and the
reason matters more than the number: binding mode is nearly constant within a
given quadruplex, so permuting at the quadruplex level leaves almost nothing to
permute. Mode is confounded with the receptor, and §3.6 has already shown that
difficulty follows the receptor. This set cannot separate them, and a larger
set of the same construction would not either.

This qualifies §3.6 rather than contradicting it. Ligand identity does not
predict difficulty on these data; two ligand properties do. The receptor
remains the stronger signal, and §3.6's own limitation already allowed that
its ligand null rested on 218 pairs.

### 3.8 A recurrent wrongly ranked pose: the ligand end for end

The rates of §3.2 do not say what the wrongly ranked pose looks like. This
section does.

Call an instance a **ranking failure** for an arm when that arm generated a
pose within 2.0 Å and put one beyond 2.0 Å first. For each, the top-ranked
pose was classified by projecting every heavy atom onto the long axis of the
deposited ligand and correlating an atom's position along that axis in the
deposited pose with its position in the docked one. A correlation near −1
means the molecule lies in the same place along the same line but **end for
end**; near +1 means the same way round; in between means neither.
**Table 9** gives the counts.

**Table 9.** Ranking failures classified as the ligand laid down end for end,
by arm. These are the counts **before** the atom-order check two paragraphs
below, which removes 21 pools and leaves 62 reversals of 152; the per-arm
split is given here because the check removes whole pools from one program
only.

| arm | ranking failures | reversed end for end | share |
|---|---|---|---|
| Glide SP | 41 | 18 | 44% |
| Glide XP | 30 | 10 | 33% |
| Vina | 36 | 10 | 28% |
| RxDock | 66 | 27 | 41% |
| **all four** | **173** | **65** | **38%** |

The 65 span 26 distinct ligand codes and 36 distinct PDB entries, and 45
instances are reversed by at least one arm, so this is not one chemotype
repeating. Neither is it an artefact of molecular symmetry: the RMSDs that
define a ranking failure come from `obrms`, which matches a ligand onto itself
under every automorphism, so a pose counted beyond 2.0 Å is beyond it after the
best symmetry mapping that exists.

**Interpreting the table requires a baseline.** A reversal rate of 38% says
nothing about preference without knowing how often a reversal was available to
be chosen, and **29% of all generated poses are already reversed**. Against
that naive baseline 38% is an enrichment of about 1.3-fold, and no arm
establishes it alone: the exact binomial probabilities at each arm's own pool
rate are p = 0.099 for Glide SP, p = 0.196 for Glide XP, p = 0.227 for Vina
and p = 0.068 for RxDock. Pooling the four over 173 trials returns p = 0.0071,
but the four dock the same complexes — the 173 arm-instances come from only
**110 distinct ones**, 1.6 arms apiece — so the trials are not independent
and the pooled figure overstates the evidence. Resampling those 110 complexes
returns **p = 0.010**; a pool holds at most ten poses and sometimes fewer,
130 of the 173 hold ten and the smallest holds two. Resampling the 44
distinct quadruplexes behind them, the clustering §2.6 applies
elsewhere, gives **p = 0.027**.

**That baseline is still too generous, which settles the question.** Every
pool above contains the correct pose, since every row is a ranking failure; a
correct pose is in the deposited orientation and so counts as *not* reversed,
padding the denominator. Removing one per row raises the pool rate from 29% to
33%, but a pool holds **2.25 correct poses on average**, so removing one still
under-corrects. Discarding *every* correct pose and counting reversals among
the incorrect ones alone raises the pool rate to **34.6%** against an observed
**37.6%**, an enrichment of 1.09-fold, and the quadruplex-clustered p-value to
**0.395**.

**The projection criterion also needs the pose order it assumes.** Correlating
atom *i* of the pose with atom *i* of the reference is meaningful only if the
two orders agree. Checking all 1600 poses finds **21 of the 173 pools, every
one of them smina**, in which at least one pose carries the reference's atoms
in a different order. Those pools are excluded; they hold only **3 of the 65**
reversals, and on the remaining **152 validated rows** the finding is slightly
stronger: 62 reversals, **40.8%**, against an exact pool baseline of
**37.9%**, p = **0.388**.

**Under the strict geometric definition the picture is the same.** Requiring a
reversal to be in place as well as reversed — same tetrad face and centroid
within 3.0 Å — keeps **52 of the 152**, a rate of **34.2%** against the same
baseline, p = **0.720**. That baseline is the looser one, though: it counts
any incorrect pose that is a reversal by correlation, while the observed
statistic also demands the face and the displacement. Scoring the null on
the same two conditions — only those incorrect poses that would themselves
qualify as strict, each pool contributing one draw, as the single top-ranked
pose does — the expected rate is **34.2%** against the observed **34.2%**,
p = **0.541**. The top-ranked pose is a strict reversal almost exactly as
often as a pose drawn at random from the incorrect poses of its own pool.
Neither definition, on either pool, under either baseline, comes near
significance.

**We therefore report no preference.** On the evidence here these functions do
not demonstrably favour the reversed orientation. What the section establishes
is what the mis-ranked pose *is*, not that scoring is drawn to it: a function
indifferent between a pose and its reverse will rank the wrong one about half
the time it holds both, and that is sufficient for everything observed. We
have not shown indifference either — that would need the scores of correct and
reversed poses compared within a pool, which the stored output does not carry
for every arm. What is established is the absence of a detected preference and
the recurrence of the orientation, and the second is the finding.

**What a reversal is, geometrically.** The correlation is invariant to
translation, so a ligand shifted off the site entirely could in principle
satisfy it. Measured four further ways against the deposited pose, using the
same channel axis and tetrad planes as §3.7 and §3.9, the 65 are not displaced
poses. The centroid moves a **median of 1.68 Å** (90th percentile 3.26, maximum 4.85); the
component of that along the channel axis is a **median of 0.31 Å** (90th
percentile 1.49), so the pose stays in the plane it started in; the two
ligands' least-squares planes differ by a **median of 6.3°**; and **63 of the
65 sit on the same tetrad face** as the deposited ligand. Requiring a
reversal to be *in place* — centroid within 3.0 Å, about one stacking rise,
and on the same face — keeps **53 of the 65**, and relaxing that bound to
4.0 Å keeps 62. The result is insensitive to the −0.8 correlation threshold:
−0.9 gives 59 reversals and −0.7 gives 68, against 65 at −0.8.

What this changes is the shape of the problem rather than its size. In a
reversed pose the ligand is on the correct face, in the correct plane, making
contact of the correct kind, and only its direction is wrong. The exemplar
in
Figure 7A, `7X8O_KPT_X101`, is unflagged and carries no metal: Glide SP
generated the deposited pose to 0.45 Å and ranked a reversal of it first at
8.00 Å, the two differing by 0.29 Å along the channel axis and 1.60 Å in
centroid, and all ten of its poses lie on the same tetrad face as the deposited
ligand. A deficiency of that shape is narrower than "the function is
inaccurate", and it is the kind a term sensitive to direction within the
stacking plane could be expected to reach.

<!--FIG 7-->

The test covers the four arms whose top-ranked pose could be read from their
own output format rather than all eleven; that limit is stated in §5.

### 3.9 What fold the quadruplex adopts, and whether it predicts difficulty

§3.6 says difficulty follows the quadruplex. The obvious next question is *what*
about the quadruplex, and the first candidate is its fold. The set recorded
sequences, not folds: 43 of the 123 entries name a topology in their title and
the rest name none, which is enough to say all three classes are present and
nothing more.

**Topology is now derived from coordinates.** A quadruplex's class is defined
by the relative directions of its four G-tracts — all four the same way is
parallel, two up and two down antiparallel, three against one hybrid — and
that is measurable once the tetrads are located. Using the same channel axis
and tetrad planes §3.7 uses, the guanines whose O6 lies in a resolved plane are
grouped into tracts by chain and consecutive residue, and each tract's
direction is the sign of its rise along the axis. A fold is reported only when
all four tracts are complete, equal in length to the number of resolved
planes, and each rises at least 2.0 Å; anything else is **unresolved** and is
excluded rather than guessed.

**The classifier agrees with every deposited title that states a class.** Of
the 82 entries behind the instances all five programs answered, 67 classify
and 15 do not. Twenty-two of the 67 state a class in their PDB title, and
**22 of 22 agree** — including the (3+1) and hybrid-2 entries, the
anti-parallel *Oxytricha nova* series and the parallel human-telomeric crystal
forms. The two guards above were added because one entry, `6KXZ`, titled
parallel, came out antiparallel on an axis fixed by only two ions with one
tetrad plane unresolved; it is now unresolved, which is the right answer for a
structure that will not support the measurement.

**Table 10** gives the annotation and the difficulty of each class.

**Table 10.** Fold, annotated from coordinates. The rows cover the 82 entries
(136 instances) for which a receptor structure carried enough resolved tetrad
geometry to attempt the annotation; the remaining 22 of the 104 entries behind
the 167 instances all five representative configurations answered have no row, because
the channel axis or the tetrad planes could not be established at all.
Difficulty is the number of those five recovering a correct pose.

| fold | entries | instances | mean tetrads | mean difficulty |
|---|---:|---:|---:|---:|
| parallel | 38 | 69 | 3.1 | **1.80** / 5 |
| hybrid | 11 | 12 | 3.2 | **3.17** / 5 |
| antiparallel | 18 | 23 | 3.2 | 2.52 / 5 |
| unresolved | 15 | 32 | 3.7 | 2.03 / 5 |

**The apparent effect does not survive the right clustering, and we report it
as not established.** Parallel structures look much the hardest and hybrids
much the easiest — a spread of 1.37 programs out of five between the class
means. Permuting the class labels across instances gives p = 0.023, and that
number is wrong: every instance of one quadruplex sequence shares a fold by
construction, so permuting instances counts a shared fold as independent
evidence. Permuting the labels across the **31 distinct quadruplexes**
instead gives **p = 0.134**. With three classes over 31 sequences, and 38 of
the 67 classified entries parallel, this set cannot separate fold from the
other things that travel with it — the parallel class is dominated by
human-telomeric and *MYC* crystal forms and carries their ligand chemotypes
with it. The annotation is released so that a larger set can answer the
question; we do not answer it here.

**Four sequences resolve to different topology classes across depositions.** `TAGGGTTAGGGTTAGGG`
`TTAGGG` (human telomeric) appears as both parallel and unresolved across
entries, and three others likewise. That is direct evidence for the caveat
§5 has carried since §2.6 was written — sequence is a proxy for fold, not the
same thing — and it cuts both ways here: clustering on it is the
conservative choice, and it is also imperfect. Note what the evidence is and
is not. In each of the four, one deposition classifies and another does not,
so what is shown is that the annotation is not constant across depositions of
a sequence — not that two *resolved* folds were observed. Genuine
polymorphism would need both depositions classified and classified
differently, which no sequence here provides.

### 3.10 Robustness

Every headline figure was re-examined against the choices it rests on, and
none of them moves it. Excluding the four instances outside the benchmark
shifts no figure by more than 1.2 points. Two alternative receptor and ligand
preparations shift nothing by more than 2.0 points. Glide, RxDock and DOCK 6
reproduce exactly, and the Vina family does not — 73 of 800 rows move between
identical re-runs, which is why the smina figures carry replicate ranges
rather than single values. Judging every instance at a uniform 2.0 Å instead of
its own cutoff moves no top-1 rate by more than 0.5 points and no best-of-10
rate by more than 1.0. Raising or lowering that uniform threshold across 1.0
to 3.0 Å moves the rates a great deal — Glide SP's top-1 runs from 10.1% to
30.3% — and RxDock overtakes it at the loose end; what survives the sweep is
the ranking gap, present at every threshold and widening with it (Table S1).
Resampling whole quadruplexes rather than instances widens every interval but
changes no conclusion. The headline difference holds under every denominator:
each arm's own answered instances give 12.0 points (1.5 to 18.6), the 164
instances every arm answered give **12.8** (**0.5 to 19.7**), and counting an
unanswered instance as a failure over all 206 gives **11.2** (**2.0 to
17.3**). The middle one is the least favourable and still excludes zero. Recovery differs by experimental method, by up to
twenty points for some arms, which §4 treats as an association and not a
cause. The full treatment, with all three tables, is §S2.

### 3.11 Whether the discarded accuracy is recoverable: an exploratory re-ranking

§3.2 finds more accuracy lost to final ranking than to any available change of
program, and §3.8 identifies what one recurrent mis-ranked pose is. This
section asks the follow-up those two invite — whether anything a program
already computes would rank its own poses better than the score it ranks by —
and reports the answer as exploratory throughout. The gain below does not
survive correction across the arms tested, and two mechanisms proposed for it
were tested and did not hold.

Every program writes quantities alongside each pose, and the Terms column
below counts those that vary between poses of the same instance and are
quantities the program computed about the pose rather than bookkeeping: a
pose's rank and its internal conformer index are both stored and neither is
a scoring term. For each arm we asked whether any of them separates correct from
incorrect poses *within a pool* — the ten poses of a single instance — and
then re-ranked by whichever separates best. Choosing the term and measuring
the benefit on the same data would inflate the benefit, so the term is chosen
inside a leave-one-cluster-out fold, on the training clusters alone, and
applied to a held-out quadruplex those folds never saw. An arm storing one
per-pose quantity has nothing to choose between and returns zero by
construction; such arms are listed but are not tests of anything. The two
DOCK 6 arms rescore poses rather than generating their own and have no pools
here at all.

| Arm | Instances | Clusters | Terms | Top-1 as ranked | Re-ranked | Gain | 95% CI | p |
|---|---|---|---|---|---|---|---|---|
| Glide SP | 178 | 52 | 14 | 20.8% | 19.1% | −1.7 | −5.3 to +0.0 | 1.000 |
| Glide SP, `NUCLEIC_ACID_MODE` | 178 | 52 | 14 | 20.2% | 19.1% | −1.1 | −5.2 to +2.6 | 0.771 |
| **Glide XP** | **184** | **52** | **11** | **16.8%** | **21.7%** | **+4.9** | **+0.6 to +9.8** | **0.066** |
| Glide XP, `NUCLEIC_ACID_MODE` | 184 | 52 | 11 | 19.0% | 17.4% | −1.6 | −5.9 to +2.4 | 0.613 |
| RxDock | 206 | 62 | 16 | 15.5% | 17.5% | +1.9 | −3.7 to +7.3 | 0.603 |
| Vina | 200 | 61 | 1 | 11.5% | 11.5% | +0.0 | — | — |
| Vinardo | 200 | 61 | 1 | 14.0% | 14.0% | +0.0 | — | — |
| Vina, tight box | 200 | 61 | 1 | 9.0% | 9.0% | +0.0 | — | — |
| Vinardo, tight box | 200 | 61 | 1 | 10.0% | 10.0% | +0.0 | — | — |

One arm behaves differently from the others. Glide XP's top-1 recovery rises
from 16.8% to 21.7%, a gain of **4.9** points (**0.6 to 9.8**), and all 52 of
its folds independently selected the same quantity — `r_i_glide_energy`, the
interaction energy XP computes on the way to its score. Nothing comparable
appears elsewhere: Glide SP's folds choose SP's own docking score in 51 of 52
and re-ranking costs 1.7 points, and RxDock gains 1.9 points on an interval
that crosses zero. Five arms admit a choice of term, and Holm correction
across those five puts XP's p at **0.331**. On that evidence the gain is a
direction, not a result.

What rests on less is the behaviour of XP's own score. Within a pool,
`r_i_docking_score` separates correct from incorrect poses at an AUC of
**0.496** (**0.405 to 0.594**) — chance, and the only term in this analysis
specified before any data were seen, because it is the term Glide ranks by.
The interaction energy reaches **0.656** (**0.568 to 0.756**) and its van der
Waals component **0.625** (**0.544 to 0.720**), while the Coulomb component
does not clear chance at **0.557** (**0.446 to 0.670**). On this benchmark
XP's composite score carries less pose-discrimination signal than a component
it is assembled from. That statement needs no multiplicity allowance: it is
one pre-specified term against one interval.

The gain is stable where it can be checked and weak where it is tested.
Dropping any single quadruplex cluster and recomputing leaves it between
**+3.8** and **+5.7** points, never at or below zero in 52 drops; 16 of 52
clusters change at all, 12 gaining and 4 losing. On the 139 instances shared
by the common universe and the chemical subset the direction and size persist
at **+5.0** points (**−0.8 to +11.8**, p = 0.169) with the same term chosen
in all 43 folds, the interval widening as the set shrinks. The gain also
shrinks as more poses are allowed — 4.9 points at top-1, 3.2 at top-3 and 1.1
at top-5 against a best-of-10 ceiling of 33.7% — which is what a ranking
effect looks like and not a sampling one: re-ordering a pool cannot add a
pose to it.

Two explanations were tested and neither survived. The first was that the
benefit is burial, the interaction energy standing in for how much of the
ligand is buried against the nucleic acid. Counting heavy-atom contacts
within 4 Å of a ligand-free receptor gives an AUC of **0.589** and a gain of
**+2.7** points (**−1.1 to +6.2**, p = 0.277) — poorer than the energy term
it would be proxying, so the energy is carrying something a contact count
does not. The second was that the errors the rule makes are reversals of the
kind §3.8 describes, concentrated in ligands whose shape makes a reversal
hard to distinguish. Three of the four losing clusters lose to a reversal,
and conspicuously: in each, the pose Glide had ranked first lay within
**1.27** Å of the deposited one, and the pose that displaced it lay
**5.66 to 7.98** Å away at a projection correlation no higher than
**−0.87**. But
against each instance's own pool reversal rate, and resampling clusters,
neither group is enriched for them (5 of 16 rescued, p = 0.648; 3 of 7
broken, p = 0.444), and a pseudo-two-fold symmetry measure on the ligands
shows no association in either direction with the term's ability to reject a
reversal (ρ = **−0.055**, **−0.526 to +0.405**, 25 pools). We report those as
failed explanations rather than omitting them, since the next person to look
at this would otherwise test them again. §S7.2 gives every term with its interval, §S7.4 the withdrawn
contact result, §S7.5 both failed mechanisms and §S7.6 how to
reproduce the section.

## 4. Discussion

### The 2021 conclusion is confirmed in its stronger half

The central result is a confirmation, and a bounded one. Dickerhoff et al.
inferred from eight complexes that quadruplex docking is limited by scoring
rather than sampling. On 206 instances across eleven settings, the scoring
half holds in the precise sense of §3.2: the loss at final ranking exceeds
what any available change of program would recover. The sampling half does
not, and we do not claim it — §3.3's near-third of the benchmark for which no
program retains a correct pose is a failure of retained-pose recovery, which
this design cannot attribute to search alone, since every program also scores
during the search; DOCK 6 is retained-pose-limited rather than ranking-limited. The defensible statement is comparative, and it is the one in our
title. The confirmation is worth as much as a novel claim would have been,
because the original inference rested on a contrast between two small counts
that could not be distinguished from chance, and because a conclusion the
field has cited for five years ought at some point to be tested.

What the larger set changes is that the claim becomes a number: **between 32%
and 58% of the correct poses a program generates are then ranked first**. That
is more useful than the direction of the effect, because it is a ceiling. Any
rescoring method applied to an existing pose set is bounded above by the
best-of-10 rate — 44.4% for Glide SP, 48.1% for RxDock — because it can only
reorder poses the search already produced, and no reordering reaches a pose
that was never generated. It also
locates the achievable gain: roughly doubling top-1 accuracy requires no new
sampling at all, only a function that correctly orders ten poses the program
has already produced.

### The obvious remedy was tested, and it did not work

If the binding step is ranking rather than search, rescoring an unchanged pose
set with better physics is the intervention the analysis points to, and the
2021 study supplied the best existing evidence that it works: GB/SA rescoring
raised DOCK 6's top-1 rate from 37.5% to 50% on their eight complexes. At this
scale no improvement in recovery was detected. Rescoring DOCK 6's grid poses under the Hawkins
GB/SA model moved top-1 hits from 34 to 33 of 196; 51 poses moved closer to
the reference and 64 further, the mean change in top-1 RMSD was +0.170 Å, and
on the 115 pairs that moved an exact binomial test gives p = 0.263. On this
set, at this size, GB/SA rescoring has no detectable effect on pose recovery.

Two things keep this from being a flat contradiction. First, 37.5% to 50% on
eight complexes is a change of one complex, which no test can separate from
chance; there may never have been an effect to reproduce. Second, and more
substantive, their GB/SA *drove the search* while ours rescores a pose set the
grid score produced. These are not the same experiment. We attempted the
search version and it is not practical here: a single instance ran for 8208 s
and terminated without producing a pose. The honest statement is therefore
narrower than "GB/SA does not help" — it is that **GB/SA applied as a rescore,
the cheap and widely available form of the intervention, does not help**, and
that the expensive form could not be run on a set this size. The negative
result is the more useful contribution, because the rescore is what a reader
would actually do, and it sharpens the ceiling above: the ranking deficit is
real and large, and it is not closed by the first physics one reaches for.

### Why the ranking is mostly not a ranking

Eleven settings produce eleven numbers and eight cannot be told apart from the
leader at top-1. We state this explicitly because the literature does not:
papers report the program they used and its success rate, and a reader infers
that the choice mattered. For top-1 pose recovery on this benchmark, that
inference is not supported. Two settings that *are* distinguishable matter for
opposite reasons — Glide XP is significantly worse than Glide SP at
best-of-10 despite being the more expensive and nominally more accurate mode,
and `NUCLEIC_ACID_MODE`, the only setting here designed for this target class,
changes nothing.

Where our per-program rates overlap the 2021 study they agree within what
eight complexes can resolve: their Glide SP top-1 was 12.5% against our 20.8%,
their RxDock 25% against our 15.5%, their Vina 12.5% against our 11.5%, and at
n = 8 one complex is 12.5 points. Theirs are at 2.5 Å and ours at 2.0 Å, so
ours is the stricter measurement; Figure 2 gives our rates at their threshold.
What does not survive the larger set is the *ranking*: DOCK 6, the best
performer there, had 37.5% top-1 against our 18.1% and lands mid-table here,
separable from both leaders at best-of-10 (§3.1). The reversal is not mysterious. DOCK 6 is among the better
rankers in this study, converting more of what it finds than Glide SP does;
what it does less well is find. A set of eight complexes of one quadruplex
cannot distinguish a program that ranks well from one that searches well,
because at that size almost everything found is also ranked.

What the mis-ranked pose turns out to *be* narrows the problem further. §3.8
finds that 40.8% of validated ranking failures are the deposited pose reversed end for
end — the ligand on the correct face, in the correct plane, pointing the wrong
way — and measures that rather than inferring it. Against a baseline that
excludes the correct pose, the functions show **no established preference**
for the reversed orientation, which is the right way round for the argument:
this is not a function being misled toward the wrong orientation. A function
that did not register the difference would lose about half the pairs it is
offered, which is sufficient for everything seen here. §3.11 now measures
that for one arm rather than inferring it: within a pool, Glide XP's docking
score puts a correct pose ahead of an incorrect one on **49.6%** of the pairs
it is offered (**40.5 to 59.4**), which is indifference and not
misdirection, while the interaction energy that same score is built from
manages **65.6%**. Against the best reversed rival in particular the correct
pose leads by a median of **0.75** kcal/mol where the pool spans **5.4**, and
the best non-reversed rival sits closer still at **0.30**, so the
indifference is general rather than peculiar to the reversed orientation (14
pools, p = 0.542). For the arms whose files store no comparable component
it remains a hypothesis that fits rather than a result. That is a more
tractable deficiency than general inaccuracy. A ligand stacked on a terminal
tetrad presents a similar face either way round, and what separates the two
orientations is where its substituents fall against the grooves and loops —
directional information a function built for a buried protein pocket has
little reason to weight heavily. It also means some of the accuracy §3.2 shows
being discarded is recoverable without any improvement in sampling, because
the correct pose is already in the pool and only the choice between it and its
reverse is being made badly. §3.11 puts an exploratory figure on how much:
re-ranking XP's pools by that interaction energy recovers **4.9** of the 16.9
points between its top-1 rate and its own best-of-10 ceiling, about a third
of them. That figure is a direction and not an established quantity — it
does not survive correction across the five arms where a term could be
chosen — and we would not have a reader treat the energy term as a better
scoring function on the strength of it. What it does establish is that the
deficit §3.2 measures is partly a ranking deficit that the programs'
own stored quantities already see.

### The difficulty belongs to the complexes

Sixty-four of 206 instances are solved by none of the five representative
configurations even at best-of-10. Whatever is wrong is not a property of any one
program's search or function, since four independently developed searches and
five independently calibrated functions fail on the same near-third of the
set. Adding DOCK 6 to the four-program comparison rescued 7 of the 71 that had
defeated all four — a real contribution, and a small one against what is left.
Dickerhoff et al. anticipated this in observing that their scoring functions
"were never trained against G4 DNA systems", and predicted that "the challenge
could be greater with more complex non-parallel G4 structures".

We would put it more strongly: a benchmark whose hard cases are shared across
programs is measuring the target class, and is therefore reusable in a way a
program comparison is not. The 64 are released as a defined hard set and listed in §S4. §3.5
gives a partial account of what makes them hard — metal-containing ligands,
absent channel cations and ambiguous references are costly — but that is an
association measured on pre-specified flags, not a mechanism, and the decision
to look along those flags was taken after the headline was known.

§3.6 says something sharper, and it is the result we would most like to see
tested elsewhere: difficulty follows the quadruplex more closely than the
ligand, and the asymmetry holds as a tested difference rather than as two
separate verdicts. §3.7 keeps that from becoming a claim about ligands in
general — size and flexibility do predict difficulty on their own, so the
ligand is not irrelevant; what the paired design shows is that knowing *which*
ligand you hold tells you less than knowing which quadruplex you are docking
into.

**It does not license a spending priority between the two, and we draw
none.** A permutation test on pairwise agreement establishes an association
and estimates no variance at all; where the variance *is* estimated (§3.6)
the receptor component exceeds the ligand component by a factor of about
1.77 — 1.38 under a coarser and equally defensible clustering unit (§S6)
— both together account for about a third of the total, and a marginal view
of the same data makes the two indistinguishable. The asymmetry is real
as an association and too small, too uncertain and too confounded to tell
anyone where to spend effort. What follows from it is narrower: a benchmark
built from one quadruplex cannot see this effect at all, and anything aiming
to predict which complexes dock well has to represent the receptor as well as
the ligand.

We state §3.6 as a result about this benchmark and not a law: the 167
instances all five programs answered span 50 quadruplexes and 70 ligands, which
is enough to separate the two effects here and not enough to say how either
behaves outside the PDB's sampling of quadruplex folds. §3.9 is a first
attempt at the obvious next question, which property of the quadruplex
carries the effect, and this set cannot answer it; §S2 finds the same
confounding for experimental method, where every arm but Glide recovers NMR
references far better than X-ray ones.

### What the disagreement between programs means

The five programs' top poses are collectively right about twice as often as
the best one alone (44.3% against 22.2%). Information that would nearly double
accuracy is present and distributed across programs, and we find no way to use
it: a 3-of-5 majority performs at 13.2%, far worse than Glide SP by itself,
because agreement between programs is not evidence of correctness here. They
agree chiefly when they are all wrong, which is what one expects if they share
a systematic bias inherited from a common training domain. The union figure is
an oracle and we report it as such — it sizes the prize rather than claiming
it — and it is the strongest available argument that the limitation belongs to
the scoring functions as a class rather than to any one of them.

### What the reproducibility result means for the existing literature

Glide, RxDock and DOCK 6 return bit-identical results on re-running. The Vina
family does not: one instance in eleven gives an unstable answer across three
passes with a fixed seed on one core. Aggregate rates move by at most one
point, so published *rates* are safe, but a published *pose* for a single
complex from a single Vina run is not a stable observation. A large part of
the quadruplex docking literature consists of exactly that — one Vina run
against one target, with the resulting pose interpreted structurally — and
those interpretations should be read as one draw from a distribution. This is
a methodological point rather than an accusation, and the remedy is cheap:
report replicate runs.

### How this should change practice

1. **Report best-of-N as well as top-1.** They measure different components
   and the gap between them is the actionable quantity. A paper reporting only
   top-1 cannot distinguish a search failure from a ranking failure.
2. **Do not treat a top-1 pose as a structural result.** At the best setting's
   accuracy the prior against any individual docked quadruplex pose being
   correct is roughly four to one.
3. **Re-run stochastic docking and report the spread.** One in eleven
   complexes will not give the same answer twice.
4. **Do not pay for nucleic-acid mode or for Glide XP over SP.** Neither
   showed a detectable benefit here, and XP was significantly worse at
   best-of-10; this bounds the benefit rather than excluding it.
5. **Work on final ranking.** The search is already finding the answer about
   twice as often as the function recognises it, and §3.2 puts that gap at
   12.0 points above the whole spread between programs, with a 95% interval
   from 1.5 to 18.6.
6. **Say which references you measured on.** Recovery against NMR and X-ray
   references differs by up to twenty points for the same program (§S2), so
   a rate quoted without the composition of its reference set is not
   comparable with anyone else's.

### What the benchmark gives someone building a method

The practice points above are addressed to people running docking. The set
was assembled so that it could also be used by people improving it, and that
use is worth stating rather than leaving to be inferred.

**A target set and a test set, already separated.** The 64 instances no
representative configuration recovers (§3.3, listed in §S4) are a test set for
any method claiming to do better; they are not a random sample of difficulty
but the residue that defeats four engines. Separately, the instances where an
arm retained a correct pose and ranked a wrong one first are a training set
for reranking specifically, because in each the correct answer demonstrably
was in the pose list — 42 of them for Glide SP alone. The two sets answer
different questions and should not be pooled.

**A ceiling, before any work is done.** The best-of-10 rates above bound any
reranking method on these inputs, so a reranker reaching 40% here is near the
attainable limit rather than underperforming — a distinction top-1 rates alone
do not provide. The 12.0-point figure of §3.2 is not that ceiling: it is the
margin by which perfect reordering beats the whole spread between programs, and
it describes an oracle rather than a demonstrated improvement.

**A failure mode specific enough to target.** 62 of 152 validated ranking
failures (40.8%) are the deposited pose end for end, most of them on the
correct tetrad face and within 3.0 Å of its centroid (§3.8). This is narrower
than "the scoring function is inaccurate" and suggests a specific intervention
— a term sensitive to direction within the stacking plane — which §3.8's own
negative result does not test and does not license us to claim will work.
`flips.tsv` carries the per-pose geometry needed to build labels for it.

**Inputs that make a new arm comparable.** The prepared receptors and ligands
are hash-frozen (§2.2), so a twelfth configuration can be run against the same
files and compared without re-preparing anything. Two cautions transfer with
them. Denominators are not interchangeable: Table 4 gives every arm on its own
answered instances, on all 206 with an unanswered instance counted as a
failure, and on the 164 every arm answered, and a program that declines the
awkward cases will flatter itself on the first. And 206 instances are not 206
independent observations — they come from 62 quadruplexes, and an uncorrected
test over all 206 returns a p-value that is too small (§2.6).

**Two defects worth checking against one's own results.** The
`sphere_selector` parse fault silently truncated the binding site on ten of
126 receptors, and the GB/SA path had never produced a pose on any instance
(§2.5, §S1). Neither announced itself. Anyone holding DOCK 6 results on
nucleic acids has reason to re-run them with the patch, which is in the
repository.

### What this work does not show

Nothing here concerns affinity prediction or virtual screening enrichment:
pose recovery and ranking a library are different tasks, and a program may be
good at one and poor at the other. Nothing here tests machine-learned docking
or any program version released after those tested. The benchmark is
self-docking, which is the easier problem; cross-docking was not tested here,
so how much lower it runs on this set is unknown. And a correct RMSD is not a correct binding model: physical
plausibility was not tested in the manner of PoseBusters (Buttenschoen et al.,
2024), so a pose counted as recovered here may still be chemically
unreasonable in ways RMSD does not see. §5 sets out these boundaries in full.

## 5. Limitations

**What the benchmark measures.** Every ligand is docked into its own cognate
structure, which is the easier problem; cross-docking would be lower, and
nothing here estimates by how much. Pose recovery is not affinity, so no rate
here speaks to virtual screening. Receptors are dry, which for water-mediated
groove binders is a simplification with consequences rather than a formality.
Everything ran on one machine with one build of each program.

**What the set does not contain.** Four instances are excluded, three whose
receptor loses site atoms and one with no channel cation where the fold
requires one (§2.1); three entries fail an automated preparation check for
atom loss, and that is reported rather than repaired (§2.2). Six instances
cannot be typed by AutoDock,
which has no Sr, Ba or Tl, so the Vina-family arms are blind to them; the
failure is in the *receptor*, and the six dock normally once the cation is
deleted — a diagnosis rather than a remedy, since that ion is what the fold is
built around. Two covalent complexes were docked non-covalently, and fourteen
instances carrying no channel cation are kept but reported apart. The 206 are
what the PDB holds rather than a designed sample, and the fold classes fall
very unevenly within them.

**What the measurements cannot separate.** Every program uses its scoring
function inside the search as well as after it, so a correct pose may have
been built and discarded on score before it reached us. §3.2 therefore
measures the loss at the *final ranking of retained poses*, and its "never
retained" column is not a clean measure of search failure. Reading one search
at four pose counts bounds the confusion for the two smina arms: the column
falls by 21.0 and 12.5 points between ten retained poses and a hundred, and
still ends as the largest component. That bound does not transfer to the other
nine arms, whose retained-pose counts we did not vary. The paper accordingly
reserves *sampling* and *scoring* for mechanisms and uses *retained-pose
recovery* and *final ranking* for what it measures.

Three narrower confusions sit alongside it. The five programs run on four
engines — Vina and Vinardo share smina's search — so a pose both retain is one
search finding it, which makes §3.3's hard set marginally pessimistic and
§3.4's ceiling marginally optimistic. The DOCK 6 GB/SA arm rescores rather
than searches, whereas the 2021 evaluation drove the *search* with solvation,
so our null does not contradict their positive result. And physical validity
is only partly checked, on a narrower population than it may appear: §S2
screens the top-ranked pose of each of the 173 ranking failures — poses that
by definition were *not* recovered — and §3.2 its 67 deep poses, and none
falls below 2.0 Å. No screen was run over the recovered poses themselves, so
nothing here establishes their physical validity; internal geometry and
stereochemistry were not tested in the manner of PoseBusters (Buttenschoen et
al., 2024) for any pose, and the rates remain upper bounds. The metal-bond rule of §2.4
can only lower an RMSD, so every figure it touches errs in our favour.

**What the statistics support.** Pairwise comparisons are uncorrected except
where a Holm-adjusted value is given beside them (§2.6). The
receptor-versus-ligand result of §3.6 is observational and unbalanced — 269
same-quadruplex against 218 same-ligand pairs, from whatever the PDB holds —
so the ligand-side null is a null from 218 pairs and not evidence of no
effect. Two entries count as one quadruplex when their chain sequences and
stoichiometries match, a proxy for the fold that §3.9 shows is
imperfect: four sequences resolve to different topology classes across
depositions, which shows the annotation is not constant rather than that two
folds were observed. §S6 reports every
clustered result under the coarser unit that ignores stoichiometry as well. Clustering inherits that imprecision both
ways, pooling one sequence across two topologies while treating two sequences
sharing a topology as independent, which leaves the clustered intervals
narrower than a fold-level analysis would.

§3.7's descriptors are correlational. Size and flexibility are measured on the
deposited ligand and could stand for something unmeasured, such as the kind of
quadruplex that binds large flexible ligands; the rotatable-bond count is a
property of the molecule while planarity is a property of the bound pose.
Binding mode is worse placed still, barely varying within a quadruplex, so it
cannot be separated from §3.6's receptor effect on any set built this way and
its p-value of 0.410 reflects that confound rather than an absence of effect.
The analysis runs on the 136 of 167 instances whose tetrad stack the script
will commit to, and a structure that resolves poorly is plausibly an unusual
one, so those correlations are properties of the 136. Fold is annotated in
§3.9 but the set cannot test it: the 1.37-program spread between classes does
not survive clustering (p = 0.13), and with three classes over 31 sequences
and 38 of 67 classified entries parallel — that class dominated by human
telomeric and *MYC* crystal forms — fold is confounded with crystal form and
chemotype. PDB titles name a topology for only 43 of 123 entries, which is why
the annotation came from coordinates; the 15 that still do not resolve average
more tetrad layers than the rest, so they are not a random fifteen.
Molecularity, tetrad count and channel cation are recorded in `topology.tsv`
but not analysed, and glycosidic angles are not computed.

**The reversal analysis of §3.8** covers the four arms whose top-ranked pose
could be read from their own output, so the reversal rate is a property of
those four, and its intermediate correlation band is a heterogeneous remainder
rather than a third class, holding 20 of Vina's 36 failures. The threshold is
not load-bearing (−0.9, −0.8 and −0.7 give 59, 65 and 68 reversals) and atom
correspondence is validated across all 1600 poses, at the cost of the 21 smina
pools that failed it. What remains unestablished is indifference itself: no
preference for the reversed orientation was detected, but equal scoring of a
pose and its reverse was not demonstrated, which needs within-pool score
comparisons the stored output does not carry for every arm.

**The references themselves are not certain.** The set mixes 110 X-ray and 96
NMR structures and scores against one model. §2.4 raises the cutoff for the 11
instances whose NMR ensemble moves further than 2.0 Å across its own models,
and §S2 reports recovery separately by method, where the difference reaches
twenty points for some arms and is confounded with everything else that
travels with deposition method. Crystallographic resolution (median 2.10 Å),
ligand occupancy and alternative conformations are recorded but not analysed.
For the reversal analysis in particular, an orientation scored here as wrong
may in some cases be compatible with the experimental restraints.

---

**What the re-ranking result is and is not.** §3.11 is exploratory from end to
end. Its gain does not survive Holm correction across the five arms where a
term could be chosen, 16 of 52 clusters change at all under it, and it was
found by examining the stored per-pose fields of nine arms rather than by
testing a prediction made in advance. Two mechanisms for it were tested and
neither held, so this paper offers no account of why an interaction energy
discriminates where the score built from it does not. Nothing here licenses
substituting a component for a docking score in practice. What it does
support is the narrower habit of checking, on a new target class, whether a
program's composite score is the best of the quantities that program already
computes — and of measuring that within each pool rather than across them.

## 6. References

Allen, W. J., Balius, T. E., Mukherjee, S., Brozell, S. R., Moustakas, D. T.,
Lang, P. T., Case, D. A., Kuntz, I. D., & Rizzo, R. C. (2015). DOCK 6: Impact
of new features and current docking performance. *Journal of Computational
Chemistry*, *36*(15), 1132–1156. https://doi.org/10.1002/jcc.23905

Berman, H. M., Westbrook, J., Feng, Z., Gilliland, G., Bhat, T. N., Weissig,
H., Shindyalov, I. N., & Bourne, P. E. (2000). The Protein Data Bank.
*Nucleic Acids Research*, *28*(1), 235–242.
https://doi.org/10.1093/nar/28.1.235

Buttenschoen, M., Morris, G. M., & Deane, C. M. (2024). PoseBusters: AI-based
docking methods fail to generate physically valid poses or generalise to
novel sequences. *Chemical Science*, *15*(9), 3130–3139.
https://doi.org/10.1039/D3SC04185A

Chhabra, S., Xie, J., & Frank, A. T. (2020). RNAPosers: Machine learning
classifiers for ribonucleic acid–ligand poses. *The Journal of Physical
Chemistry B*, *124*(22), 4436–4445. https://doi.org/10.1021/acs.jpcb.0c02322

Dickerhoff, J., Warnecke, K. R., Wang, K., Deng, N., & Yang, D. (2021).
Evaluating molecular docking software for small molecule binding to
G-quadruplex DNA. *International Journal of Molecular Sciences*, *22*(19),
10801. https://doi.org/10.3390/ijms221910801

Friesner, R. A., Banks, J. L., Murphy, R. B., Halgren, T. A., Klicic, J. J.,
Mainz, D. T., Repasky, M. P., Knoll, E. H., Shelley, M., Perry, J. K., Shaw,
D. E., Francis, P., & Shenkin, P. S. (2004). Glide: A new approach for rapid,
accurate docking and scoring. 1. Method and assessment of docking accuracy.
*Journal of Medicinal Chemistry*, *47*(7), 1739–1749.
https://doi.org/10.1021/jm0306430

Friesner, R. A., Murphy, R. B., Repasky, M. P., Frye, L. L., Greenwood, J. R.,
Halgren, T. A., Sanschagrin, P. C., & Mainz, D. T. (2006). Extra precision
Glide: Docking and scoring incorporating a model of hydrophobic enclosure for
protein–ligand complexes. *Journal of Medicinal Chemistry*, *49*(21),
6177–6196. https://doi.org/10.1021/jm051256o

Hawkins, G. D., Cramer, C. J., & Truhlar, D. G. (1996). Parametrized models of
aqueous free energies of solvation based on pairwise descreening of solute
atomic charges from a dielectric medium. *The Journal of Physical Chemistry*,
*100*(51), 19824–19839. https://doi.org/10.1021/jp961710n

Koes, D. R., Baumgartner, M. P., & Camacho, C. J. (2013). Lessons learned in
empirical scoring with smina from the CSAR 2011 benchmarking exercise.
*Journal of Chemical Information and Modeling*, *53*(8), 1893–1904.
https://doi.org/10.1021/ci300604z

Mortier, W. J., Ghosh, S. K., & Shankar, S. (1986).
Electronegativity-equalization method for the calculation of atomic charges in
molecules. *Journal of the American Chemical Society*, *108*(15), 4315–4320.
https://doi.org/10.1021/ja00275a013

O'Boyle, N. M., Banck, M., James, C. A., Morley, C., Vandermeersch, T., &
Hutchison, G. R. (2011). Open Babel: An open chemical toolbox. *Journal of
Cheminformatics*, *3*, 33. https://doi.org/10.1186/1758-2946-3-33

Quiroga, R., & Villarreal, M. A. (2016). Vinardo: A scoring function based on
AutoDock Vina improves scoring, docking, and virtual screening. *PLOS ONE*,
*11*(5), e0155183. https://doi.org/10.1371/journal.pone.0155183

Ruiz-Carmona, S., Alvarez-Garcia, D., Foloppe, N., Garmendia-Doval, A. B.,
Juhos, S., Schmidtke, P., Barril, X., Hubbard, R. E., & Morley, S. D. (2014).
rDock: A fast, versatile and open source program for docking ligands to
proteins and nucleic acids. *PLoS Computational Biology*, *10*(4), e1003571.
https://doi.org/10.1371/journal.pcbi.1003571

Siddiqui-Jain, A., Grand, C. L., Bearss, D. J., & Hurley, L. H. (2002). Direct
evidence for a G-quadruplex in a promoter region and its targeting with a
small molecule to repress c-MYC transcription. *Proceedings of the National
Academy of Sciences*, *99*(18), 11593–11598.
https://doi.org/10.1073/pnas.182256799

Stefaniak, F., & Bujnicki, J. M. (2021). AnnapuRNA: A scoring function for
predicting RNA-small molecule binding poses. *PLOS Computational Biology*,
*17*(2), e1008309. https://doi.org/10.1371/journal.pcbi.1008309

Sun, D., Thompson, B., Cathers, B. E., Salazar, M., Kerwin, S. M., Trent,
J. O., Jenkins, T. C., Neidle, S., & Hurley, L. H. (1997). Inhibition of human
telomerase by a G-quadruplex-interactive compound. *Journal of Medicinal
Chemistry*, *40*(14), 2113–2116. https://doi.org/10.1021/jm970199z

Tan, C. W., Kwoh, C. K., & Mu, Y. (2024). RmsdXNA: RMSD prediction of nucleic
acid-ligand docking poses using machine-learning method. *Briefings in
Bioinformatics*, *25*(3), bbae166. https://doi.org/10.1093/bib/bbae166

Trott, O., & Olson, A. J. (2010). AutoDock Vina: Improving the speed and
accuracy of docking with a new scoring function, efficient optimization, and
multithreading. *Journal of Computational Chemistry*, *31*(2), 455–461.
https://doi.org/10.1002/jcc.21334

Varshney, D., Spiegel, J., Zyner, K., Tannahill, D., & Balasubramanian, S.
(2020). The regulation and functions of DNA and RNA G-quadruplexes. *Nature
Reviews Molecular Cell Biology*, *21*(8), 459–474.
https://doi.org/10.1038/s41580-020-0236-x

Wang, Y.-H., Yang, Q.-F., Lin, X., Chen, D., Wang, Z.-Y., Chen, B., Han,
H.-Y., Chen, H.-D., Cai, K.-C., Li, Q., Yang, S., Tang, Y.-L., & Li, F.
(2022). G4LDB 2.2: A database for discovering and studying G-quadruplex and
i-motif ligands. *Nucleic Acids Research*, *50*(D1), D150–D160.
https://doi.org/10.1093/nar/gkab952

Wang, Z., DeFalco, L., Jaladanki, C. K., Lee, S., & Fan, H. (2026).
Evaluating molecular docking programs for RNA-targeted ligand screening:
Influence of binding modes and ligand types. *Journal of Chemical Information
and Modeling*, *66*(10), 6120–6130. https://doi.org/10.1021/acs.jcim.6c00152

Zhou, Y., Jiang, Y., & Chen, S.-J. (2021). RNA–ligand molecular docking:
Advances and challenges. *WIREs Computational Molecular Science*, *12*(3),
e1571. https://doi.org/10.1002/wcms.1571


---

## Figures

**Figure 1.** What the search finds, and what the function ranks first. Pale
bar: a correct pose among the ten generated. Dark bar: that pose ranked first.
The unfilled remainder of each bar is accuracy lost at the ranking step alone.
n = 178 to 206 per arm; each arm scored only on the instances it answered.

**Figure 2.** Recovery at every cutoff, not just 2.0 Å. Solid: best of ten
poses. Dashed: the pose ranked first. The vertical gap between a pair is that
program's ranking loss, at any cutoff. The five representative configurations,
on the instances each answered. A single cutoff throughout; the headline rates
raise it for the 11 instances whose own NMR ensemble spreads past 2.0 Å, worth
about a point.

**Figure 3.** Agreement on the hard cases, five representative configurations.
Instances by how many programs recover a correct pose among ten. Nothing in
the leftmost bar is solved by any program. Glide SP, RxDock, Vina, Vinardo and
DOCK 6, on the 167 instances all five answered. The union of their top-ranked
poses is correct for 44.3%; a 3-of-5 majority for 13.2%. The leftmost bar is
49 of these 167. The 64 of 206 in the text also counts instances an arm did
not answer.

**Figure 4.** Every instance, every arm. Dark: a correct pose among ten. Pale:
answered, none correct. Grey: not answered. Instances are ordered by how many
arms solve them, so the unsolved block is contiguous. 206 instances across 11
arms. The rule marks the 57 no arm solves. Section 3.3 counts 64: that is the
five representative configurations only, and 7 of those 64 fall to another
arm.

**Figure 5.** Flagged complexes cost Glide SP 29 points, most arms nothing.
Best-of-10 recovery on clean complexes (upper) against flagged ones (lower).
Flags are metal, no channel cation, ambiguous reference, assembly required,
ligand modelled in more than one position, covalent — the six of §3.5, defined
in §S3. Left number clean, right flagged. A negative drop means the arm did
better on flagged complexes.

**Figure 6.** Difficulty follows the quadruplex more closely than the ligand.
Mean difference between two instances in how many of five programs solve them.
Lower means the two agree. Same-quadruplex pairs are from different PDB
entries, so no shared experiment explains their agreement. Permutation test,
10 000 shuffles of difficulty across instances with the design fixed.

**Figure 7.** A ranking failure is often the ligand end for end. Across Glide
SP, Glide XP, Vina and RxDock, of the 152 ranking failures whose poses carry
the reference's atoms in the same order, 62 (40.8%) are the deposited pose end
for end. Flips are 29% of all poses generated. An earlier enrichment analysis
against that baseline gave p = 0.010 over the 110 complexes; it is superseded,
because that pool contains correct poses the arm could not have picked and
still failed. Against the incorrect poses alone the baseline is 37.9% against
an observed 40.8%, p = 0.388: no preference is detected. In the 65 reversals
the centroid moves a median 1.68 Å, 0.31 Å of it along the channel axis, and
63 of 65 stay on the deposited tetrad face. Potassium in purple. Both
complexes are unflagged, so neither can be dismissed as a broken entry. In A
all ten generated poses lie on the same face as the deposited ligand; the
top-ranked one is reversed within it.

---

## 7. Data and code availability

The curated set, the preparation and docking drivers, the scored tables, the
replicate passes and the input hash manifest are public at
**https://github.com/neeldas44/quadbind**. Every numeric claim in the results,
every structural flag and every figure is regenerated from the scored tables
by scripts in that repository, which fail rather than warn on a mismatch. The
exploratory re-ranking of §3.11 and §S7 is `rerank.py`, which writes every
figure it produces — the negative results and the withdrawn one included — to
`rerank_summary.tsv`, and the per-pose RMSDs it reads are `pose_rmsd_all.tsv`.

Code is MIT licensed, the curated set and derived tables CC BY 4.0. The release
used for this manuscript is archived at Zenodo:

> Das, S. *QuadBind: a curated structural benchmark of G-quadruplex–ligand
> complexes*, v1.1.1. Zenodo, 2027. DOI: **10.5281/zenodo.25850477**

The concept DOI **10.5281/zenodo.25662845** always resolves to the most recent
version and is the one to cite for the benchmark in general. The version DOI
above names the release this manuscript was prepared from; its archive was
checked against the working tree file by file, and `MASTERLOG.md`, included in
it, records what changed between releases.

All figures are generated from those same tables, and the structural panels
of Figure 7 from the deposited and docked coordinates, so no figure or caption
is checked against the text automatically, which reduces
inconsistency rather than making it impossible.

Publisher PDFs and text extracted from them are not redistributed. The
measurements read from those papers are in the curated tables and every source
is cited by DOI.

---

## Writing notes, not for the manuscript

- All sections are drafted, the reference list is complete and cited from the
  text, and the six figures exist. **The abstract is 315 words and that is over
  most limits** — it grew when §3.6 went in. Briefings in Bioinformatics' own
  guideline pages do not carry the number (both fetch fine but neither contains
  the "Preparing your manuscript" section they point at), so take the limit
  from the submission site and cut to it. The receptor-versus-ligand sentences
  are the newest and the easiest to cut, though they are also the most novel
  thing in the paper.
- **The framing changed on 25 December.** The abstract originally claimed no
  systematic test of quadruplex docking existed. One does: Dickerhoff et al.
  2021, which reached our central conclusion on eight complexes and explicitly
  called for a larger set. The paper now presents itself as the confirmation
  and quantification of that result, which is what it is. Do not reintroduce a
  novelty claim for the sampling-versus-scoring finding.
- Figures are made, by `figures.py`, from the scored tables. Do not edit an
  SVG by hand; change the script and re-run. A fourth figure worth considering
  if a reviewer asks: per-instance RMSD for the 64-instance hard set.
- **The title question is settled:** the absolute "not sampling" was dropped on
  26 December in favour of the comparative claim, because 31% of the set is
  never found by any program at best-of-10 and DOCK 6 is sampling-limited
  outright. Do not reintroduce the absolute. See the note below the title and
  §4, "The 2021 conclusion is confirmed in its stronger half".
- Every number here is reproduced by `verify_doc.py`. Do not hand-edit a figure
  in this file; change the data or the script and re-run.
- **Two p-values that print the same are how the §3.1 error survived.** The
  false "separable from all nine" claim stood because 0.7905 and 0.7914 both
  round to 0.791 and read as one comparison. There is now a second such
  collision: **p = 0.027** now names three different quantities — the
  Holm-corrected clean-subset claim in §3.5, the receptor-against-ligand gap
  in §3.6, and the quadruplex-clustered reversal count in §3.8 under the
  generous baseline that §3.8 goes on to reject. All three are correct and
  none is the other. **The Abstract's 0.027 is §3.6's**, and its reversal
  figure is now 0.15. Before merging or moving any of them, check which one
  you are holding; this collision is how the §3.1 error survived once already.
