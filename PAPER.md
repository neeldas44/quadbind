# QuadBind: a curated structural benchmark shows that quadruplex docking loses more accuracy to scoring than to any choice of program

**Draft 2, 26 December 2026.** Numbers in this draft are generated from
`pose_rmsd.tsv` and checked by `python3 verify_doc.py`; none is typed by hand.
Author list, affiliations and acknowledgements are deliberately left blank.

Target: *Briefings in Bioinformatics*; alternatives JCIM, *Biophysical Journal*,
JCTC, *Structure*.

**On the title.** An earlier draft used the 2021 framing, "limited by scoring,
not sampling". The absolute was dropped deliberately and should not be put
back. The ceiling result supports the comparative claim exactly: RxDock alone
discards 32.5 points of accuracy by mis-ranking poses it had already found,
more than the 20.6-point spread between the best and worst search in the whole
study. It does not support the absolute one. Thirty-one per cent of the set is
never found by any program even at best-of-10, which is a sampling failure by
definition, and DOCK 6 is sampling-limited outright — it ranks a larger share
of its own correct poses first than Glide SP does, and still lands mid-table
because it finds fewer. The present title claims only what the
32.5-against-20.6 comparison licenses.

---

## Abstract

For most reported G-quadruplex ligands the binding mode on record is a docked
pose, from programs parameterised on protein–ligand complexes. The one
systematic test of those programs on a quadruplex [Dickerhoff et al., *Int. J.
Mol. Sci.* **2021**, 22, 10801] used eight complexes of one quadruplex. We
assembled **QuadBind**: **206 quadruplex–ligand binding instances from 123 PDB
entries, 62 sequences and 77 ligands**, prepared uniformly and re-docked under
eleven settings of five programs.

All eleven perform poorly. The best top-1 pose recovery is **20.8%** (Glide
SP) and the best best-of-10 recovery **48.1%** (RxDock); at top-1, **eight settings including
the leader cannot be told apart**. The gap between the two metrics is the
result: **no setting ranks first more than 58.3% of the correct poses it
retained**, so perfect ranking would buy more than any change of program —
though for every arm the larger loss is still the instances no correct pose
was retained for. **64 of 206 (31.1%) are solved by none of the five
independent programs**, 57 by none of the eleven. This confirms the 2021 inference on a set 26 times
larger; DOCK 6, the best performer then, places mid-table.

We then ask what the wrongly ranked pose is. Across four arms, **65 of 173
ranking failures (38%) place the ligand on the correct tetrad face but end for
end**, a median of 1.68 Å from the deposited centroid. Against a baseline that
excludes the correct pose the functions show **no preference** for reversals
(p = 0.15): they do not favour the wrong orientation, they fail to distinguish
it — a narrower deficiency than general inaccuracy. Difficulty tracks the
quadruplex rather than the ligand, tested as a difference rather than as two
separate verdicts (gap 0.36 programs, p = 0.027); fold, annotated from
coordinates, does not account for it at this set's size. Vina-family results are **not reproducible per
complex** across identical re-runs; Glide, RxDock and DOCK 6 are.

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
| statistical test | none | paired exact binomial, clustered by sequence, Holm-corrected |
| replicate runs | triplicate (Vina only) | three passes, all stochastic arms |

ⁱ By PDB entry title, 43 of the 123 entries name a topology — all three
classes among them — and the remaining 80 name none; the counting rule is in
Limitations. We did not annotate topology systematically, so we can report
that all three classes are represented but not a per-topology success rate.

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
generates a correct pose and ranks a wrong one first, the wrong one is most
often the correct one laid down backwards on the same tetrad face** — a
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
entries / 77 distinct ligands**. Sensitivity to this exclusion is reported in
§3.10.

Four further instances are flagged but **kept**: their deposited pose does not
contact its own receptor. Measured as the closest heavy-atom distance from the
reference pose to the prepared receptor, the set is sharply bimodal — 206
instances lie between 1.30 and 3.38 Å (median 3.03), nothing at all falls
between 3.4 and 5.0 Å, and four sit at 5.07–6.30 Å. The gap, not the 5.0 Å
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

Three entries (`26JR`, `6PNK`, `7QVQ`) fail an automated preparation check for
genuine atom loss and are reported as a limitation rather than repaired.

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
Several arms return fewer for some instances, so "ten" is a ceiling throughout
and the per-instance pose count is carried in `pose_rmsd.tsv`.

**Table 2.** The eleven docking arms of five programs.

| program | arms |
|---|---|
| Glide (2025-3; Friesner et al., 2004, 2006) | SP, SP + `NUCLEIC_ACID_MODE`, XP, XP + `NUCLEIC_ACID_MODE` |
| RxDock (2013.1.1; Ruiz-Carmona et al., 2014) | default |
| smina / AutoDock Vina 1.1.2 lineage (Trott & Olson, 2010; Koes et al., 2013; Quiroga & Villarreal, 2016) | Vina and Vinardo scoring, in two search volumes |
| DOCK 6 (6.13.1; Allen et al., 2015) | grid score; Hawkins GB/SA rescore of those poses |

Ten poses per ligand in every arm, so top-1 and best-of-10 are comparable
across programs. Grid and cavity definitions are centred on the reference
ligand. The two Smina volumes test whether a larger search box advantages the
Vina family: the "tight" arms use Glide's box verbatim. All runs are
single-threaded with a fixed seed where the program accepts one.

**DOCK 6** was built from source at commit `c690a48` of
`github.com/docking-org/dock6`, BSD-3-Clause; the README names the release
6.13.1 and the binary's own banner reports v6.13, released July 2025. **The
`sphere_selector` binary is patched**, for a parsing fault that silently
corrupted the binding site; the fault, the fix and its regression test are in
§2.5, and the patch is in the repository (`dock/sphere_selector_fix.patch.txt`).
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
reference itself does not meet. The raised values run from 2.2 to 5.3 Å and
are carried per instance in `dock/instances.tsv`, so every rate can be
recomputed with or without them. **This has nothing to do with ligand
symmetry**, which `obrms` handles separately by graph matching and which
needs no threshold change; §3.10 reports every rate again at uniform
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
are documented in §2.5, with the evidence that the correction touched no other
arm.

### 2.5 Software faults found and corrected

Adding DOCK 6 required five corrections. They are reported in full, with the
evidence that bounds each one, because **not one of them produced an error
message** — every one returned plausible output in the expected place, and each
was found only by one quantity contradicting another.

1. **`sphere_selector` misreads sphere coordinates.** Its reader uses
   whitespace-delimited `%s` conversions on a fixed-column format
   (`src/accessories/sphere_selector.cpp`). A coordinate needing all ten
   columns — any value at or past 100 Å carrying a sign — merges with its
   neighbour, so *y* keeps only part of its value, *z* takes the radius and the
   radius takes the cluster index. The sibling readers in `grid/io_sph.c` and
   `dock/sphere.cpp` read by column and by `%f` respectively and are unaffected.
   Ten of the 126 receptors have such a coordinate. The binding site was
   silently wrong for those: `26JR` found 0 spheres where a correct parse finds
   397 within 10 Å (nearest 0.40 Å), and `26JT` cleared the five-sphere
   threshold and docked against a corrupted site. Fixed by reading the fields
   at the widths the writer emits. Regression over 40 instances: 38 outputs
   byte-identical, and the only two that changed are the two predicted
   (`26JR` 0→47 spheres, `26JT` 20→48). The affected run was discarded.

2. **DOCK 6 appends valueless parameters to its own input file.** A completed
   `dock.in` carries five keys with no value, which DOCK 6 itself added after
   prompting for them. The grid run tolerates this — it prompts, reads EOF and
   takes the documented default — but the GB/SA path aborts on an empty value
   (`std::out_of_range` from `substr`). **The GB/SA arm had therefore never
   produced a single pose, on any instance.** Valueless lines are now stripped
   when the rescore input is built; DOCK 6 prompts again and takes the same
   defaults, so no score changes.

3. **The metal element is lost converting mol2 to SDF.** DOCK 6 types an atom
   it has no parameters for as `Any`, which includes every metal here, and
   OpenBabel's type table then writes the element as `*`. The metal is
   consequently invisible when metal bonds are stripped (§2.4): 0 bonds removed
   from the pose against 12 from the reference, two different molecular graphs,
   and `obrms` returns `inf`. This cost 38 of 199 rows in the grid arm and 35
   of 196 in the GB/SA arm — **every metal instance**, and precisely the
   instances the other nine arms scored without difficulty. The element
   survives in the atom name, which DOCK 6 does not alter, and is recovered
   from there.

4. **Stale zero-order-bond records.** OpenBabel represents metal coordination
   as zero-order bonds in an `M  ZBO` property line that indexes bonds by
   number. Removing the metal bonds invalidates every index, and OpenBabel then
   refuses to read the file it wrote, so `obrms` produced **no output at all** —
   not `inf`, no molecule. Seven instances were lost this way, all of them
   identical to their reference in composition *and* in bond count before and
   after stripping, which is why checks aimed at atom loss passed them. Two
   were hits (0.35 and 1.06 Å). Surviving entries are now renumbered and
   entries for removed bonds dropped.

5. **OpenBabel renames unparameterised atoms, destroying the element.** Six
   ruthenium-coordinating nitrogens of `5LS8` carry the mol2 type `1`, so their
   element lives only in the atom name; the round-trip that assigns charges
   returns them as `H1`–`H6`. DOCK 6 docked six nitrogens as hydrogens.
   Comparing the atom-name sequence of the prepared ligand against DOCK 6's
   input across all instances identifies exactly seven affected
   (`5LS8` ×6, `5MVB_AUZ_A103`); all seven were re-docked.

After all five, no row in any arm is unscoreable (`inf` is 0 in all eleven
arms, 2125 rows). A row-by-row comparison confirms the scoring-side fixes moved
**no arm but DOCK 6** — Glide SP 0 of 178, SP+NA 0 of 178, XP 0 of 184, XP+NA
0 of 184, RxDock 0 of 206, and each of the four Smina arms 0 of 200 — so no
figure obtained before DOCK 6 was added is affected by any of this.

We report these in the manuscript rather than only in a repository because
three of the five would have produced a publishable-looking number. Faults 3
and 4 would have depressed DOCK 6's rates by discarding its metal complexes;
fault 2 would have reported a GB/SA arm that had never run. The general point
is in §4: a docking comparison is only as sound as its weakest file-format
conversion, and none of these announced itself.

### 2.6 Statistics

Arms are compared pairwise on the instances both answered, with an exact
two-sided binomial test on the discordant pairs (McNemar's test without the
chi-squared approximation, the discordant counts being 14–72). The two
figures in §3.6 are not comparisons between arms and do not use that test:
they are permutation tests, in which difficulty is shuffled across instances
with the pairing design held fixed over 10 000 replicates, which needs no
distributional assumption.

**Clustering.** The 206 instances are not 206 independent observations: they
come from 123 PDB entries and only 62 distinct quadruplex sequences, and a
sequence contributing several instances contributes correlated ones. An exact
McNemar test over all 206 ignores this and returns a p-value that is too
small. Every comparison this paper calls significant is therefore repeated
with a bootstrap that resamples whole sequences, 20 000 times, and both
figures are given where they disagree. The separability verdicts of §3.1 do
not change under it — three of ten arms separable from the leader at top-1 and
eight of ten at best-of-10, by either test — but two individual claims do, and
they are reported as not established rather than as findings.

**Multiplicity.** Holm–Bonferroni across the family of arm comparisons is
reported alongside the raw p-value wherever a claim rests on a single test.
It is not applied to the headline rates, which are descriptive.

The classification in §3.8 uses neither. Each arm's count of reversed
top-ranked poses is tested against that arm's own rate of reversal among all
the poses it generated, by an exact binomial test, so the baseline is what was
available to be chosen rather than a nominal half. The four arms are then
combined by resampling the 110 distinct complexes that lie behind their 173
ranking failures, 20 000 times, which is what stops a complex docked by several
arms from counting as several independent observations; the pooled binomial
that ignores this is reported alongside, and rejected, in §3.8.

Forty-three p-values appear in the body. They are of three kinds — exact
binomial tests on discordant pairs, permutation tests, and the cluster
bootstraps described above — and they are reported without multiplicity
correction except where a Holm-adjusted value is given beside them. The
Abstract repeats three and one figure caption one more; those repeats are not
further comparisons and are not counted. One of the forty-three, the pooled
binomial in §3.8, is reported only in order to be set aside as invalid. P-values near 0.05 are treated as describing the data rather than
establishing a difference, and one such verdict is explicitly withdrawn in
§3.5.

---

## 3. Results

### 3.1 All eleven settings perform poorly, and most are not separable

**Table 3** gives top-1 and best-of-10 pose recovery for every arm.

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

**At top-1 the table is barely a ranking at all.** Eight of the eleven settings —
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
SP against SP+NA 8:6, p = 0.7905 — two different comparisons that both round
to 0.791). **RxDock is separable from each of the remaining eight**, and stays
so when whole quadruplex sequences are resampled instead of instances
(RxDock against DOCK 6 51:21, p = 0.0005, clustered p = 0.002). **Glide SP is
separable from six of those eight.** Its margin over the two DOCK 6 arms
(38:20, p = 0.025) does not survive: resampling sequences puts the difference
at +10.5 points with an interval from −1.1 to +22.2 (p = 0.084), and Holm
correction across this family of comparisons leaves it at 0.099. So the search
step does distinguish programs, more securely for RxDock than for Glide SP,
while the ranking step does not distinguish them at all.

Two negative results worth stating plainly. Glide's `NUCLEIC_ACID_MODE`, the
one setting in the study designed for this target class, changes nothing
(SP vs SP+NA p = 0.791; XP vs XP+NA p = 0.845). And Glide XP, the more
expensive and nominally more accurate mode, is **significantly worse** than SP
on best-of-10 (31:12, p = 0.005).

**Figure 1** shows both metrics for all eleven arms, ordered by best-of-10.
**Figure 2** shows the same comparison as a function of the cutoff rather than
at 2.0 Å alone: the vertical gap between each program's solid and dashed curve
is its ranking loss, and that gap is wide at every threshold, not only at the
one we chose.

**The denominators differ, and that could flatter a program.** *n* in Table 3
is the number of the 206 instances each arm answered, and it runs from 178 to
206. Those rates are therefore conditional on the program having processed the
input at all, and the instances a program drops are not a random sample — they
include unsupported atom types and the chemically awkward complexes. A program
that fails to load the hard cases would look better for it. Table 4 gives each
arm three ways: on the instances it answered, on the whole benchmark with an
unanswered instance counted as a failure, and on the **164 instances every one
of the eleven arms answered**.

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

**The bias runs the other way.** On the common subset Glide SP's top-1 rate
goes *up*, from 20.8% to 22.6%, while RxDock's barely moves (15.5% to 15.9%)
because RxDock answered everything already. The instances Glide dropped were
not ones it would have solved, so its top-1 lead is not an artefact of its
coverage. On the whole benchmark the picture changes in the other direction:
counting an unanswered instance as a failure costs Glide SP 2.8 points at
top-1 and 6.1 at best-of-10, and leaves **RxDock the clear best-of-10
performer at 48.1% against Glide SP's 38.3%**. Both readings are legitimate and
they answer different questions — how good is this program when it runs, and
how much does it get you across a real set — so both are reported. Everything
that follows uses the answered-instance rates, because the paired tests are
paired and discard an instance either arm missed anyway; the full-benchmark
column is what a user should quote.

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

**And "retained" is not "generated".** Every program here uses its scoring
function during the search as well as after it — to steer optimisation, to
prune conformers, to cluster and to decide which ten poses survive to the
output file. A correct pose may have been built and then dropped on score
before it ever reached us. What we measure is therefore the loss at the
**final ranking of the retained poses**, which is the only step visible from a
program's output, and the "never retained" column is **not** a clean measure of
search failure: scoring contributes to it by an amount we cannot separate. We
use *retained-pose recovery* and *final ranking* for the two quantities we
actually measure, and treat *sampling* and *scoring* as the mechanisms they
bear on rather than as synonyms for them. §5 carries this as a limitation, and
testing it properly needs re-docking at 20, 50 and 100 retained poses, which we
did not do.

**Where DOCK 6 qualifies this.** Adding a fifth program makes the claim more
precise rather than weaker. DOCK 6 is among the *better* rankers here — it puts
52.2% of its correct poses first, above Glide SP's 46.8% and far above RxDock's
32.3% — and it still lands mid-table, because its search finds less
(best-of-10 34.7% against RxDock's 48.1%). So the two steps fail
independently, and a program can be sampling-limited: DOCK 6 is. The claim this
work supports is therefore not that sampling is adequate everywhere, but that
**no setting tested converts more than 58.3% of its own retained correct poses
into a first-ranked pose**, and that for the strongest arms this ceiling costs
more accuracy than any available change of program. That is the sense in which
the 2021 inference holds.

### 3.3 Just under a third of the benchmark defeats every program

Over the five independent programs, **64 of 206 instances (31.1%) are not
solved by any, even at best-of-10**, and only 14 (6.8%) by all five. That
denominator counts an instance as unsolved when a program did not answer it as
well as when it answered and missed; restricted to the 167 instances all five
programs answered, the figure is 49 (29.3%). We quote both because they differ
and the choice is not obvious: the first is the share of the benchmark a user
gets no correct pose for, the second the share on which five programs were
genuinely compared. Figure 3 shows the second. Adding
DOCK 6 to the four-program comparison rescued 7 of the 71 previously
unsolved — a measurable contribution, and a small one against the size of the
residue. The difficulty is a property of the complexes, not the software.
Taking all eleven arms rather than the five independent programs, **57 of 206
are solved by nothing we ran**: seven of the 64 fall to a Glide variant or a
tight-box arm that the five-program count excludes. We report 64 as the
headline because five independent programs is the defensible unit, and 57 as
the floor.

These are a defined, reusable hard set. **Figure 3** gives the full
distribution, and **Figure 4** shows every instance against every arm: the
hard set is the contiguous block at the left edge, and the vertical striping
to its right is the disagreement §3.4 quantifies.

<!--FIG 3-->
<!--FIG 4-->

### 3.4 The programs disagree usefully, and consensus cannot exploit it

On the 167 instances all five answered, the union of their top poses is correct
for **44.3%** against **22.2%** for the best single program. A 3-of-5 majority
is correct for **13.2%** — far worse than Glide SP alone, because the programs
agree mainly when they are all wrong. Adding a fifth program widened the prize
(39.3% to 44.3%) without making it any easier to claim. The union is an oracle,
reported as the size of the prize and as an explicit negative result on naive
consensus.

### 3.5 Difficulty tracks identifiable structural features

65 of 210 instances carry at least one pre-specified flag (metal complex, no
channel cation, ambiguous reference, assembly required, ligand modelled in more
than one position, covalent); 63 of these survive into the 206-instance scored
benchmark. Best-of-10 on the two subsets (**Table 6**):

**Table 6.** Best-of-10 recovery on the structurally clean and the flagged
instances, five independent programs. *Drop* is the difference between the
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
DOCK 6 and Vina are marginally *better* on the flagged subset. The headline tie
is therefore two opposite effects cancelling, though only one of the two is
established. **SP beats RxDock on clean complexes at top-1** (25:8,
p = 0.005), and that survives both resampling by sequence (p = 0.012) and
Holm correction (0.027). The opposite effect on the flagged subset points the
same way but is not established: RxDock leads SP there at best-of-10 by 4:13,
p = 0.049 on the exact test, but resampling sequences gives an interval from
−43.2 to +6.8 points (p = 0.194) and Holm leaves it at 0.147. Seventeen
discordant pairs over a 63-instance subset cannot carry a conclusion, and we
do not draw one from it. Since 41 of those 63 are metal complexes, the
*reading* we favour is that Glide's treatment of coordination chemistry
rather than the difficulty of the complexes drives the clean-subset gap; the
flagged-subset comparison is consistent with that and does not demonstrate
it. One caveat belongs with this result: the flags were defined before
docking, but the decision to analyse along them was taken after the headline
was seen, so §3.5 is an exploratory analysis of pre-specified strata and not a
pre-registered test.

<!--FIG 5-->

One comparison in this family is reported as withdrawn. RxDock over Vinardo on
flagged complexes was significant under the earlier metal-bond rule (17:6,
p = 0.035) and is not under the current one (16:6, p = 0.052); a single
instance moved it, and we report it as not a difference.

### 3.6 Difficulty follows the quadruplex more closely than the ligand

§3.5 shows that difficulty tracks pre-specified flags. That leaves the more
basic question open: is a hard instance hard because of the *fold* it is
docked into, or because of the *ligand* being docked? The set can answer it,
because the two are crossed — 26 quadruplex sequences carry more than one
ligand, and 22 ligands appear against more than one quadruplex.

Take difficulty to be the number of the five independent programs that recover
a correct pose, and ask how much two instances differ in it, grouped by what
they share (**Table 7**, **Figure 6**):

**Table 7.** Mean difference in difficulty between the two instances of a
pair, grouped by what the pair shares. Difficulty is the number of the five
independent programs that recover a correct pose.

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
not** (p = 0.17). The asymmetry is the result: knowing which quadruplex you are
docking into predicts whether docking will work; knowing which ligand you are
docking does not.

**Those two p-values do not by themselves establish the asymmetry, so it is
tested directly.** A significant result for one factor beside a
non-significant result for the other is not a significant difference between
them — the two could sit either side of 0.05 with overlapping effects. The
quantity the claim needs is the **gap between the two group means**, which is
**0.36 programs** (1.76 for same-ligand pairs against 1.41 for
same-quadruplex pairs), and under the same shuffle that gap is reached by
chance with **p = 0.027**. The asymmetry is therefore established as a
difference and not only as two separate verdicts. It is the weaker of the two
statements available: the sequence effect itself is far stronger (p = 0.0001)
than the margin by which it beats the ligand effect.

The same-quadruplex pairs are deliberately restricted to *different* PDB
entries. Two ligands in one deposited structure share an experiment, a
resolution and a preparation, and that would explain their agreement without
the fold explaining anything; excluding them moves the figure from 1.42 to
1.41 and the p-value from 0.0002 to 0.0001, so the effect is not an artefact
of shared provenance. Pairs from the same entry agree most of all (1.16),
which is the sanity check: they share everything.

This sharpens §3.3. The hard set is not a collection of awkward molecules, it
is a collection of awkward *targets*, and a ligand that defeats every program
against one quadruplex may be recovered against another. The practical reading
is that effort spent on representing the receptor — the channel cations, the
groove geometry, the tetrad surface — should pay better than effort spent on
scoring particular chemotypes.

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
that all five independent programs answered** — the 136 for which at least
two tetrad layers resolve from the receptor, so that position relative to the
stack is measured rather than guessed — and each correlated against
difficulty, the number of those five recovering a correct pose, with
intervals from resampling whole quadruplex sequences. The 31 excluded are
those whose stack could not be resolved; they are not a random sample of the
set, and §5 carries the caveat. The four are given in **Table 8**.

**Table 8.** Ligand descriptors against difficulty, over the 136 instances
whose tetrad stack resolves. ρ is Spearman's rank correlation; intervals come
from resampling whole quadruplex sequences.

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
given quadruplex, so permuting at the sequence level leaves almost nothing to
permute. Mode is confounded with the receptor, and §3.6 has already shown that
difficulty follows the receptor. This set cannot separate them, and a larger
set of the same construction would not either.

This qualifies §3.6 rather than contradicting it. Ligand identity does not
predict difficulty on these data; two ligand properties do. The receptor
remains the stronger signal, and §3.6's own limitation already allowed that
its ligand null rested on 218 pairs.

### 3.8 What the wrongly ranked pose usually is: the ligand laid down backwards

§3.2 established that more
accuracy is lost when a correct pose is generated and not ranked first than to
any available change of program. The rates do not say what the pose that *was*
ranked first looks like. This section does.

Call an instance a **ranking failure** for an arm when that arm generated a
pose within 2.0 A and put one beyond 2.0 A first. For each, the top-ranked
pose was classified by projecting every heavy atom onto the long axis of the
deposited ligand and correlating an atom's position along that axis in the
deposited pose with its position in the docked one. A correlation near -1
means the molecule lies in the same place along the same line but **end for
end**; near +1 means the same way round; in between means neither.
**Table 9** gives the counts.

**Table 9.** Ranking failures classified as the ligand laid down end for end,
by arm.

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
under every automorphism, so a pose counted beyond 2.0 A is beyond it after the
best symmetry mapping that exists.

**The obvious inference is the wrong one, and the control is what says so.** It
is tempting to read the table as the functions preferring the reversed
orientation. That cannot be claimed without knowing how often a reversal was
available to be chosen, and **29% of all generated poses are already reversed**.
Against that baseline 38% is an enrichment of about 1.3-fold, not of two or
three. Tested arm by arm, no arm establishes it: the exact binomial
probabilities of seeing at least that many reversals at each arm's own pool
rate are p = 0.099 for Glide SP, p = 0.196 for Glide XP, p = 0.227 for Vina
and p = 0.068 for RxDock.

Pooling the four into a single binomial over 173 trials returns p = 0.0071, and
that number should not be used. The four arms dock the same complexes: the 173
arm-instances come from only **110 distinct ones**, 1.6 arms apiece, so the
trials are not independent and the pooled test overstates the evidence.
Resampling those 110 complexes instead, with each top pose drawn at random
from its own pool at that pool's own rate, over 20 000 replicates, returns
**p = 0.010**. A pool holds at most ten poses and sometimes fewer, where the
program returned fewer: 130 of the 173 hold ten and the smallest holds two.
Complexes are not the coarsest unit available either. Resampling the 44
distinct quadruplex *sequences* behind them, which is the clustering §2.6
applies elsewhere, gives **p = 0.027**.

**And that baseline is still too generous, which is what settles the
question.** Every pool counted above includes the correct pose, because every
row here is a ranking failure and therefore has one. A correct pose is in the
deposited orientation, so it is counted as *not* reversed; it pads the
denominator of the baseline and makes the reversal rate in the pool look lower
than it is. Removing one assumed-correct pose per row — which is certainly an
over-correction of at most one, and therefore conservative — raises the pool
rate from **29% to 33%** and moves every p-value with it: the naive binomial
to 0.096, clustering by complex to **0.098**, clustering by sequence to
**0.153**.

**We therefore report no preference.** On the evidence here these functions do
not demonstrably favour the reversed orientation; what they do is fail to
distinguish it. That is a weaker inferential claim than the earlier draft of
this section made, and it is the one the data support. It also loses the paper
nothing, because indifference is the mechanism either way: a function that
cannot tell a pose from its reverse will rank the wrong one about half the
time it has both, which is what the pool rates and the top-1 rates jointly
show.

**What a reversal actually is, measured rather than asserted.** The
classification correlates each atom's position along the ligand's long axis in
the two poses, and that correlation is invariant to translation: in principle a
ligand shifted off the site entirely could satisfy it. So the 65 were measured
four more ways against the deposited pose, using the same channel axis and
tetrad planes as §3.7 and §3.9. They are not displaced poses. The centroid
moves a **median of 1.68 Å** (90th percentile 3.26, maximum 4.85); the
component of that along the channel axis is a **median of 0.31 Å** (90th
percentile 1.49), so the pose stays in the plane it started in; the two
ligands' least-squares planes differ by a **median of 6.3°**; and **63 of the
65 sit on the same tetrad face** as the deposited ligand. Requiring a
reversal to be *in place* — centroid within 3.0 Å, about one stacking rise,
and on the same face — keeps **53 of the 65**, and relaxing that bound to
4.0 Å keeps 62. The −0.8 correlation threshold is not load-bearing either:
−0.9 gives 59 reversals and −0.7 gives 68, against 65 at −0.8.

What this changes is the shape of the problem rather than its size. In a
reversed pose the ligand is on the correct face, in the correct plane, making
contact of the correct kind, and only its direction is wrong. That is now a
measurement and not a description. The exemplar in
Figure 7A, `7X8O_KPT_X101`, is unflagged and carries no metal: Glide SP
generated the deposited pose to 0.45 A and ranked a reversal of it first at
8.00 A, the two differing by 0.29 A along the channel axis and 1.60 A in
centroid, and all ten of its poses lie on the same tetrad face as the deposited
ligand. A deficiency of that shape is narrower than "the function is
inaccurate", and it is the kind a term sensitive to direction within the
stacking plane could be expected to reach.

<!--FIG 7-->

The test covers the four arms whose top-ranked pose could be read from their
own output format rather than all eleven; that limit is stated in §5. The
fixed threshold is no longer a limitation, since the counts above are given at
three of them.

### 3.9 What fold the quadruplex adopts, and whether it predicts difficulty

*(From `topology.py`, tables `topology.tsv` and `topology_summary.tsv`.)* §3.6
says difficulty follows the quadruplex. The obvious next question is *what*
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

**Table 10.** Fold, annotated from coordinates, over the 104 entries behind
the 167 instances all five independent programs answered. Difficulty is the
number of those five recovering a correct pose.

| fold | entries | instances | mean tetrads | mean difficulty |
|---|---:|---:|---:|---:|
| parallel | 38 | 69 | 3.1 | **1.80** / 5 |
| hybrid | 11 | 12 | 3.2 | **3.17** / 5 |
| antiparallel | 18 | 23 | 3.2 | 2.52 / 5 |
| unresolved | 15 | 32 | 3.7 | 2.03 / 5 |

**The apparent effect does not survive the right clustering, and we report it
as not established.** Parallel structures look much the hardest and hybrids
much the easiest — a spread of 1.37 programs out of five between the class
means. Permuting the class labels across instances gives p = 0.017, and that
number is wrong: every instance of one quadruplex sequence shares a fold by
construction, so permuting instances counts a shared fold as independent
evidence. Permuting the labels across the **31 distinct quadruplex sequences**
instead gives **p = 0.134**. With three classes over 31 sequences, and 38 of
the 67 classified entries parallel, this set cannot separate fold from the
other things that travel with it — the parallel class is dominated by
human-telomeric and *MYC* crystal forms and carries their ligand chemotypes
with it. The annotation is released so that a larger set can answer the
question; we do not answer it here.

**Four sequences are deposited in more than one fold.** `TAGGGTTAGGGTTAGGG`
`TTAGGG` (human telomeric) appears as both parallel and unresolved across
entries, and three others likewise. That is direct evidence for the caveat
§5 has carried since §2.6 was written — sequence is a proxy for fold, not the
same thing — and it cuts both ways here: clustering by sequence is the
conservative choice, and it is also slightly wrong, since two depositions of
one polymorphic sequence are two folds and not one.

### 3.10 Robustness

- **Exclusions.** Over all 210 against the 206 benchmark, no figure moves more
  than 1.2 points and the best-of-10 ordering is identical.
- **Reproducibility.** Glide, RxDock and DOCK 6 are exactly reproducible: 738
  Glide pose files byte-identical across two independent runs, RxDock identical
  in all coordinates and score fields, and DOCK 6 byte-identical on 24 of 24
  instances re-docked from the same inputs with the same binary. That last test
  is deliberately not the 40-instance comparison reported in §2.5: that one ran
  the pre-patch binary against the patched one and is a regression test of the
  `sphere_selector` fix, which says nothing about whether a re-run reproduces.
  The DOCK 6 GB/SA arm additionally reproduces its full-pipeline equivalent
  byte-for-byte, which is how the rescore was validated before being derived
  rather than re-docked. **Vina-family results are not**: over three
  passes with a fixed seed and one CPU, 73 of 800 rows moved and 19 of 200
  instances (9.5%) gave an unstable answer, 57 rows giving a different value
  every pass. Aggregate rates move by at most 1.0 point, so published rates are
  safe to ±1 point, but **no single Vina-family pose comparison should be cited
  as a fact about a complex from one run** — a point that applies to much of the
  existing literature.

**The 2.0 Å threshold, uniformly applied.** The headline rates use each
instance's own cutoff, which is 2.0 Å for 195 of 206 and that entry's NMR
ensemble spread for the other 11 (§2.4). Table 11 reports every arm again at
four uniform thresholds with those raised cuts set aside, so the headline
definition is not load-bearing. It is not: at a uniform 2.0 Å no arm's top-1
rate moves by more than 0.5 points and no best-of-10 rate by more than 1.0
(RxDock 15.0 / 47.1 against its headline 15.5 / 48.1). The **2.5 Å column is
the one to read against the 2021 study**, whose rates were at that threshold:
our DOCK 6 grid arm recovers **23.1%** at top-1 there, against the 37.5% they
reported on eight complexes of one quadruplex, and our best arm at 2.5 Å
recovers 25.3%. The ranking gap is present at every threshold and widens with
it — RxDock's is 13.1 points at 1.0 Å, 32.1 at 2.0, 38.8 at 2.5 and 37.8 at 3.0.

**Table 11.** Recovery at uniform thresholds, top-1 / best-of-10, with the 11
raised cutoffs set aside so every instance is judged at the same distance.

| arm | 1.0 Å | 2.0 Å | 2.5 Å | 3.0 Å |
|---|---:|---:|---:|---:|
| Glide SP | 10.1 / 24.7 | 20.8 / 43.8 | 25.3 / 52.2 | 30.3 / 55.6 |
| Glide SP + NA | 9.6 / 22.5 | 20.2 / 42.7 | 25.3 / 46.6 | 29.2 / 52.2 |
| Glide XP | 6.0 / 14.1 | 16.8 / 33.2 | 23.9 / 39.1 | 28.8 / 45.7 |
| Glide XP + NA | 6.5 / 14.7 | 19.0 / 32.6 | 24.5 / 40.8 | 32.1 / 45.7 |
| RxDock | 4.9 / 18.0 | 15.0 / 47.1 | 23.8 / **62.6** | 34.5 / **72.3** |
| DOCK 6 grid | 8.0 / 16.6 | 18.1 / 34.7 | 23.1 / 41.2 | 26.1 / 44.2 |
| DOCK 6 GB/SA | 7.1 / 16.8 | 16.8 / 34.2 | 21.4 / 40.8 | 24.5 / 43.9 |
| smina Vinardo | 7.5 / 15.0 | 14.0 / 31.5 | 17.0 / 38.0 | 22.0 / 43.5 |
| smina Vinardo, Glide's box | 5.0 / 18.0 | 10.0 / 30.5 | 13.5 / 36.5 | 21.0 / 43.5 |
| smina Vina | 4.0 / 14.0 | 11.5 / 29.5 | 14.5 / 39.5 | 20.0 / 45.0 |
| smina Vina, Glide's box | 2.5 / 10.5 | 9.0 / 27.0 | 12.0 / 33.0 | 17.5 / 40.0 |

**The intervals in Table 3 assume the instances are independent, and §2.6 says
they are not.** Table 12 gives the same rates with 20 000 bootstrap resamples of
whole quadruplex sequences, which is the unit §2.6 clusters on elsewhere. The
intervals widen, but not by much — Glide SP's top-1 interval goes from
15.5–27.3 to 14.2–28.1 — so the independence assumption was not carrying the
headline. We report both: Wilson because it is the convention and is exact for
the stated model, the clustered interval because the stated model is wrong.

**Table 12.** Headline rates with 95% intervals from resampling whole
quadruplex sequences rather than instances. Compare with the Wilson intervals
in Table 3.

| arm | top-1 | best-of-10 |
|---|---:|---:|
| Glide SP | 14.2–28.1 | 33.7–55.6 |
| Glide SP + NA | 12.8–29.1 | 32.2–54.9 |
| Glide XP | 10.9–23.7 | 24.9–43.8 |
| Glide XP + NA | 12.7–26.9 | 24.1–42.3 |
| RxDock | 10.0–21.3 | 39.1–57.3 |
| DOCK 6 grid | 12.1–24.9 | 25.0–44.8 |
| DOCK 6 GB/SA | 11.3–23.1 | 24.5–44.4 |
| smina Vinardo | 8.6–20.6 | 23.8–40.8 |
| smina Vinardo, Glide's box | 5.7–14.9 | 23.1–39.3 |
| smina Vina | 7.0–16.9 | 21.5–38.3 |
| smina Vina, Glide's box | 5.6–12.9 | 19.3–36.6 |

**No equivalence is claimed anywhere.** Where this paper says two settings
cannot be told apart it means no statistically significant difference was
detected, not that their performance is equal. With 178 to 206 instances a
difference of a few points would not be detected reliably, and the intervals
above show how wide the compatible range is. Establishing equivalence would
need a pre-stated margin and an equivalence test, and we ran neither.

---

## 4. Discussion

### The 2021 conclusion is confirmed in its stronger half

The central result of this work is a confirmation, and a bounded one.
Dickerhoff et al. inferred from eight complexes that quadruplex docking is
limited by scoring rather than sampling. On 206 instances, eleven settings and
five programs, the scoring half holds in the precise sense set out in §3.2: no
setting converts more than 58.3% of its own retained correct poses into a
first-ranked pose, and the loss that causes is larger than any available change
of program. The sampling half does not hold, and we do not claim it. Thirty-one
per cent of the benchmark is never found by any program even at best-of-10,
which is a failure of search rather than of ranking, and DOCK 6 is
sampling-limited outright. The defensible statement — and the one in our title
— is comparative: more accuracy is lost at the scoring step than to any choice
of program among those tested. We think
the confirmation is worth as much as a novel claim would have been, because the
original inference was drawn from a contrast between two small counts and could
not be distinguished from chance at that size, and because a conclusion that
the field has been citing for five years ought at some point to be tested.

What the larger set changes is that the claim becomes a number. "Limited by
scoring" is now: *between 32% and 58% of the correct poses a program generates
are then ranked first*. That figure is more useful than the direction of the
effect, because it is a ceiling. Any rescoring method applied to existing poses
is bounded above by the best-of-10 rate — 44.4% for Glide SP, 48.1% for RxDock
— and cannot reach the top-1 rate of a hypothetical better search. It also
says where the achievable gains are: roughly doubling top-1 accuracy requires
no new sampling at all, only a function that correctly orders ten poses the
program has already produced.

### The obvious remedy was tested, and it did not work

If the binding step is ranking rather than search, then rescoring an unchanged
pose set with better physics is the intervention the analysis points to, and
the 2021 study supplied the best existing evidence that it works: GB/SA
rescoring raised DOCK 6's top-1 rate from 37.5% to 50% on their eight
complexes. We tested that intervention at this scale, and it produced nothing.

Rescoring DOCK 6's grid poses under the Hawkins GB/SA model moved top-1 hits
from 34 to 33 of 196. Fifty-one poses moved closer to the reference, 64 moved
further, 81 did not change rank at all; the mean change in top-1 RMSD was
+0.170 Å, in the wrong direction. On the 115 discordant pairs an exact binomial
test gives p = 0.263. On this set, at this size, GB/SA rescoring has no
detectable effect on pose recovery.

Two things keep this from being a flat contradiction of the earlier result, and
both are worth stating rather than resolving. First, 37.5% to 50% on eight
complexes is a change of one complex, which no test can separate from chance;
there may never have been an effect to reproduce. Second, and more substantive,
their GB/SA *drove the search*, while ours rescores a pose set the grid score
produced. These are not the same experiment. We attempted the search version
and it is not practical here: a single instance ran for 8208 s and terminated
without producing a pose. So the honest statement is narrower than "GB/SA does
not help" — it is that **GB/SA applied as a rescore, which is the cheap and
widely available form of the intervention, does not help**, and that the
expensive form could not be run on a set this size.

We think the negative result is the more useful contribution, because the
rescore is what a reader would actually do. It also sharpens §3.2's ceiling: the
ranking deficit is real and large, but it is not closed by the first physics
one reaches for.

### Why the ranking is mostly not a ranking

Eleven settings produce eleven numbers, and eight of them cannot be told apart
from the leader at top-1. This is worth stating plainly because the literature does not usually
state it: papers report the program they used and its success rate, and a
reader infers that the choice mattered. On this benchmark, for top-1 pose
recovery, the choice among Glide SP, Glide SP+NA, Glide XP, Glide XP+NA, RxDock,
Vinardo and either DOCK 6 arm is not supported by the data. Two settings that
*are* distinguishable
are worth noting for opposite reasons: Glide XP is significantly **worse** than
Glide SP on best-of-10 despite being the more expensive and nominally more
accurate mode, and Glide's `NUCLEIC_ACID_MODE` — the only setting in the study
designed for this target class — changes nothing at all.

Our per-program figures are broadly consistent with the 2021 study where they
overlap, within what eight complexes can resolve. Their Glide SP top-1 was
12.5% against our 20.8%, their RxDock 25% against our 15.5%, their Vina 12.5%
against our 11.5%. Their figures are at 2.5 Å and ours at 2.0 Å, so ours are
the stricter measurement — Figure 2 gives our rates at their threshold and at
any other — and at n = 8 one complex is 12.5 points, so none of these
differences is meaningful either way. DOCK 6, the best performer in
their study, does not win the large one. Their
DOCK 6 top-1 was 37.5% against our 18.1% — again two complexes at their size,
and not resolvable — but the *ranking* claim does not survive the larger set:
here DOCK 6 lands mid-table, and at best-of-10 it is separable from both
leaders on the exact test (Glide SP 38:20, p = 0.025; RxDock 51:21,
p = 0.0005), and from RxDock still once sequences are resampled (p = 0.002)
though not from Glide SP (p = 0.084). The reversal is
not mysterious. DOCK 6 is among the better rankers in this study, converting
52.2% of the correct poses it finds into a first-ranked pose, above Glide SP;
what it does less well is find them. A set of eight complexes of one quadruplex
cannot distinguish a program that ranks well from one that searches well,
because at that size almost everything found is also ranked.

What the mis-ranked pose turns out to *be* narrows the problem further. §3.8
classifies the top-ranked pose of every ranking failure, and 38% of them are
the deposited pose reversed end for end: the ligand on the correct face, in
the correct plane, pointing the wrong way. That description is measured rather
than inferred — the centroid moves a median of 1.68 Å and only 0.31 Å of that
along the channel axis, the ligand planes differ by 6°, and 63 of the 65 are
on the same tetrad face. Against a baseline that excludes the correct pose
from the pool, the functions show **no established preference** for the
reversed orientation. That is the right way round for the argument: this is
not a function being actively misled towards the wrong orientation, it is one
that does not register the difference at all, and indifference between a pose
and its reverse is enough to lose about half of the pairs it is offered. That is a
more tractable deficiency than general inaccuracy. A ligand stacked on a
terminal tetrad presents a similar face to the quadruplex either way round,
and what separates the two orientations is where its substituents fall against
the grooves and the loops — directional information that a function built for
a buried protein pocket has little reason to weight heavily. It also means
some of the accuracy §3.2 shows being discarded is recoverable without any
improvement in sampling, because the correct pose is already in the pool and
only the choice between it and its reverse is being made badly.

### The difficulty belongs to the complexes

Sixty-four of 206 instances are solved by none of the five independent
programs, even allowing ten poses. Whatever is wrong is not a property of any
one program's search or function, since five independently developed searches
and five independently calibrated functions all fail on the same near-third of
the set. Adding DOCK 6 to the four-program comparison rescued 7 of the 71 that
had defeated all four — a real contribution, and a small one against what is
left. Dickerhoff et al. anticipated this when they observed that their scoring
functions "were never trained against G4 DNA systems" and predicted that "the
challenge could be greater with more complex non-parallel G4 structures".

We would put the point more strongly: a benchmark whose hard cases are shared
across programs is measuring the target class, and it is therefore reusable in
a way a program comparison is not. The 64 are released as a defined hard set.
Our clean-versus-flagged analysis gives a partial account of what makes them
hard — metal-containing ligands, absent channel cations and ambiguous
references cost Glide SP 29 percentage points — but it is an association
measured on pre-specified flags, not a mechanism, and the decision to look
along those flags was taken after the headline was known.

§3.6 says something sharper, and it is the result we would most like to see
tested elsewhere. Difficulty follows the quadruplex more closely than the
ligand: two instances of the same sequence agree on how many programs solve
them far more than chance allows, two instances of the same ligand do not,
and the first holds when the pairs are forced to come from different
depositions.

That is a statement about ligand identity, and §3.7 keeps it from becoming a
statement about ligands in general. Two continuous properties — size and
flexibility — predict difficulty on their own (ρ = −0.42 and −0.40), so the
ligand is not irrelevant; what the paired design shows is that knowing *which*
ligand you hold tells you less than knowing which quadruplex you are docking
into. Both readings point the same way for effort: a scoring function
retrained on quadruplex–ligand affinities addresses the half where our data
finds less of the variance, while the receptor half — the channel cations,
the groove geometry, the electrostatics of a tetrad face — is where more of
it lives. We state it as a result about this benchmark, not a law: the 167
instances all five programs answered span 50 sequences and 70 ligands, which
is enough to separate the two effects here and not enough to say how either
behaves outside the PDB's sampling of quadruplex folds.

### What the disagreement between programs means

The five programs' top poses are collectively right about twice as often as the
best one of them alone: 44.3% against 22.2%. Information that would nearly
double accuracy is present and distributed across programs. We find no way to
use it. A 3-of-5 majority performs at 13.2%, far worse than Glide SP by itself,
because agreement between programs is not evidence of correctness here — they
agree chiefly when they are all wrong, which is what one expects if they share
a systematic bias inherited from a common training domain. The union figure is
an oracle and we report it as such: it sizes the prize rather than claiming it.
We think it is the strongest available argument that the limitation is in the
scoring functions as a class rather than in any one of them, and the clearest
target for a quadruplex-specific function or a learned pose selector.

### What the reproducibility result means for the existing literature

Glide, RxDock and DOCK 6 return bit-identical results on re-running. The Vina
family does not: across three passes with a fixed seed on one core, 19 of 200
instances gave an unstable answer and 57 rows differed on every pass.
Aggregate rates move by at most one point, so published *rates* are safe, but a
published *pose* for a single complex from a single Vina run is not a stable
observation. A large part of the quadruplex docking literature consists of
exactly that: one Vina run against one target, with the resulting pose
interpreted structurally. Those interpretations should be read as one draw from
a distribution. This is a methodological point rather than an accusation, and
it has an easy remedy — report replicate runs, which costs almost nothing.

### How this should change practice

1. **Report best-of-N as well as top-1.** They measure different components and
   the gap between them is the actionable quantity. A paper reporting only
   top-1 cannot distinguish a search failure from a ranking failure.
2. **Do not treat a top-1 pose as a structural result.** At 21% accuracy on the
   best setting, the prior against any individual docked quadruplex pose being
   correct is roughly four to one.
3. **Re-run stochastic docking and report the spread.** One in eleven complexes
   will not give the same answer twice.
4. **Expect no benefit from nucleic-acid mode, and none from Glide XP over SP.**
5. **Work on scoring.** The search is already finding the answer about twice as
   often as the function recognises it.

### What this work does not show

Nothing here concerns affinity prediction or virtual screening enrichment; pose
recovery and ranking a library are different tasks and a program may be good at
one and poor at the other. Nothing here tests machine-learned docking or any
program version released after those tested, and the DOCK 6 GB/SA arm tests
rescoring, not the GB/SA-driven search the 2021 study used. The benchmark is
self-docking — each ligand is docked back into its own cognate structure —
which is the easier problem and an upper bound on cross-docking performance.
And a correct RMSD is not a correct binding model: we did not test physical
plausibility of the poses in the manner of PoseBusters (Buttenschoen et al., 2024),
so a pose counted as
recovered here may still be chemically unreasonable in ways RMSD does not see.

## 5. Limitations

Stated in full, and each is in the repository record:

1. Three entries (`26JR`, `6PNK`, `7QVQ`) fail the preparation check for real
   atom loss.
2. Receptors are dry; all waters were deleted. Quadruplex grooves are
   water-mediated binders and this is a real simplification.
3. Six instances cannot be docked by AutoDock atom typing at all (no Sr, Ba or
   Tl types).
4. Two covalent complexes were docked non-covalently.
5. Fourteen instances have no channel cation; kept and reported apart.
6. Everything was run on one machine, with one build of each program.
7. The metal-bond scoring rule can only lower an RMSD (§2.4), and the direction
   of every affected figure is therefore favourable.
8. Uncorrected pairwise comparisons; the count and the reasoning are in §2.6.
9. Pose recovery is not affinity. A program that places ligands well may still
   rank a library badly, and vice versa.
10. **The DOCK 6 GB/SA arm rescores; it does not search.** The prior
    systematic evaluation drove its search with the solvation model, which is
    the stronger intervention, so our null result for GB/SA (§2.3) does not
    contradict their positive one and should not be read as doing so. A
    primary GB/SA search was attempted here and produced no pose.
11. **Topology is not annotated.** PDB titles name a topology for only 43 of
    the 123 entries — counting any title that says parallel, antiparallel or
    hybrid, plus `2MB3`, which gives its fold as (3+1) rather than by name. So
    although all three classes are represented, we cannot report success by
    topology — the breakdown the 2021 study specifically predicted would
    matter.
12. **Self-docking only.** Each ligand is docked into its own cognate
    structure, which is the easier problem; cross-docking performance will be
    lower.
13. **The receptor-versus-ligand result is observational (§3.6).** The design
    is crossed but unbalanced — 269 same-quadruplex pairs against 218
    same-ligand pairs, drawn from whatever the PDB happens to hold — and two
    entries are called the same quadruplex when their chain sequences match,
    which is a proxy for the fold rather than the fold itself. A sequence can
    adopt more than one topology, and the comparison does not detect that.
    The null for the ligand half is also a null from 218 pairs, not evidence
    of no effect.
14. **The reversal classification covers four arms, and no preference is
    established (§3.8).** A pose is read as reversed when the correlation
    between an atom's position along the ligand's long axis in the deposited
    and the docked pose falls below -0.8. The threshold is now supported by a
    sensitivity analysis (59, 65 and 68 reversals at -0.9, -0.8 and -0.7) and
    the geometry of the 65 is measured rather than assumed, but three limits
    remain. The intermediate band is a heterogeneous remainder rather than a
    third class -- it holds 20 of Vina's 36 failures. The comparison assumes
    each program writes poses in the input ligand's atom order, which was
    confirmed for the exemplar but not row by row. And it covers the four arms
    whose top-ranked pose could be read from their own output, not all eleven,
    so the reversal rate is a property of those four. On the statistics, once
    the correct pose is removed from the baseline pool no preference for the
    reversed orientation is established at any clustering level, and §3.8
    reports none; what the section establishes is what the mis-ranked pose
    *is*, not that scoring is drawn to it.
15. **The ligand-descriptor result is correlational (§3.7).** Size and
    flexibility are measured on the deposited ligand and correlated with how
    many programs recover it; nothing here establishes that either causes the
    failure, and both could stand for something unmeasured, such as the kind
    of quadruplex that happens to bind large flexible ligands. Binding mode
    is worse placed still: it barely varies within a quadruplex, so it cannot
    be separated from the receptor effect of §3.6 on any set built this way,
    and its p-value of 0.410 reflects that confound rather than an absence of
    effect. The descriptors are also computed from the crystallographic
    conformer, not from a free-ligand ensemble, so the rotatable-bond count
    is a property of the molecule while the planarity is a property of the
    bound pose. Finally, the analysis runs on 136 of the 167 instances all
    five programs answered: the other 31 are those whose tetrad stack could
    not be resolved from the receptor, which the script declines to guess at.
    A structure whose stack is hard to resolve is plausibly an unusual one,
    so this subset is not a random sample and the correlations are strictly
    properties of the 136.
16. **Clustering uses sequence as a proxy for the fold (§2.6).** Resampling
    whole quadruplex sequences is more conservative than resampling
    instances, but two entries with different sequences can adopt the same
    topology and are treated as independent here, so the clustered intervals
    are still narrower than a fold-level analysis would give. Going the other
    way, one sequence can adopt more than one topology, and those instances
    are pooled.
17. **No physical-validity filter.** Poses were not checked for internal
    geometry, clashes or stereochemistry in the manner of PoseBusters
    (Buttenschoen et al., 2024), so a
    pose counted as recovered on RMSD may be chemically unreasonable. Recent
    protein–ligand benchmarking treats this as mandatory and our success rates
    should be read as upper bounds for that reason.

18. **Retained poses are not all generated poses (§3.2).** Every program here
    uses its scoring function inside the search as well as after it, to steer
    optimisation, prune conformers, cluster and decide which ten poses are
    written out. A correct pose may therefore have been built and dropped on
    score before it reached us. What §3.2 measures is the loss at the final
    ranking of the retained poses; the "never retained" column is not a clean
    measure of search failure, and we cannot say how much of it scoring
    caused. Settling this needs re-docking at 20, 50 and 100 retained poses on
    at least a representative subset, which we did not run. For the same
    reason the paper says *retained-pose recovery* and *final ranking* where it
    means the quantities measured, and reserves *sampling* and *scoring* for
    the mechanisms.

19. **Five programs, four engines (§2.3).** Vina and Vinardo are distinct
    scoring functions sharing smina's search, so where a count of five
    programs is used — §3.3's unsolved set and §3.4's consensus — the two
    contribute independent *rankings* but not independent *searches*. A pose
    both retain is one search finding it, not two. The 64-instance hard set is
    therefore slightly more pessimistic than a five-engine count would make it,
    and §3.4's consensus ceiling slightly more optimistic.

20. **The fold is annotated but the set cannot test it (§3.9).** Topology is
    now derived from coordinates for 67 of the 82 entries behind the
    five-program analysis set, and agrees with all 22 deposited titles that
    state a class. Three things still limit it. Fifteen entries do not
    resolve, and they are not a random fifteen -- they average more tetrad
    layers than the rest, so the unresolved group is enriched in the larger
    and more unusual structures. The per-class difficulty spread of 1.37
    programs does not survive clustering by sequence (p = 0.13), and with
    three classes over 31 sequences, 38 of 67 entries parallel, and the
    parallel class dominated by human-telomeric and *MYC* crystal forms, fold
    is confounded with deposition era, crystal form and ligand chemotype.
    Molecularity, tetrad count and channel cation are recorded in
    `topology.tsv` but are not analysed here. Syn/anti glycosidic angles are
    not computed: tract direction is the definition the classes are named for,
    and a torsion profile would be a second and partly redundant line of
    evidence.

21. **Experimental reference uncertainty.** The set mixes X-ray and NMR
    references and scores against one model. §2.4 raises the cutoff for the 11
    instances whose NMR ensemble moves further than 2.0 Å, but crystallographic
    resolution, ligand occupancy and alternative conformations are not recorded
    and recovery is not reported by experimental method. For the reversal
    analysis in particular, an orientation we score as wrong may in some cases
    be compatible with the experimental restraints.

---

## 6. References

*(APA 7th edition. Every DOI was checked against the publisher's record or
Crossref rather than written from memory; §7 names the script that did it.)*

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

Sun, D., Thompson, B., Cathers, B. E., Salazar, M., Kerwin, S. M., Trent,
J. O., Jenkins, T. C., Neidle, S., & Hurley, L. H. (1997). Inhibition of human
telomerase by a G-quadruplex-interactive compound. *Journal of Medicinal
Chemistry*, *40*(14), 2113–2116. https://doi.org/10.1021/jm970199z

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

---

## Figures

**Figure 1.** What the search finds, and what the function ranks first. Pale
bar: a correct pose among the ten generated. Dark bar: that pose ranked first.
The unfilled remainder of each bar is accuracy lost at the ranking step alone.
n = 178 to 206 per arm; each arm scored only on the instances it answered.

**Figure 2.** Recovery at every cutoff, not just 2.0 A. Solid: best of ten
poses. Dashed: the pose ranked first. The vertical gap between a pair is that
program's ranking loss, at any cutoff. The five independent programs, on the
instances each answered. A single cutoff throughout; the headline rates raise
it for 11 symmetric ligands, worth about a point.

**Figure 3.** Agreement on the hard cases, five independent programs.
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
five independent programs only, and 7 of those 64 fall to another arm.

**Figure 5.** Flagged complexes cost Glide SP 29 points, most arms nothing.
Best-of-10 recovery on clean complexes (upper) against flagged ones (lower).
Flags are metal, no channel cation, ambiguous reference, assembly,
multi-position, covalent. Left number clean, right flagged. A negative drop means
the arm did better on flagged complexes.

**Figure 6.** Difficulty follows the quadruplex, not the ligand. Mean
difference between two instances in how many of five programs solve them.
Lower means the two agree. Same-quadruplex pairs are from different PDB
entries, so no shared experiment explains their agreement. Permutation test,
10 000 shuffles of difficulty across instances with the design fixed.

**Figure 7.** A ranking failure is often the ligand laid down backwards.
Across Glide SP, Glide XP, Vina and RxDock, 65 of 173 ranking failures (38%)
place the ligand on the correct face but end for end. Flips are 29% of all
poses generated, so scoring favours them only slightly on that baseline (p =
0.010 resampling the 110 complexes), and not at all once the correct pose is
taken out of the pool: the rate rises to 33% and p to 0.153. In the 65
reversals the centroid moves a median 1.68 A, 0.31 A of it along the channel
axis, and 63 of 65 stay on the deposited tetrad face. Potassium in purple.
Both complexes are unflagged, so neither can be dismissed as a broken entry.
In A all ten generated poses lie on the same face as the deposited ligand;
the top-ranked one is reversed within it.

---

## 7. Data and code availability

Everything is public at **https://github.com/neeldas44/quadbind**: the curated
set, all preparation and docking drivers, the scored table, three independent
Smina passes, the input hash manifest, `figures.py` and the figure-verification
script. `python3 verify_doc.py` re-derives every numeric claim in the results
from the scored tables and exits non-zero on any mismatch; `python3 flags.py
--check` does the same for the 147 structural flags, and `python3 figures.py`
regenerates the figures from those same tables.

Code is MIT licensed, the curated set and derived tables CC BY 4.0. The release
used for this manuscript is archived at Zenodo:

> Das, S. *QuadBind: a curated structural benchmark of G-quadruplex–ligand
> complexes*, v1.0.0. Zenodo, 2026. DOI: **10.5281/zenodo.25662846**

That is the version DOI and resolves to the exact state of the data behind
every number reported here. The concept DOI **10.5281/zenodo.25662845** always
resolves to the most recent version and is the one to cite for the benchmark in
general.

Figures 1 to 6 are written by `figures.py` directly from `pose_rmsd.tsv`,
`flags.tsv`, `triage.tsv` and `flips.tsv`, the same tables `verify_doc.py`
checks, so a figure cannot drift from the text. Figure 7 adds two panels
rendered from the deposited and docked coordinates by `structfig.py` through
PyMOL, which `figures.py` lays out; the rendered panels travel inside
`fig7.svg`, so the figure rebuilds without PyMOL installed. The captions
are written from `captions.tsv`, which `figures.py` emits as it draws, so a
caption cannot describe something its figure does not show. The figures carry
no titles of their own: `svg2pdf.py` writes vector PDFs at 170 mm for
submission and 300 dpi PNGs for the manuscript file.

Publisher PDFs, their supplementary files and text extracted from them are
deliberately absent from the repository and were never committed to it. The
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
  in §3.6, and the sequence-clustered reversal count in §3.8 under the
  generous baseline that §3.8 goes on to reject. All three are correct and
  none is the other. **The Abstract's 0.027 is §3.6's**, and its reversal
  figure is now 0.15. Before merging or moving any of them, check which one
  you are holding; this collision is how the §3.1 error survived once already.
