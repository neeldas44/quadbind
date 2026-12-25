# QuadBind: a curated structural benchmark shows that quadruplex docking is limited by scoring, not sampling

**Draft 1, 25 December 2026.** Numbers in this draft are generated from
`pose_rmsd.tsv` and checked by `python3 verify_doc.py`; none is typed by hand.
Author list, affiliations and acknowledgements are deliberately left blank.

Target: *Briefings in Bioinformatics*; alternatives JCIM, *Biophysical Journal*,
JCTC, *Structure*.

---

## Abstract

*(~230 words; written last, revised first.)*

G-quadruplexes are an established drug target, and essentially every reported
quadruplex ligand has been posed, rationalised or designed with molecular
docking. The programs doing that work were parameterised on protein–ligand
complexes, and no systematic test of them on quadruplexes exists. We assembled
**QuadBind**, a curated set of **206 quadruplex–ligand binding instances from
123 PDB entries covering 77 distinct ligands**, prepared uniformly and
re-docked with four programs under nine parameter settings: Glide SP and XP
with and without nucleic-acid mode, RxDock, and AutoDock Vina and Vinardo in
two search volumes.

All nine perform poorly. The best top-1 pose recovery is **20.8%** (Glide SP)
and the best best-of-10 recovery **48.1%** (RxDock); on paired tests the top
six settings are not separable at top-1. The informative result is the gap
between the two metrics: **no setting ranks first more than 58% of the correct
poses it generated, and the two best settings rank 47% and 32%.** The limiting
step is the scoring function, not the conformational search. Consistent with
this, **71 of 206 complexes (34.5%) are not solved by any program even at
best-of-10**, while the union of the four programs' top poses is correct for
39.3% against 21.4% for the best single program — information that no
majority-vote consensus can recover (7.5%).

We also report that Vina-family results are **not reproducible per complex**
across identical re-runs, while Glide and RxDock are exactly reproducible.

---

## 1. Introduction

*(To write. The argument, in order:)*

1. Quadruplexes as a target: prevalence, the ligand literature, the fact that
   structure-based design is routine here.
2. Docking programs are protein-trained. Nucleic acids differ in the ways that
   matter to a scoring function: backbone charge density, a stacked aromatic
   binding surface rather than an enclosed pocket, ordered monovalent cations
   in the binding site, and ligands that are frequently cationic and planar.
3. What has and has not been tested. Prior work is either single-target, or
   uses affinity correlation rather than pose recovery, or does not re-prepare
   the structures uniformly. State precisely what is missing: a pose-recovery
   benchmark over the whole deposited set, with the preparation held constant.
4. What this paper provides: the curated set, the nine-arm comparison, and
   three results that are about the field rather than a league table.

**Framing to keep:** the paper's value is not "program X wins". It is that the
whole field's instrument is mis-calibrated in a specific, diagnosable way, and
that there is now a defined hard set to work against.

---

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
§3.6.

### 2.2 Preparation

All receptors and ligands were prepared once, identically, and every arm docks
the same files; the inputs are hash-frozen (`inputs.sha256`, 2842 files plus
four program versions) and every docking entry point verifies the manifest
before running.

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

Nine arms, four programs:

| program | arms |
|---|---|
| Glide (2025-3) | SP, SP + `NUCLEIC_ACID_MODE`, XP, XP + `NUCLEIC_ACID_MODE` |
| RxDock (2013.1.1) | default |
| smina / AutoDock Vina 1.1.2 lineage | Vina and Vinardo scoring, in two search volumes |

Ten poses per ligand in every arm, so top-1 and best-of-10 are comparable
across programs. Grid and cavity definitions are centred on the reference
ligand. The two Smina volumes test whether a larger search box advantages the
Vina family: the "tight" arms use Glide's box verbatim. All runs are
single-threaded with a fixed seed where the program accepts one.

### 2.4 Scoring

Pose recovery is symmetry-corrected heavy-atom RMSD to the deposited ligand,
computed in place — no superposition — with OpenBabel `obrms`. A pose counts
as recovered below 2.0 Å. For 11 instances whose ligand has a symmetry axis
that makes 2.0 Å unreasonably strict the cutoff is raised, by a rule fixed in
advance of scoring.

**Metal coordination.** Metal–ligand bonds are removed from the reference and
from every pose before comparison. This is not cosmetic: a pose's metal bonds
would otherwise be re-derived from its own coordinates against a distance
threshold while the reference's were fixed at preparation, so for ligands whose
donors sit near that threshold no single reference matches every pose, and
11 of 1730 rows were unscoreable for that reason alone. Removing every bond
that touches a metal makes both sides identical in treatment. The metal atom is
retained and still contributes to the RMSD. **This change can only lower an
RMSD, never raise one** — removing bonds enlarges the set of graph matchings
available to `obrms`, which returns the minimum over that set — and it is
therefore reported with its direction stated: of the 20 affected rows, all 20
improved. Instances with no metal are bit-identical under the two rules
(0 of 143 moved). The previous rule remains available
(`METAL_RULE=repair`) and reproduces the earlier table exactly.

### 2.5 Statistics

Arms are compared pairwise on the instances both answered, with an exact
two-sided binomial test on the discordant pairs (McNemar's test without the
chi-squared approximation, the discordant counts being 12–59). Twenty
comparisons are reported without multiplicity correction; p-values near 0.05
are treated as describing the data rather than establishing a difference, and
one such verdict is explicitly withdrawn in §3.5.

---

## 3. Results

### 3.1 All nine settings perform poorly, and most are not separable

| program | setting | n | top-1 | best-of-10 |
|---|---|---:|---:|---:|
| Glide | SP | 178 | **20.8%** | 44.4% |
| Glide | SP + nucleic-acid mode | 178 | 20.2% | 43.3% |
| Glide | XP | 184 | 16.8% | 33.7% |
| Glide | XP + nucleic-acid mode | 184 | 19.0% | 32.6% |
| RxDock | default | 206 | 15.5% | **48.1%** |
| smina | Vinardo | 200 | 14.0% | 32.0% |
| smina | Vinardo, Glide's box | 200 | 10.0% | 31.0% |
| smina | Vina | 200 | 11.5% | 29.5% |
| smina | Vina, Glide's box | 200 | 9.0% | 27.5% |

Paired, nothing in the study is significantly better than Glide SP or RxDock on
best-of-10, and the two are not separable from each other (27:30 discordant,
p = 0.791). On top-1 the top six settings are mutually inseparable. **The
apparent ranking is, for most of the table, not a ranking.**

Two negative results worth stating plainly. Glide's `NUCLEIC_ACID_MODE`, the
one setting in the study designed for this target class, changes nothing
(SP vs SP+NA p = 0.791; XP vs XP+NA p = 0.845). And Glide XP, the more
expensive and nominally more accurate mode, is **significantly worse** than SP
on best-of-10 (31:12, p = 0.005).

### 3.2 The limiting step is scoring, not sampling

*(Lead result. Table from `analyse.py`; see RESULTS.md §"Scoring is the
bottleneck".)* Best-of-10 is what the search found; top-1 is what the function
ranked. **No setting ranks first more than 58.3% of the correct poses it
already generated.** Glide SP ranks 46.8%, RxDock 32.3%. RxDock finds a correct
pose for nearly half the benchmark and puts it first for one complex in six.

This also decomposes the SP/RxDock tie into two different claims: they are tied
on best-of-10 because the searches are comparable; SP's top-1 advantage is its
function ranking better, RxDock's best-of-10 edge is its search finding more.

### 3.3 A third of the benchmark defeats every program

Over the four independent programs, **71 of 206 instances (34.5%) are not
solved by any, even at best-of-10**, and only 20 (9.7%) by all four. The
difficulty is a property of the complexes, not the software. These 71 are a
defined, reusable hard set.

### 3.4 The programs disagree usefully, and consensus cannot exploit it

On the 173 instances all four answered, the union of their top poses is correct
for **39.3%** against **21.4%** for the best single program. A 3-of-4 majority
is correct for **7.5%** — far worse than Glide SP alone, because the programs
agree mainly when they are all wrong. The union is an oracle, reported as the
size of the prize and as an explicit negative result on naive consensus.

### 3.5 Difficulty tracks identifiable structural features

65 of 210 instances carry at least one pre-specified flag (metal complex, no
channel cation, ambiguous reference, assembly required, ligand modelled in more
than one position, covalent); 63 of these survive into the 206-instance scored
benchmark. Best-of-10 on the two subsets:

| arm | clean | flagged |
|---|---:|---:|
| Glide SP | 53.2% (n=124) | 24.1% (n=54) |
| RxDock | 49.0% (n=143) | 46.0% (n=63) |

**Glide SP loses 29 points between the subsets; RxDock loses three.** The
headline tie is therefore two opposite effects cancelling: SP beats RxDock on
clean complexes at top-1 (25:8, p = 0.005), RxDock beats SP on flagged ones at
best-of-10 (4:13, p = 0.049). *Caveat to keep in the text:* the flags were
defined before docking, but the decision to analyse along them was taken after
the headline was seen.

*(Withdrawn:* RxDock over Vinardo on flagged complexes was significant under
the earlier metal-bond rule (17:6, p = 0.035) and is not under the current one
(16:6, p = 0.052). One instance moved it. It is reported as not a difference.)

### 3.6 Robustness

- **Exclusions.** Over all 210 against the 206 benchmark, no figure moves more
  than 1.2 points and the best-of-10 ordering is identical.
- **Reproducibility.** Glide and RxDock are exactly reproducible: 738 Glide
  pose files byte-identical across two independent runs, RxDock identical in
  all coordinates and score fields. **Vina-family results are not**: over three
  passes with a fixed seed and one CPU, 73 of 800 rows moved and 19 of 200
  instances (9.5%) gave an unstable answer, 57 rows giving a different value
  every pass. Aggregate rates move by at most 1.0 point, so published rates are
  safe to ±1 point, but **no single Vina-family pose comparison should be cited
  as a fact about a complex from one run** — a point that applies to much of the
  existing literature.

---

## 4. Discussion

*(To write. The claims to make, in order:)*

1. **The field is optimising the wrong component.** Quadruplex docking papers
   report top-1 rates and tune search settings. The data say the search already
   finds the answer about twice as often as the function ranks it. Scoring-
   function work on nucleic-acid-specific terms — stacking, cation-mediated
   contacts, backbone electrostatics — is where the available gain is.
2. **Published single-run Vina results are weaker evidence than they appear.**
   One complex in eleven does not survive a re-run.
3. **Nucleic-acid mode does not do what its name suggests**, at least for
   pose recovery on this target class.
4. **The hard set is the contribution that outlives the comparison.** 71
   complexes no current program solves, with their structural features
   annotated.
5. **What this does not show**: nothing about affinity ranking, virtual
   screening enrichment, or any program released after the versions tested.

---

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
8. Twenty uncorrected pairwise comparisons.
9. Pose recovery is not affinity. A program that places ligands well may still
   rank a library badly, and vice versa.

---

## 6. Data and code availability

The curated set, all preparation and docking drivers, the scored table, three
independent Smina passes, the input hash manifest and the figure-verification
script are in the project repository. `python3 verify_doc.py` re-derives every
numeric claim in the results from the scored tables and exits non-zero on any
mismatch.

---

## Writing notes, not for the manuscript

- Abstract is drafted; introduction and discussion are outlines, methods and
  results are drafted from verified numbers.
- Figures not yet made. The three that matter: (1) top-1 vs best-of-10 per arm,
  as a slope chart, which is the scoring-vs-sampling result in one picture;
  (2) the solved-by-k histogram; (3) clean vs flagged per arm.
- Every number here is reproduced by `verify_doc.py`. Do not hand-edit a figure
  in this file; change the data or the script and re-run.
