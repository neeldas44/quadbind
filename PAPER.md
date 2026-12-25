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
complexes. The one systematic test of them on quadruplexes
[Dickerhoff et al., *Int. J. Mol. Sci.* **2021**, 22, 10801] used eight
complexes of a single quadruplex, concluded that accuracy is limited by
scoring rather than sampling, and called for a larger set. We assembled
**QuadBind**, a curated set of **206 quadruplex–ligand binding instances from
123 PDB entries covering 77 distinct ligands**, prepared uniformly and
re-docked with four programs under nine parameter settings: Glide SP and XP
with and without nucleic-acid mode, RxDock, and AutoDock Vina and Vinardo in
two search volumes.

All nine perform poorly. The best top-1 pose recovery is **20.8%** (Glide SP)
and the best best-of-10 recovery **48.1%** (RxDock); on paired tests the top
six settings are not separable at top-1. The informative result is the gap
between the two metrics: **no setting ranks first more than 58% of the correct
poses it generated, and the two best settings rank 47% and 32%.** This
**confirms and quantifies** the 2021 inference on a set 26 times larger, across
123 quadruplexes rather than one and under a stricter cutoff, and supplies the
statistical test the earlier counts could not support. Consistent with
this, **71 of 206 complexes (34.5%) are not solved by any program even at
best-of-10**, while the union of the four programs' top poses is correct for
39.3% against 21.4% for the best single program — information that no
majority-vote consensus can recover (7.5%).

We also report that Vina-family results are **not reproducible per complex**
across identical re-runs, while Glide and RxDock are exactly reproducible.

---

## 1. Introduction

G-quadruplexes are four-stranded nucleic acid structures formed by stacked
guanine tetrads and stabilised by monovalent cations held in a central channel.
They occur in telomeric repeats and in the promoters of oncogenes including
*MYC*, *KIT* and *BCL2*, and the case for targeting them pharmacologically is
now two decades old. Several hundred quadruplex-binding small molecules have
been reported, and the structural basis for that binding is, in the great
majority of cases, a docked model rather than an experimental structure: the
Protein Data Bank holds on the order of a hundred quadruplex–ligand complexes
against a ligand literature an order of magnitude larger.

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

The question has been asked once, carefully. Dickerhoff, Warnecke, Wang, Deng
and Yang [*Int. J. Mol. Sci.* **2021**, 22, 10801] performed what they describe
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
identically, and re-dock them under nine settings of four programs. Against the
2021 study this is:

| | Dickerhoff et al. 2021 | this work |
|---|---|---|
| binding instances | 8 | **206** |
| distinct quadruplexes | 1 (MycG4) | **123 PDB entries** |
| distinct ligands | 4 | **77** |
| topologies | parallel only | parallel, hybrid and antiparallel all presentⁱ |
| experimental method | NMR, first model | X-ray and NMR |
| success cutoff | 2.5 Å | **2.0 Å** (stricter) |
| statistical test | none | paired exact binomial |
| replicate runs | triplicate (Vina only) | three passes, all stochastic arms |

ⁱ By PDB entry title, at least 25 parallel, 15 hybrid and 2 antiparallel. The
remaining 81 entries name no topology in their title and we did not annotate
topology systematically, so we can report that all three classes are
represented but not a per-topology success rate (see Limitations).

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

Three results follow that the earlier set could not have produced. The
difficulty is concentrated in the complexes rather than the programs: a third
of the benchmark is unsolved by every program tested. The programs disagree far
more than their similar success rates suggest, leaving a large gap between the
best single program and the union of all of them — which, we show, no simple
consensus can close. And one widely used program family does not return the
same answer twice on the same input, which bears directly on how the existing
literature's single-run results should be read.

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

### The 2021 conclusion was right, and it is now measured

The central result of this work is a confirmation. Dickerhoff et al. inferred
from eight complexes that quadruplex docking is limited by scoring rather than
sampling; on 206 instances, nine settings and four programs, it is. We think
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

This is consistent with the one mechanistic result in the 2021 study that we
did not reproduce and could not: GB/SA rescoring raised DOCK 6's top-1 rate
from 37.5% to 50% on their eight complexes. Physics-based rescoring acting on
an unchanged pose set is exactly the intervention our analysis predicts should
work, and their observation is the best existing evidence that it does. Testing
it at this scale is the obvious next experiment and we have not run it.

### Why the ranking is mostly not a ranking

Nine settings produce nine numbers, and six of them cannot be told apart at
top-1. This is worth stating plainly because the literature does not usually
state it: papers report the program they used and its success rate, and a
reader infers that the choice mattered. On this benchmark, for top-1 pose
recovery, the choice among Glide SP, Glide SP+NA, Glide XP, Glide XP+NA, RxDock
and Vinardo is not supported by the data. Two settings that *are* distinguishable
are worth noting for opposite reasons: Glide XP is significantly **worse** than
Glide SP on best-of-10 despite being the more expensive and nominally more
accurate mode, and Glide's `NUCLEIC_ACID_MODE` — the only setting in the study
designed for this target class — changes nothing at all.

Our per-program figures are broadly consistent with the 2021 study where they
overlap, within what eight complexes can resolve. Their Glide SP top-1 was
12.5% against our 20.8%, their RxDock 25% against our 15.5%, their Vina 12.5%
against our 11.5%; at n = 8, one complex is 12.5 points, so none of these
differences is meaningful. We note that DOCK 6, the best performer in their
study, is absent from ours, and we therefore cannot say whether the program
that won the small comparison also wins the large one. That is a real gap, not
a quibble, and we state it as a limitation rather than a direction for others.

### The difficulty belongs to the complexes

Seventy-one of 206 instances are solved by none of the four independent
programs, even allowing ten poses. Whatever is wrong is not a property of any
one program's search or function, since four independently developed searches
and four independently calibrated functions all fail on the same third of the
set. Dickerhoff et al. anticipated this when they observed that their scoring
functions "were never trained against G4 DNA systems" and predicted that "the
challenge could be greater with more complex non-parallel G4 structures".

We would put the point more strongly: a benchmark whose hard cases are shared
across programs is measuring the target class, and it is therefore reusable in
a way a program comparison is not. The 71 are released as a defined hard set.
Our clean-versus-flagged analysis gives a partial account of what makes them
hard — metal-containing ligands, absent channel cations and ambiguous
references cost Glide SP 29 percentage points — but it is an association
measured on pre-specified flags, not a mechanism, and the decision to look
along those flags was taken after the headline was known.

### What the disagreement between programs means

The four programs' top poses are collectively right about twice as often as the
best one of them alone: 39.3% against 21.4%. Information that would nearly
double accuracy is present and distributed across programs. We find no way to
use it. A 3-of-4 majority performs at 7.5%, far worse than Glide SP by itself,
because agreement between programs is not evidence of correctness here — they
agree chiefly when they are all wrong, which is what one expects if they share
a systematic bias inherited from a common training domain. The union figure is
an oracle and we report it as such: it sizes the prize rather than claiming it.
We think it is the strongest available argument that the limitation is in the
scoring functions as a class rather than in any one of them, and the clearest
target for a quadruplex-specific function or a learned pose selector.

### What the reproducibility result means for the existing literature

Glide and RxDock return bit-identical results on re-running. The Vina family
does not: across three passes with a fixed seed on one core, 19 of 200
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
one and poor at the other. Nothing here tests DOCK 6, machine-learned docking,
or any program version released after those tested. The benchmark is
self-docking — each ligand is docked back into its own cognate structure —
which is the easier problem and an upper bound on cross-docking performance.
And a correct RMSD is not a correct binding model: we did not test physical
plausibility of the poses in the manner of PoseBusters, so a pose counted as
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
8. Twenty uncorrected pairwise comparisons.
9. Pose recovery is not affinity. A program that places ligands well may still
   rank a library badly, and vice versa.
10. **DOCK 6 is not tested.** It was the best performer in the only prior
    systematic evaluation, and its GB/SA rescoring gave the highest top-1 rate
    reported for any program on quadruplexes. Its absence here is the single
    largest gap in the comparison.
11. **Topology is not annotated.** PDB titles name a topology for only 42 of
    the 123 entries, so although all three classes are represented we cannot
    report success by topology — the breakdown the 2021 study specifically
    predicted would matter.
12. **Self-docking only.** Each ligand is docked into its own cognate
    structure, which is the easier problem; cross-docking performance will be
    lower.
13. **No physical-validity filter.** Poses were not checked for internal
    geometry, clashes or stereochemistry in the manner of PoseBusters, so a
    pose counted as recovered on RMSD may be chemically unreasonable. Recent
    protein–ligand benchmarking treats this as mandatory and our success rates
    should be read as upper bounds for that reason.

---

## 6. References

*(Minimal; to be completed in the journal's style. Only works cited in the text
so far are listed.)*

1. Dickerhoff, J.; Warnecke, K. R.; Wang, K.; Deng, N.; Yang, D. Evaluating
   Molecular Docking Software for Small Molecule Binding to G-Quadruplex DNA.
   *Int. J. Mol. Sci.* **2021**, *22* (19), 10801. DOI: 10.3390/ijms221910801.
   — The prior systematic evaluation; 8 complexes of MycG4; source of the
   sampling-versus-scoring inference this work tests.

*Still to cite, not yet collected:* the quadruplex biology and drug-target
literature for §1; G4LDB for the scale of the ligand literature; the program
papers for Glide, RxDock, AutoDock Vina and Vinardo; `obrms`/OpenBabel; and
PoseBusters for the validity-filtering point in §5.

## 7. Data and code availability

The curated set, all preparation and docking drivers, the scored table, three
independent Smina passes, the input hash manifest and the figure-verification
script are in the project repository. `python3 verify_doc.py` re-derives every
numeric claim in the results from the scored tables and exits non-zero on any
mismatch.

---

## Writing notes, not for the manuscript

- Abstract, introduction, methods, results, discussion and limitations are all
  drafted. Remaining prose work is the reference list and the biology framing
  in the first two paragraphs of §1.
- **The framing changed on 25 December.** The abstract originally claimed no
  systematic test of quadruplex docking existed. One does: Dickerhoff et al.
  2021, which reached our central conclusion on eight complexes and explicitly
  called for a larger set. The paper now presents itself as the confirmation
  and quantification of that result, which is what it is. Do not reintroduce a
  novelty claim for the sampling-versus-scoring finding.
- Figures not yet made. The three that matter: (1) top-1 vs best-of-10 per arm,
  as a slope chart, which is the scoring-vs-sampling result in one picture;
  (2) the solved-by-k histogram; (3) clean vs flagged per arm.
- Every number here is reproduced by `verify_doc.py`. Do not hand-edit a figure
  in this file; change the data or the script and re-run.
