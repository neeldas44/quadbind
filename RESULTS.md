## Headline

Eleven arms over a 206-instance benchmark, after the metal repair documented in
METALS.md, the two QC passes in QC.md and QC2.md, and the four DOCK 6 faults in
"What the DOCK 6 arms cost to get right" below.

| program | arm | n | top-1 /n | best-10 /n | top-1 /206 | best-10 /206 |
|---|---|---:|---:|---:|---:|---:|
| Glide | SP | 178 | **20.8%** | 44.4% | 18.0% | 38.3% |
| Glide | SP + nucleic-acid mode | 178 | 20.2% | 43.3% | 17.5% | 37.4% |
| Glide | XP | 184 | 16.8% | 33.7% | 15.0% | 30.1% |
| Glide | XP + nucleic-acid mode | 184 | 19.0% | 32.6% | 17.0% | 29.1% |
| RxDock | default | **206** | 15.5% | **48.1%** | 15.5% | **48.1%** |
| Smina | Vinardo | 200 | 14.0% | 32.0%* | 13.6% | 31.1% |
| Smina | Vinardo, Glide's box | 200 | 10.0%* | 31.0%* | 9.7% | 30.1% |
| Smina | Vina | 200 | 11.5%* | 29.5%* | 11.2% | 28.6% |
| Smina | Vina, Glide's box | 200 | 9.0% | 27.5%* | 8.7% | 26.7% |
| DOCK 6 | grid score, EEM charges | 199 | 18.1% | 34.7% | 17.5% | 33.5% |
| DOCK 6 | Hawkins GB/SA rescore | 196 | 16.8% | 34.2% | 16.0% | 32.5% |

\* **Smina only: this figure moved between runs.** The Smina arms are quoted as
replicate 1 of three passes; the ranges are in "How the Smina numbers are
quoted" below, and none is wider than one instance (0.5 points) in top-1 or two
instances (1.0 point) in best-of-10. The star is placed on the per-arm columns
only; the `/206` columns are the same hit counts over a fixed denominator, so
they move in step with the starred figure beside them. The Glide and RxDock
rows carry no star
because both were re-docked in full and reproduce exactly -- a measured
distinction, not an assumed one.

The two "Glide's box" arms test whether the search-volume difference was
handicapping Smina. It was not: see BOX.md. Matching Glide's box exactly makes
Smina no better and Vinardo significantly worse, so the loose box reported
above is the Vina family's **best** case, not a handicap.

On the 172 instances every arm answered: Glide SP 21.5% / 44.8%, RxDock
15.7% / 47.1%, XP+NA 19.8% / 33.1%, XP 17.4% / 33.7%, Vinardo 15.1% / 33.1%,
Vina 11.6% / 29.1%.

### What the differences actually are

Percentages this close on this many instances are not a ranking, so every
headline claim was tested pairwise on the instances both arms answered, with
an exact two-sided binomial test on the discordant pairs.

| comparison | best-of-10 | discordant | p | verdict |
|---|---|---:|---:|---|
| **Glide SP vs RxDock** | **79/178 vs 82/178** | 27 : 30 | **0.791** | **tied** |
| Glide SP vs Vinardo | 44.5% vs 32.9% | 39 : 19 | 0.012 | real |
| Glide SP vs Vina | 44.5% vs 28.9% | 43 : 16 | 0.001 | real |
| Glide SP vs Glide XP | 44.6% vs 33.9% | 31 : 12 | 0.005 | real |

On top-1, Glide SP leads RxDock 20.8% to 15.2% and Vinardo 21.4% to 15.0%, but
**neither gap is significant** (p = 0.174 and p = 0.117); only the gap over
Vina is (21.4% vs 11.6%, p = 0.009), and SP over XP is not (p = 0.215).

So, stated honestly:

1. **Glide SP and RxDock are indistinguishable on best-of-10** -- 79 hits
   against 82 out of the same 178 instances, 27 instances won one way and 30
   the other, p = 0.791. A free program matches a commercial one at
   recovering the crystal pose somewhere in ten. RxDock is nominally ahead
   now, where before the metal repair Glide SP was nominally ahead by one;
   the test could not separate them either way, which is the point.
2. **No arm exceeds ~22% top-1.** This is the central result and it is robust:
   four of the five pairwise top-1 comparisons cannot separate the programs
   from each other, because they are all poor.
3. **Nucleic-acid mode does nothing.** SP 20.8% vs SP+NA 20.2% (p = 1.000);
   XP 15.8% vs XP+NA 16.8% (p = 0.845). Glide's one setting named for nucleic
   acids does not measurably help on quadruplexes -- a useful negative result,
   and the comparison is clean: all 210 inputs differ only in that keyword.
4. **RxDock answers every instance.** 206 of 206, against Glide SP's 178. On
   the all-206 denominator it leads best-of-10 by ten points, which is a
   coverage result rather than a scoring one and should be reported as such.

### What the earlier versions of this table got wrong

Both previous rankings were artefacts, and neither should be cited:

- the first pass had RxDock ahead on best-of-10 because Glide XP and the free
  programs carried artefactual zeros from the metal faults;
- the metal-free subset then put Glide ahead, because removing 41 instances
  removed different things from different arms.

With the metal complexes repaired rather than removed, the two are tied. The
lesson for the paper is the one worth publishing: **this benchmark's ranking
moved twice under changes that had nothing to do with the scoring functions**
-- a grid parameter and a bond-perception bug.

## How these numbers were produced

**Program versions, as the machine reports them**, not as remembered:

| program | version |
|---|---|
| Schrodinger Suite | 2025-3, Build 131 |
| Smina | `smina-2017.11.9-0` (bioconda), AutoDock Vina 1.1.2 lineage |
| RxDock | `rxdock-2013.1.1_148c5bd1`, build `pl5321h8ddd9a4_3` (bioconda) |
| Open Babel | 3.2.1 |

Three earlier drafts of these documents cited "RxDock 0.1.0". Nothing on this
machine says that: the installed bioconda package reports `2013.1.1_148c5bd1`,
which is rDock's version lineage with the fork's commit appended, and the
binaries print no version at all. The 0.1.0 was an inference, and it has been
removed rather than restated. `freeze_inputs.py` now re-probes all four
versions on every run and refuses to dock if one has moved.


Numbers from `score_poses.py`, which writes `pose_rmsd.tsv`. RMSD is
symmetry-corrected (`obrms`) and **in place** -- no superposition, so these
compare the pose where the program put the ligand against the pose the
depositor found. Per-entry thresholds come from `dock/instances.tsv`.

All nine arms are finished runs over all 210 instances, of which 206 form the
benchmark after the exclusions below. Both Glide arms were rebuilt with the
corrected outer box (see "The box, which is my fault"); the first run is kept
in `diag/run1`.

**These are one clean pass, not an accreted history.** Every arm was re-docked
in a single run on 24 December from the inputs as they then stood -- the fault
an earlier draft of this document asked for and did not have. The one amendment
after it, `6LNZ` EL9, was applied with a guard that hashed all 210 prepared
ligands before and after and refused to re-dock if anything but EL9 had moved;
nothing had. The superseded directories are kept beside the live ones with a
`_pre20261224_1437` suffix.

## Why the per-arm `n` differs, and why that matters

A program asked for a pose and returning none has failed. Dividing hits by the
poses a program managed to produce rewards whichever program refuses the most
hard cases, so the headline table gives both denominators and the 171-instance
common subset alongside them.

Counted over all 206, RxDock leads best-of-10 at 48.1% against Glide SP's
38.3% -- largely because it answers every instance where Glide SP answers
178. A free program matching a commercial one is worth reporting; so is the
fact that the ranking depends on which denominator you choose, which is
precisely the methodological point a benchmark paper should make rather than
bury.

**XP has better coverage than SP and worse accuracy.** XP answers 184
instances to SP's 178, running Glide's legacy backend where SP runs the
optimized one, and is worse on both measures once it has: 15.8% / 32.6%
against 20.8% / 44.4%. Those are two separate facts and both belong in the
paper. Keeping the deprecated arm is what made either visible.

**Nothing reaches a quarter of entries correct on its first pose.** For
protein-ligand benchmarks Glide SP is usually quoted somewhere between 50% and
80% top-1 under 2 A. On quadruplexes it manages 20.8%, or 21.6% on the common
subset. That gap is the result this benchmark exists to measure, and it holds
for every program tested.

## Why each program declined entries

**Glide SP, 29 of 210 instances, no pose generated.** Not a receptor problem and not a
ligand problem. For `3R6R` the deposited pose scores −6.23 in place in the same
grid, so the site accommodates it; the deposited conformer still fails under
full sampling, so it is not a LigPrep artefact; `EXPANDED_SAMPLING` does not
help. XP — which runs Glide's legacy backend where SP runs the optimized one —
recovers some of them, but only two of the four tested, and the other two fail
with `NO GOOD POSES FOUND` rather than `ROUGH POSE REFINE FAILED`. So there are
at least two causes here and the backend explains part of it. Site burial is a
weak correlate (median 5.3 receptor contacts per ligand atom for failures
against 7.3 for successes) with heavily overlapping ranges, so it is not the
explanation.

**Smina, 6 instances.** AutoDock's atom-type table has no entry for the heavy
cations these structures use as K+ surrogates, nor for gold:

| instance | blocked by |
|---|---|
| `6H5R` ×4 | `Sr` in the receptor, `Au` in the ligand |
| `8D78` | `Ba` in the receptor |
| `8FHV` | `Tl` in the receptor |

Smina rejects the whole receptor on the first unknown type. Since Tl+, Sr2+ and
Ba2+ are deliberately chosen K+ mimics, substituting K+ would recover all six —
but that changes the receptor relative to the Glide arm. Decided: **report as a
limitation, do not substitute.** Every program is then judged on the structure
as deposited, and "Vina-family scoring has no parameters for the heavy cations
quadruplex crystallography actually uses" is a finding about the tool, not a
gap in the benchmark.

**RxDock: none.** It now answers all 210. Twelve instances first crashed it
with `SIGSEGV` inside `MdlFileSource::Parse()` -- a crash, not a refusal. The
cause is not size and not charge: an 80-heavy-atom ligand parses where a
52-atom one crashes, and one of the twelve is neutral. A round trip through
MOL2 and back launders whatever the parser trips on, and the molecule survives
intact -- `2HRI_POH_A26` returns 52 heavy atoms, 40 hydrogens, +6, identical to
what went in. `run_rxdock.sh` now retries that way automatically and reports
each recovery, so the workaround is in the pipeline rather than in someone's
notes.

## Three faults found and fixed getting here

Each would have produced a plausible-looking wrong answer rather than an error.

**Nine grids never built.** The depositions model a phosphorus with three bonds
— `OP1`, `OP2`, `O5'` — because the residue donating `O3'` is missing, either a
missing 5' residue or a chain break (`7OTB`, at residue 7). OPLS4 has no atom
type for three-coordinate neutral phosphorus. `fix_phosphate.py` deletes the
group and caps the `O5'`; all 210 grids now build and five of the nine dock.
Every affected group sits 9.3 A or further from its ligand.

**RxDock produced nothing at all, silently** (the first of two RxDock faults). RxDock reads V2000 MDL;
Schrodinger writes V3000, whose counts line is all zeros, so RxDock saw 210
ligands with no bonds and refused each one behind a `>/dev/null`. The run
exited 0 having written only cavity files. `prep/lig_v2000/` holds openbabel
conversions, verified against the originals for heavy-atom count and formal
charge on all 210. RxDock went from 0 to 210.

**`obrms` pairs files by index**, so one reference against ten poses scored
only the first. Every best-of-N figure above would otherwise have been the
top-1 figure under another name.

## What the DOCK 6 arms cost to get right, 26 December

Two arms were added: DOCK 6.13.1 grid score with EEM charges, and a Hawkins
GB/SA rescore of the grid arm's poses. Getting them to a state where their
numbers mean anything took four separate fixes, every one of which had been
producing confident wrong output rather than an error.

| fault | effect before the fix | how it was found |
|---|---|---|
| `sphere_selector` reads sphere coordinates with `%s` | site silently corrupted wherever a coordinate needs all ten columns; `26JR` found 0 spheres, `26JT` docked against a wrong site | 10 receptors have a coordinate past 100 A; a regression over 40 instances changed exactly those two |
| GB/SA input carried valueless keys dock6 had appended | the GB/SA arm produced **no pose at all**, on every instance, from the start | tried to validate the derived arm against the full arm and neither worked |
| openbabel writes an unparameterised metal as `*` | 38 of 199 EEM rows and 35 of 196 GB/SA rows scored `inf` -- every metal instance, all of which the other nine arms scored normally | the inf count was DOCK-6-only, which no scoring difference should produce |
| stale `M  ZBO` zero-order-bond records after stripping | 7 instances produced **no obrms output at all**, recorded as unscored; two were hits (0.35 A, 1.06 A) | they matched their reference in composition and bond count, so every atom-loss check passed them |
| openbabel renames an unparameterised atom, losing the element | 6 nitrogens of 5LS8 docked as hydrogens; 7 instances scored `inf` even after the input was corrected | the name sequence of `prep/lig` against `lig_d6.mol2` differs on exactly those 7 |

After all five, `inf` is **0 in all eleven arms**, and a row-by-row comparison
confirms the scoring fixes moved **no arm but DOCK 6**: glide/sp 0 of 178,
glide/sp_na 0 of 178, glide/xp 0 of 184, glide/xp_na 0 of 184, rxdock 0 of 206,
and each of the four Smina arms 0 of 200. No previously recorded figure is
affected.

### What the arms show

On the 164 instances every arm answers:

| arm | top-1 | best-of-10 |
|---|---:|---:|
| RxDock default | 15.9% | **48.2%** |
| Glide SP | **22.6%** | 45.7% |
| Glide SP + NA | 22.0% | 44.5% |
| Glide XP + NA | 20.7% | 34.8% |
| Smina Vinardo | 15.9% | 34.8% |
| DOCK 6 EEM | 17.7% | 34.1% |
| DOCK 6 GB/SA | 16.5% | 34.1% |
| Glide XP | 18.3% | 34.1% |
| Smina Vinardo, Glide's box | 11.0% | 32.9% |
| Smina Vina | 12.2% | 30.5% |
| Smina Vina, Glide's box | 9.1% | 28.7% |

DOCK 6 lands mid-table and is **not** the weakest arm: its top-1 beats both
RxDock and Vinardo, and its best-of-10 beats all four Smina arms. Against the
two leaders it is behind by a margin that survives a paired test -- RxDock
39:16 discordant, p = 0.0027; Glide SP 37:18, p = 0.0145 -- but against Vinardo
it is indistinguishable (20:21, p = 1.000).

The GB/SA rescore does **not** help. It moves top-1 closer on 51 instances and
further on 64, leaves the chosen pose unchanged on 81, and costs one hit
overall (34 to 33 of 196). The mean change is +0.17 A, i.e. slightly worse, and
the exact binomial on the 115 discordant instances gives p = 0.263: no
detectable effect in either direction. This is worth stating plainly because
Dickerhoff et al. report GB/SA improving their top-1, and it is a weaker
intervention here -- a rescore of a fixed pose set, not a scoring function
driving the search.

### The invariant, and its four exceptions

Because the GB/SA arm rescores the grid arm's poses, the two arms share a pose
set and best-of-10 is identical between them by construction. Checked as an
invariant: true on 195 of 199 instances. On four it is false, because dock6's
GB/SA pass returns fewer poses than it was handed -- 5, 5, 6 and 8 of 10 --
from an input verified byte-identical to the grid run's own output. On one,
`5LS8_QHL_C102`, this moves best-of-10 from 14.46 A to 14.78 A. All four are
flagged `GBSA_POSE_DROP` and kept in the set.

### Sampling, not scoring, is where DOCK 6 loses

The gap between mean top-1 and mean best-of-10 RMSD separates a program that
cannot find the pose from one that finds it and ranks it badly:

| arm | mean top-1 | mean best-of-10 | gap |
|---|---:|---:|---:|
| Glide XP + NA | 5.56 | 4.54 | 1.02 |
| Glide XP | 5.71 | 4.45 | 1.26 |
| Glide SP + NA | 5.56 | 3.35 | 2.21 |
| Glide SP | 5.70 | 3.33 | 2.36 |
| RxDock | 4.83 | 2.43 | 2.40 |
| DOCK 6 EEM | 6.60 | 4.17 | 2.43 |
| DOCK 6 GB/SA | 6.78 | 4.16 | 2.63 |
| Smina Vinardo | 7.51 | 4.25 | 3.25 |
| Smina Vina | 7.65 | 4.36 | 3.29 |

DOCK 6's gap is ordinary; its problem is that both of its numbers are poor.
RxDock reaches a mean best-of-10 of 2.43 A against DOCK 6's 4.17 A -- RxDock is
simply generating better poses, and then ranking them about as badly as
everyone else.

### The consensus result stands and is the strongest finding

Of the 164 instances all eleven arms attempt, **42 are solved by no arm at all**
and 122 by at least one. The distribution of how many arms solve each instance
is bimodal -- 42 at zero and 6 solved by all eleven -- which is the shape of a
problem set containing a hard core rather than a set where programs disagree at
random. Adding a fifth program and a solvation rescore did not shrink that core.

## What was excluded, and by what rule

Four instances leave the benchmark. The rule is in `exclusions.py` and was
written before the scores were consulted: **an instance is excluded if the
receptor the programs were given is not the deposited structure near the
ligand** -- a deposited heavy atom within 8 A of the ligand with no prepared
atom within 0.35 A, excepting atoms the audited phosphate repair removed.
Missing channel ions are fatal on their own, since a quadruplex without its
central cation is a different molecule rather than a worse model of the same
one. Alternate conformations past the first are not losses.

| instance | reason |
|---|---|
| `8G2N_YSQ_A104` | 34 site atoms missing |
| `7OTB_0K8_A106` | 11 site atoms missing |
| `7QVQ_I6K_A104` | 5 site atoms missing, a phosphate and an O2 |
| `26JR_A1EOV_A101` | channel ion lost, 0 of 1 |

Distance to the ligand is the measure, not the total count: `8G2N` is missing
34 atoms overall and `7OTB` 41, but the rule keeps or cuts them on where those
atoms sit. It is also per instance rather than per entry -- three of `7QVQ`'s
four instances stay, because the damage is not near their sites.

**The conclusions barely depend on these exclusions, and the earlier version of
this paragraph overstated it.** Re-measured on 25 December by moving
`excluded.tsv` aside, re-scoring all nine arms, restoring it and re-scoring back
to a byte-identical table. Top-1 / best-of-10, as a percentage of the instances
each arm answered:

| arm | all 210 | the 206 benchmark | moves |
|---|---|---|---|
| Glide SP | 20.4 / 44.8 | 20.8 / 44.4 | 0.3 / 0.4 |
| Glide SP+NA | 19.9 / 43.6 | 20.2 / 43.3 | 0.3 / 0.4 |
| Glide XP | 17.0 / 34.6 | 16.8 / 33.7 | 0.2 / 0.9 |
| Glide XP+NA | 20.2 / 33.5 | 19.0 / 32.6 | **1.2** / 0.9 |
| RxDock | 15.7 / 48.1 | 15.5 / 48.1 | 0.2 / 0.0 |
| Vina | 11.8 / 29.4 | 11.5 / 29.5 | 0.3 / 0.1 |
| Vina, tight | 9.3 / 27.9 | 9.0 / 27.5 | 0.3 / 0.4 |
| Vinardo | 13.7 / 31.9 | 14.0 / 32.0 | 0.3 / 0.1 |
| Vinardo, tight | 10.3 / 31.4 | 10.0 / 31.0 | 0.3 / 0.4 |

Two corrections to what this paragraph said before. RxDock's best-of-10 was
quoted as 46.7 / 46.6; it is 48.1 in both columns, and the old figures came
from the superseded pre-clean pass. And "no figure moves by more than 0.4
points" is wrong: Glide XP+NA's top-1 moves 1.2 points, because four excluded
instances out of 188 is enough to shift a rate that low. (Both columns were
re-scored again on 25 December under the new metal-bond rule, which is why
these differ slightly from the figures first published that morning; the
largest move went 1.3 to 1.2.) The defensible claim
is narrower, and the new rule inverted which half of it holds: **the best-of-10
ranking is now identical in both columns, and the only exchange is in top-1,
where Glide SP+NA and XP+NA swap (19.9 against 20.2 over all 210, 20.2 against
19.0 over the 206).** Before the rule change it was the other way round -- top-1
identical and one exchange in best-of-10 -- which is worth saying plainly,
because quoting the old sentence against the new table would have been exactly
the kind of claim that survives a re-score by not being re-checked. The four
programs that matter to the headline do not move past each other in either
metric, in either column. That is
still the point of deciding the rule before looking at the scores, but it is a
claim about the ordering, not about every figure.

## The last two metal charges, settled 24 December

Two charges this benchmark recorded had never been written into the files.
`7QVQ` I6K was docked at +0 as an Au(I) chloride although its sphere is
four-coordinate -- which no Au(I) is -- and its depositors' paper says
gold(III); H9C carried +2 in `8YU3` and +0 in `9B6Z` for an identical
molecular graph. Both were set to +2 and the five affected ligand files
re-docked in all nine arms.

The change was charge only: diffed against the pre-repair backups, each file
differs in the `CHG` field and nothing else. No atom moved, no proton was
added, so the references and every `obrms` comparison are untouched and any
RMSD that moved did so for a scoring reason.

What moved, over 36 scored rows:

| arm | effect |
|---|---|
| Glide SP | `7QVQ_I6K_A105` best-of-10 4.07 -> 1.81, a gained hit |
| Glide SP+NA | `7QVQ_I6K_A105` best-of-10 4.10 -> 0.84, a gained hit |
| Glide XP+NA | `7QVQ_I6K_A105` best-of-10 1.44 -> 4.69, a lost hit |
| Glide XP | three rows move, no hit changes |
| RxDock, all four Smina arms | **not one row changed** |

The last line is the useful one. Those five arms were re-docked from the
changed files and returned scores identical to the digit, so RxDock and the
Vina family are insensitive to the ligand's formal charge as it is written in
the input. The electrostatic consequence of a wrong metal charge falls on
Glide alone. METALS.md predicted it would matter to RxDock as well; measured,
it does not.

Net: one top-1 hit unchanged either way, two best-of-10 hits gained and one
lost, across 206 instances. The charges were wrong and are now right, and the
honest summary is that correcting them changed the headline by less than half
a point.

The clean pass later that day re-docked all nine arms from scratch and returned
`7QVQ_I6K_A105` at 1.809 A in SP and 0.843 A in SP+NA, and `5CCW_51O_A103` and
`A104` at 4.834 A and 10.925 A top-1 -- the same values this document already
recorded, to the digit. Those re-dockings are reproducible; the Smina arms, as
the next section shows, are not.

## What the second metal repair moved, 24 December

Two further faults were found after the charges were settled, and the clean
pass carries both. Neither is a scoring-function result; both are our files.

**`6LNZ` EL9, a platinum carbene whose carbene was not bonded.** The deposited
compound is C20H15F2N4Pt; ours was C20H17F2N4Pt, two hydrogens heavier, because
perception left the carbene carbon unbonded to the platinum and Epik then
protonated it. The depositors' paper settles the chemistry outright -- the
platinum is coordinated by a bidentate cyclometalated ligand, a unidentate
N-heterocyclic carbene and a chloride, and the bound species is the monovalent
cation after chloride loss, so +1 with the carbanion donor at -1. With the
carbene bonded and the two protons removed the formula matches the deposit, and
the compound gained four best-of-10 hits it had not been able to score:

| arm | EL9 best-of-10 |
|---|---:|
| Vina | **0.628 A** |
| Vina, Glide's box | **0.514 A** |
| Vinardo | **0.895 A** |
| Vinardo, Glide's box | **1.627 A** |

It also started docking in XP and XP+NA, where it had been one of the seven
outright rejections.

**`6XCL` V4A, where the answer key was wrong.** The three V4A references
carried platinum bonds that the matching prepared ligands did not have -- the
only four metal instances in the set where ligand and reference disagreed
before docking, and the same four that were scoring `inf` for coordination
reasons. Stripping the invented bonds from the references made all three
instances score in RxDock, at **1.206, 0.594 and 0.987 A -- three hits**, which
is exactly the whole of RxDock's rise from 46.6% to 48.1% on best-of-10.

**And it broke four Glide rows.** A pose's metal bonds are re-derived from its
own coordinates when it is scored; the reference's are frozen. RxDock and Smina
poses relax past the 2.60 A bonding threshold, so they match the stripped
reference; Glide's keep the compressed contacts, so four rows that had matched
the unstripped one now return `inf`. The mismatch was relocated, not removed.

Net over both repairs, across the 1730 scored rows: `inf` rows **29 to 11**
(and to **0** once the metal-bond rule changed on 25 December -- see below),
best-of-10 hits **596 to 609**, top-1 hits **253 to 254**. The honest summary
is that the benchmark had been recording a dozen of our own preparation errors
as docking failures, and still records four.

## The box, which is my fault

On `3R6R` the outer box alone decides it:

| inner | outer | result |
|---:|---:|---|
| 10 | 24.9 | no poses |
| 14 | 24.9 | no poses |
| 10 | 30.0 | 7 poses |

Enlarging the inner box changes nothing; enlarging the outer box fixes it. My
generator sized the outer box from the ligand's own span plus padding, which
gave 24.9 A where Glide's own default for a 10 A inner box is 30.

Rebuilding all 41 no-pose grids with OUTERBOX >= INNERBOX + 20 and re-docking
recovers **13 of 41**, among them all three `6RNL` instances -- the ruthenium
complex that had defeated confgen, rigid docking, `EXPANDED_SAMPLING` and a
foreign grid in earlier probes. That long-standing puzzle was the box, not the
metal. `6H5R`'s gold carbene also comes back.

Ligand size does not separate the 13 from the remaining 28 (median length
12.4 A against 12.9 A), and Glide's documented containment rule -- outer >=
inner + ligand length -- does not predict failure either: only 2 of the 41
violate it against 21 of the 169 that docked. So the outer box is affecting
sampling by some route other than simply holding the ligand, and the honest
statement is that enlarging it helps without my being able to say why.

**Consequence:** roughly a third of what this document called a Glide failure
was a grid I built. The receptors rule themselves out -- 40 of
the 41 have no missing atom within 8 A of the ligand, while the worst hole in
the benchmark docked without trouble. Both Glide arms were regenerated with
the corrected box rule, and the headline table is that rebuilt run.

Glide SP's count is now 181 of 210, so 29 still produce no pose -- one more
than 41 minus 13. Two of the three that were unaccounted for produced poses on
a later re-attempt from inputs that had not changed, which is its own problem:
see "Two SP recoveries I cannot account for" below.

## Two SP recoveries I cannot account for

The 24 December re-dock re-attempted the five changed instances. The driver
skips anything that already has output, so every instance with no pose was
attempted again as a side effect -- and two of them, `5CCW_51O_A103` and
`5CCW_51O_A104`, produced poses where the 23 December run had produced none.

My first reading was that Glide's rough-pose failure is not deterministic.
That reading is wrong, and the test that killed it is simple: delete
`5CCW_51O_A103`'s pose file and run the same job again, three times. It
produced poses all three times, and `pose_rmsd.tsv` came back **byte-identical**
after all of them. Glide is deterministic on this input today. So something
differed on 23 December, and the honest position is that I cannot say what.

What is ruled out, each with evidence rather than inference:

- **Not the ligand.** 51O was already at +3 and `metal_fix.py`'s dry run on 24
  December reported it as 1 component, +3 to +3, 0 bonds and 0 protons -- so
  the file was already repaired before anything was written that day. The
  writer is byte-deterministic: running it a second time over all 210 prepared
  ligands changed not one `.mae`.
- **Not the grid.** Both grids were built on 23 December at 14:23 and 14:24
  and have not been rebuilt since. All 210 were built in that one batch.
- **Not the job file.** Both `.in` files date from 23 December 14:14.
- **Not a run that stopped early.** Alphabetically these two precede
  `5CCW_51O_A105`, which did get a pose in the same 20:13 batch, so the run
  reached them.

What cannot be checked is their 23 December log, because the successful run
overwrote it. That is the actual failure here: the evidence for the earlier
failure was destroyed by the run that contradicted it.

A third attempt on all 104 remaining no-pose instances -- SP 29, SP+NA 29, XP
23, XP+NA 23 -- recovered **nothing**. So whatever this was, it is rare: two
instances across roughly 210 re-attempts, and neither behaves like a coin flip
now. Both recovered poses are misses (top-1 4.83 A and 10.93 A), so SP gained
two instances of denominator and no hits, which is why top-1 fell from 21.0%
to 20.8% while the count rose from 176 to 178.

### Why this mattered, and what the clean pass settled

The numbers this section was written about were an accreted history: grids from
a batch on 23 December at 14:14, 161 SP poses from the run that followed it, 13
more from a metal re-dock at 20:13 that evening, 5 from the charge re-dock on 24
December, and 2 from a retry nobody intended. Every individual number checked
out and every re-score reproduced to the digit, but the inputs had been
assembled over two days and two poses existed that the earlier state of that
history said should not.

**That pass has now been run.** All nine arms were re-docked on 24 December in
one go from the current inputs, and the headline table is that run. The figures
moved only where the metal repair reached: Glide SP and SP+NA land on the same
178 instances and the same percentages as the patchwork, and the two instances
this section is about, `5CCW_51O_A103` and `A104`, come back at 4.83 A and
10.93 A top-1 -- the same values, to the digit, as before.

So the provenance objection is answered and the anomaly is not. Two SP poses
appeared on 24 December that the 23 December run says should not exist, the log
that would have shown why was overwritten, and a clean pass cannot recover it.
It costs the study nothing numerically -- both are misses -- and it is reported
here rather than tidied away.

### Glide XP refuses ligands Glide SP accepts

The 22 XP instances with no pose are not one failure. 16 report `NO GOOD POSES
FOUND` -- the same rough-score collapse SP reports under a different name. The
other **6 are rejected outright**, `SKIP LIG ... INVALID ATOM(S), ETC.`, and
every one is a metal complex: the five `9F0` triple-platinum instances
(`5Z80_9F0_A101` and four in `5Z8F`) and `7V3T` 5L1.

**There were seven, and the seventh was ours.** `6LNZ` EL9 was rejected by XP
until 24 December, when its platinum carbene was found to be unbonded and
carrying two hydrogens the deposited compound does not have -- our preparation,
not XP's intolerance. With the carbene bonded and those protons removed, EL9
docks in XP and XP+NA, taking both arms from 187 to 188 of 210. One of the
seven rejections was an artefact of our own files, which is exactly why the
remaining six cannot be reported as XP's behaviour without the test below.

5L1 **docks without trouble in SP and SP+NA from the same ligand file**. That
is an XP-specific intolerance, not a property of the ligand. The five `9F0`
instances fail in all four Glide arms -- SP with a ring conformer collapse, XP
with the rejection -- while RxDock and all four Smina arms dock them.

**The remaining six are XP's, and that is now measured.** All six were re-run
in XP on their `.premetal` ligands, same grid and same keywords -- the six job
files differ from the real arm's only in `GRIDFILE` and `LIGANDFILE`, diffed to
confirm it. **None of the six produced a pose.**

| instance | metal bonds, pre -> post | premetal XP | repaired XP |
|---|---|---|---|
| `5Z80_9F0_A101` | 12 -> 12 (**file byte-identical**) | `INVALID ATOM(S), ETC.` | `INVALID ATOM(S), ETC.` |
| `5Z8F_9F0_A101` | 12 -> 12 (**file byte-identical**) | `INVALID ATOM(S), ETC.` | `INVALID ATOM(S), ETC.` |
| `5Z8F_9F0_A102` | 3 -> 12 | `PROBLEM IN CONFGEN` | `INVALID ATOM(S), ETC.` |
| `5Z8F_9F0_B101` | 4 -> 12 | `PROBLEM IN CONFGEN` | `INVALID ATOM(S), ETC.` |
| `5Z8F_9F0_B102` | 3 -> 12 | `PROBLEM IN CONFGEN` | `INVALID ATOM(S), ETC.` |
| `7V3T_5L1_A101` | 2 -> 4 | `PROBLEM IN CONFGEN` | `INVALID ATOM(S), ETC.` |

**The two strongest cases carry the argument.** `5Z80_9F0_A101` and
`5Z8F_9F0_A101` are byte-identical before and after the repair, `.mae` and
`.sdf` both: prepwizard perceived all twelve Pt-N bonds itself and
`metal_fix.py` wrote nothing. XP rejects them regardless, and reproduced the
rejection exactly on re-run. There are no bonds of ours to blame.

For the other four the pre-repair file is a fragmented input in its own right
-- three or four metal bonds where the chemistry needs twelve, plus the
spurious protons -- so `PROBLEM IN CONFGEN` on it is unsurprising and that half
of the comparison is the weaker one. What it does establish is that the repair
did not create the failure; it changed the failure's *name* for four instances
and the outcome for none.

So the six rejections are XP's limitation and can be reported as such: **Glide
XP cannot pose this set's polynuclear platinum complexes, while SP, RxDock and
all four Smina arms can.** EL9 was the one case where the fault was ours, and
it is the reason this was tested rather than assumed.

## Open: Glide crashes on the gold carbene

During the rebuild, Schrodinger's python died twice, at 14:54:59 and 14:55:04.
The two jobs whose logs stop seconds later are `6H5R_FTQ_A106` and
`6H5R_FTQ_A107` -- the same Au(I) bis-carbene, both instances, nothing else.
Both were re-run afterwards, one at a time with nothing else on the machine,
and **both crashed again at the same instruction**. It is deterministic for
those two inputs, not contention and not load. They stay unanswered: Glide SP reaches
181 of 210 -- 178 of the 206 benchmark instances -- and would reach 183 if
these two did not crash.

It is also not the compound as such. Of the four `6H5R` instances, `A104` and
`A105` dock without trouble; only `A106` and `A107` crash. Same ligand, same
receptor, different sites -- so it is a particular ligand in a particular
grid, which is a narrower and more useful claim than "Glide cannot do gold".

It is not memory, and it is not the enlarged grid box. The dumps say so
directly. `diag/read_dump.py` parses the minidump's exception stream and
module list without a debugger, and all three crashes from real pipeline runs
are the same fault at the same instruction:

| dump | faulting address | reading |
|---|---|---|
| 03:06 | `schrodinger_glide.dll +0x1B7506` | `0x154D183E070` |
| 14:54:59 | `schrodinger_glide.dll +0x1B7506` | `0x1135B163080` |
| 14:55:04 | `schrodinger_glide.dll +0x1B7506` | `0x11CF28F8A90` |

`0xC0000005`, an access violation reading an address that differs every time
-- a stale or miscomputed pointer inside Glide's own code, not an allocation
failure, which would report differently. Each worker was holding 170-200 MB
of a 23 GB machine.

**The 03:06 crash happened during the first run, on the old 24.9 A boxes.**
Same instruction. So the enlarged box did not introduce this, and XP will not
hit a new box-induced crash -- though it may well hit this one. No SP log in
`diag/run1` was left incomplete, so that first crash cost no result.

(Three further crashes at 14:01-14:02 were a deliberately oversized-box
experiment, since abandoned, and those probably were memory.)

6H5R is now mishandled by three programs in three different ways: prepwizard
breaks its Au-C bonds and gives the gold its own residue, Smina refuses it for
having no `Au` atom type, and Glide crashes on it. For a benchmark paper that
is a result about metal-complex support across the field, not an inconvenience.
The attribution to a particular ligand in a particular grid is from timing;
the dumps themselves are read above, and say only that the fault is the same
access violation each time.

## Reproducibility: Smina measured over three passes, 25 December

Every success rate in this file is quoted to a tenth of a percent. That is only
defensible if re-running the same command reproduces it, so the four Smina arms
were docked three times from inputs nothing had touched -- same binary, same
`--seed 42`, same `--exhaustiveness 16`, same `--cpu 1`, same boxes, with the
input manifest verified before each pass. 816 pose files per pass, 2448 in all.
`replicate_compare.py` produces every number below.

### Smina is not deterministic, and the seed does not make it so

| arm | n | rows moved | median shift | largest shift | top-1 flips | best-10 flips |
|---|---:|---:|---:|---:|---:|---:|
| Vina | 200 | 19 | 0.099 Å | 5.441 Å | 1 | 1 |
| Vinardo | 200 | 18 | 0.016 Å | **16.076 Å** | 0 | 2 |
| Vina, Glide box | 200 | 19 | 0.027 Å | 10.872 Å | 0 | 1 |
| Vinardo, Glide box | 200 | 17 | 0.032 Å | 3.627 Å | 1 | 3 |
| **total** | **800** | **73** | | | **2** | **7** |

Re-derived on 25 December after the metal-bond rule changed and all three
tables were re-scored. **Every figure in this table is unchanged**, down to the
16.076 A. That is the expected answer and worth stating as a check rather than
an assumption: the three passes share the same references, so a change applied
identically to all three cannot alter the differences between them. It does
move the absolute rates -- Vinardo's best-of-10 per pass is now 32.0 / 32.0 /
31.5 rather than 31.5 / 31.5 / 31.0 -- but not the drift.

The largest shifts are not threshold jitter. `5LS8_KSB_A101` top-1 reads
17.561 Å in pass 1 and 2.109 Å in pass 2 under Vinardo, and 17.607 / 2.128 Å
under Vina -- a complete failure and a near-hit, from nothing but a re-run.

It is not parallelism either, which was the obvious explanation and the wrong
one. `3NZ7_SNS_A17` was re-docked through the driver's own `--one` code path,
three times, alone on the machine with nothing else running:

    script-run 1   60a70f4d...   = pass 2
    script-run 2   e31ea0dd...   = pass 1
    script-run 3   60a70f4d...   = pass 2

**The same command, run solo, returns two different answers.** An earlier test
that re-ran one instance three times and got three identical files was a streak,
not reproducibility; the failure mode is streaky, which means any short
determinism check will overstate how deterministic the program is.

### The instability is concentrated, and not where it was expected

Classifying each of the 1730 rows across the three passes:

| | rows |
|---|---:|
| identical in all three passes | 1657 |
| two distinct values | 16 |
| **three distinct values** | **57** |

Fifty-seven rows gave a different answer every time, so for those there is no
value to quote at all. They belong to **19 of the 200 Smina instances that
were scored (9.5%), spread over 14 entries**, and 16 of the 19 are unstable in all four
arms -- both scoring functions and both box definitions. The arm is not the
variable; the instance is.

What those 19 are not: they are not the metal complexes (6 of 19 carry `METAL`,
11 carry no flag at all), and they are not the big ligands (median 36 heavy
atoms against 35 for the whole set). Six are the small 20-23 atom ligands of the
`8FI*`/`8FHX` series. My earlier reading of this -- that it was the ruthenium
complex carrying the noise -- was drawn from two passes and was too narrow.

No entry is partly unstable: every unstable entry is unstable in all of its
instances. That hints at the receptor or the site rather than the ligand, but
the hint is weak and is stated as one -- 12 of the 14 entries have a single
instance, so the test is nearly vacuous for them, and the claim really rests on
`5LS8`, where all six copies across two different ligands are unstable.

### What may and may not be quoted

Per-arm success, each of the three passes:

| arm | top-1 | spread | best-of-10 | spread |
|---|---|---:|---|---:|
| Vina | 11.5 / 11.5 / 11.0 | 0.5 | 29.5 / 29.5 / 29.0 | 0.5 |
| Vinardo | 14.0 / 14.0 / 14.0 | 0.0 | 32.0 / 32.0 / 31.5 | 0.5 |
| Vina, Glide box | 9.0 / 9.0 / 9.0 | 0.0 | 27.5 / 27.0 / 27.0 | 0.5 |
| Vinardo, Glide box | 10.0 / 9.5 / 9.5 | 0.5 | 31.0 / 30.0 / 30.5 | 1.0 |

So the two halves of this point in opposite directions, and both have to be
said:

- **In aggregate the headline is stable.** Across three passes no Smina arm
  moves more than 1.0 percentage point, and most move 0.5 or less. The flips
  cancel: an instance that gains a hit in one pass is matched by one that loses
  it. A success rate quoted with a 1-point band is honest.
- **Per instance it is not reproducible at all.** For 9.5% of instances the RMSD
  is not a property of the method, and no single pose comparison from this
  benchmark should be cited as a fact about that complex without saying how
  many times it was run.

The practical consequence for the paper is that the Smina arms get a range, not
a point, and that the failure taxonomy must not attribute a specific failure to
a specific complex on one run. It is also a result about the field: the G4
docking literature this benchmark audits reports Vina numbers from single runs,
and on this evidence roughly one complex in eleven would not survive a repeat.

### What is not yet measured

The five rows above showing 0 moved for Glide and RxDock are **not** a
determinism result. Those arms were not re-docked for the Smina replicates --
the same pose files were scored three times, and they produced identical
numbers. That is a real finding about something else: the scoring pipeline
(`gunzip`, `pose_bonds`, `obrms`) is deterministic over 568 rows scored three
times, so every difference above is docking, not scoring.

### Glide and RxDock are exactly reproducible, 25 December

Measured, not assumed. Both were re-docked from scratch in a second independent
run: `replicate2.ps1` moves each arm directory aside, copies back only the Glide
job files, and lets the driver rebuild every pose. Replicate 1 ran 24 December
14:37-17:27 (including the `6LNZ` EL9 repair, applied there as a separate step);
replicate 2 ran 25 December 05:09-07:24 and reproduced the repaired result in
one pass.

| arm | pose files | identical | differ |
|---|---|---|---|
| Glide SP | 181 | 181 | 0 |
| Glide SP+NA | 181 | 181 | 0 |
| Glide XP | 188 | 188 | 0 |
| Glide XP+NA | 188 | 188 | 0 |
| RxDock | 210 | 210 | 0 |

The four Glide arms are **byte-identical**, all 738 files. This is only testable
because Glide zeroes the gzip mtime field in `.sdfgz`, so the compressed bytes
of two runs are directly comparable.

RxDock needs a sentence of its own, because the first look said the opposite.
Raw bytes differ in all 210 files, and 113 still differ once the MDL datestamp
line is stripped -- which is what would have been reported had the check stopped
there. Parsing the records instead: coordinates are identical to the last
written digit at every atom of every pose in all 210 files, and every
`rxdock.score.*` field is identical in all 210. The one differing property is
`rxdock.ri`, a recorded random integer, in 113 of them. So the comparison that
matters is on parsed fields, not on bytes, and on parsed fields RxDock
reproduces exactly.

Scored, this shows up as **0 of 724 Glide rows and 0 of 206 RxDock rows moved**
between the two replicates -- against 70 of 800 Smina rows moving between
replicate 1 and pass 3 of the same comparison.

The consequence for the paper is that the error bar belongs to Smina alone. A
reviewer who repeats the Glide or RxDock arms gets the same files back; one who
repeats the Smina arms does not, and that is a property of Smina, not of this
pipeline. Quoting a range for Smina and a point for the others is therefore a
measured distinction rather than an implied one.

What is still not a determinism result: the scoring pipeline has only ever been
run on this one machine, and a different build of Glide, RxDock or OpenBabel is
not covered by any of this.

### How the Smina numbers are quoted, decided 25 December

The convention, settled before the manuscript is drafted so it is not chosen
to suit a sentence: **every Smina figure is replicate 1, followed by the range
observed over three passes wherever the three did not agree.** Glide and RxDock
are quoted as a point with no range, which the section above earns.

Counts, not percentages, are the honest unit here: n = 200 for every Smina arm,
so one instance is worth exactly half a percentage point and every range below
is one or two instances wide.

| arm | top-1, three passes | quoted as | best-of-10, three passes | quoted as |
|---|---|---|---|---|
| Vina | 23, 23, 22 | 11.5% (11.0-11.5) | 59, 59, 58 | 29.5% (29.0-29.5) |
| Vinardo | 28, 28, 28 | 14.0% | 64, 64, 63 | 32.0% (31.5-32.0) |
| Vina, tight | 18, 18, 18 | 9.0% | 55, 54, 54 | 27.5% (27.0-27.5) |
| Vinardo, tight | 20, 19, 19 | 10.0% (9.5-10.0) | 62, 60, 61 | 31.0% (30.0-31.0) |

**Why replicate 1 rather than the mean of three.** Not because it is the best
run -- see the caveat below -- but because it is the only pass the rest of the
paper can be computed on. The paired McNemar tests, the clean/flagged split and
the failure taxonomy are all per instance, and a mean of three has no
per-instance table behind it: there is no such thing as an instance that is
0.33 of a hit. Quoting a mean in the headline and replicate 1 everywhere else
would leave the paper's arithmetic unable to close against itself. The mean
also invents precision. It needs two decimal places to differ from replicate 1
at all (29.33% against 29.5%), and the metric's own granularity is 0.5%, so the
second decimal is an artefact of dividing by three.

**The caveat, stated here because it would otherwise look like cherry-picking.**
Replicate 1 is **never below the maximum of the three** in any of the eight
figures above: it is the strict maximum in three of them, tied for maximum in
three, and all three passes agree in the remaining two. That is an accident of
which pass happened to be made canonical -- replicate 1 was designated the
analysis pass on 24 December, before the second and third passes existed, so
the choice could not have been made to flatter it -- but a reader is entitled to
notice it, and a reader who notices it unprompted will trust the rest less.
Reporting the mean instead would lower every Smina figure by at most 0.5 points.
It would change no ranking among the four Smina arms, in either metric, and it
would not move any Smina arm past Glide XP, the nearest non-Smina arm. So the
choice is immaterial to every conclusion drawn in this document, which is the
real reason it can be settled by consistency rather than by argument.

The three scored tables are versioned in `replicates/`, and
`replicates/headline.py` regenerates this table from them.

## The metal-bond rule changed, 25 December, and it favours us

Until 25 December the two sides of every RMSD were treated differently. A
pose's metal bonds were re-derived from its own coordinates with a 2.60 A rule
at scoring time; the reference's bonds were fixed once, when it was prepared.
For a ligand whose donors sit near that threshold there is then **no single
reference that matches every pose**, and eleven rows scored `inf` for that
reason alone -- counted in `n` *and* as misses, so an arm was being charged for
a scoring artefact rather than a docking failure.

The rule now is one sentence: **every bond touching a metal is removed, from the
reference and from every pose.** The metal is still an atom and still
contributes to the RMSD; it is simply not bonded to anything, identically on
both sides, so no distance threshold and no preparation decision about metals
enters the comparison. `METAL_RULE=repair` reproduces the old behaviour exactly
and is verified to return the pre-25-December table byte for byte.

Metal-*metal* bonds go too, not only metal-donor. `5MVB_AUZ` is Auoxo6, "two
bipyridyl gold(III) moieties connected through a dioxo bridge": it has no Au-Au
bond. The reference had one anyway, because the two gold centres sit inside the
threshold in the crystal, and the XP pose did not -- which is the entire reason
that instance still scored `inf` with metal-donor bonds stripped from both
sides.

### What it changed

| arm | top-1 | best-of-10 |
|---|---|---|
| Glide XP | 15.8% -> **16.8%** | 32.6% -> **33.7%** |
| Glide XP+NA | 16.8% -> **19.0%** | 30.4% -> **32.6%** |
| Vinardo | 14.0% (unchanged) | 31.5% -> 32.0% |
| Vinardo, tight | 10.0% (unchanged) | 30.5% -> 31.0% |
| **SP, SP+NA, RxDock, Vina, Vina-tight** | **unchanged** | **unchanged** |

All eleven unscoreable rows resolved and none was created, so the table now has
**no `inf` rows at all** and the centroid check covers 1730 of 1730. Six of the
eleven are hits, and they land on the XP arms because XP writes its poses
*without* metal bonds in the first place -- XP is the arm the old asymmetry
penalised hardest. The headline comparison is untouched: Glide SP 44.4% and
RxDock 48.1% on best-of-10 are the same figures as before.

One ranking moves. In best-of-10 XP+NA goes from seventh to fifth, passing both
Vinardo arms. And one verdict crosses, reported in the split section below.

### The part a reader would otherwise find themselves

**Of the twenty metal rows whose RMSD moved, twenty got better and none got
worse.** That is not luck and it is not evidence of fairness -- it is a
mathematical property of the change. Removing bonds can only enlarge the set of
graph matchings `obrms` is permitted to use, and the RMSD it returns is the
minimum over that set. A minimum over a larger set cannot increase. **This
change is incapable of making any RMSD worse.** It is a monotone relaxation of
the metric, and every figure it moved, it moved in our favour.

Three things keep it defensible, and they are offered as argument rather than
as proof:

1. The rule it replaced was not neutral either. It charged eleven rows as
   misses for a threshold artefact, and the direction of *that* error was also
   systematic -- against whichever program writes poses with looser metal
   geometry.
2. It is one rule, stated in advance, applied identically to all 210 instances
   and all nine arms. The control is that instances with no metal must be
   bit-identical, since there is nothing in them to strip: **0 of them moved.**
3. The effect is not evenly spread, and that is stated rather than buried: it
   helps Glide XP most, for the identifiable reason given above.

What it does not do is make the benchmark easier in general. 143 of the 206
instances carry no metal and are untouched, and the two arms the paper's
headline compares did not move by a single hit.

## The headline tie is two opposite results cancelling, 25 December

Re-reading MAESTRO.md turned up two exclusions this project decided on and
never carried out: the six entries with no channel cation (section 1a) and the
two covalent entries (section 7). The decision taken on 25 December is to
**keep them and report them apart**, not to drop them. `flags.py` derives the
subsets from the inputs and writes `flags.tsv`; `python3 flags.py --check`
re-derives and fails if any count moves.

**65 of 210 instances carry at least one flag.**

| flag | instances | where it comes from |
|---|---:|---|
| `METAL` | 43 | the prepared ligand's own element list |
| `NO_CHANNEL_ION` | 14 | `ions_deposited` and `ions_placed` both 0 |
| `AMBIGUOUS_REF` | 8 | MAESTRO.md section 7, the anthracyclines |
| `ASSEMBLY_NEEDED` | 7 | MAESTRO.md section 7 |
| `MULTI_POSITION` | 4 | `7QVQ`, four positions at 0.25 occupancy |
| `COVALENT` | 2 | MAESTRO.md section 7 |

Split that way, the clean pass reads (best-of-10, replicate 1):

| arm | clean | flagged | all |
|---|---:|---:|---:|
| Glide SP | **53.2%** (n=124) | 24.1% (n=54) | 44.4% |
| Glide SP+NA | 52.4% | 22.2% | 43.3% |
| Glide XP | 37.2% (n=129) | 25.5% (n=55) | 33.7% |
| RxDock | 49.0% (n=143) | **46.0%** (n=63) | 48.1% |
| Vina | 28.4% (n=141) | 32.2% (n=59) | 29.5% |
| Vinardo | 31.9% | 32.2% | 32.0% |

**Glide SP loses 29 points between the two subsets. RxDock loses three.** Vina
is marginally *better* on the flagged set than off it.

### What this does to the main comparison

The headline said Glide SP and RxDock were tied on best-of-10: 79 hits to 82
of 178 instances, 27:30 on the discordant pairs, p=0.791. (An earlier version
of this sentence called 79:82 the discordant pairs. They are the hit counts;
the discordant pairs are 27:30, as the table in "What the differences actually
are" says.) Paired on the two subsets separately:

| comparison | subset | metric | n | W:L | p |
|---|---|---|---:|---|---:|
| SP vs RxDock | clean | top-1 | 124 | 25:8 | **0.005** |
| SP vs RxDock | clean | best-10 | 124 | 23:17 | 0.430 |
| SP vs RxDock | flagged | best-10 | 54 | 4:13 | **0.049** |
| SP vs RxDock | flagged | top-1 | 54 | 2:9 | 0.065 |
| SP vs XP | clean | best-10 | 124 | 23:4 | **<0.001** |
| SP vs XP | flagged | best-10 | 53 | 8:8 | 1.000 |
| SP vs Vinardo | clean | best-10 | 123 | 32:9 | **<0.001** |
| SP vs Vinardo | flagged | best-10 | 50 | 7:10 | 0.629 |
| RxDock vs Vinardo | clean | best-10 | 141 | 32:9 | **<0.001** |
| RxDock vs Vinardo | flagged | best-10 | 59 | 16:6 | 0.052 |

One verdict in this table crossed the line when the metal-bond rule changed on
25 December: RxDock over Vinardo on flagged complexes was 17:6, p = 0.035, and
is now 16:6, p = 0.052. Vinardo gained one flagged hit and that was enough.
A result that moves from 0.035 to 0.052 on one instance was never a finding --
it is reported as "not a difference" now, and it should not have been leaned on
before. Nothing else in the table moved except SP against XP on flagged
complexes, 9:8 to 8:8, which was p = 1.000 either way.

**The tie was not a tie. It was two significant effects in opposite directions,
cancelling.** Glide SP beats RxDock on clean complexes at top-1 (25:8,
p=0.005); RxDock beats Glide SP on flagged ones at best-of-10 (4:13, p=0.049).
Averaged over both populations the two cancel to p=0.791, and the average is
the number that would have gone in the abstract.

The same shape holds elsewhere. XP's entire deficit against SP is on clean
complexes -- 23:4 there, 9:8 on the flagged set, where the two are
indistinguishable. So is Vinardo's. RxDock is the only program that is not
much worse on the hard subset than the easy one, and it is significantly ahead
of Vinardo on both.

Stated as a result rather than a table: **Glide SP is the strongest program on
well-behaved quadruplex complexes and among the weakest on the awkward ones;
RxDock is the most robust across the set.** An undifferentiated success rate
hides both facts, and almost every G4 docking paper in the literature this
benchmark audits reports exactly that undifferentiated number.

### What is honest to claim here, and what is not

The flag definitions are **pre-specified**: every one was written into
MAESTRO.md before any docking ran, from structural properties of the
depositions, with no reference to how any program performed. That is the part
that makes this more than subgroup-hunting.

What came afterwards is the **decision to analyse along them**, which was taken
on 25 December, after the numbers existed. The p-values above are **not
corrected for multiple comparisons** -- there are twenty of them. The
flagged set is also dominated by `METAL` (43 of 65), so "flagged" is close to
"metal complex, plus fifteen others", and the subsets are not independent of
each other.

So the defensible claim is the large, consistent one -- the direction and size
of the clean/flagged gap, which is 29 points for Glide SP and 3 for RxDock --
not any single p-value near 0.05. The `flagged best-10` SP-vs-RxDock result at
p=0.049 is exactly the kind of number that should not be leaned on alone.

### One check this forced, with a clean answer

MAESTRO.md section 2a warns that the Protein Preparation Wizard pulled `6H5R`'s
gold bis-carbene apart and absorbed the metal into the receptor, and says
"the metal needs an eye". Deriving `METAL` from element content made it cheap
to check all 210 at once rather than by eye: for every instance, compare the
metals in `dock/ref/<id>.pdb` against those in `prep/lig/<id>.sdf`.

**Instances whose reference carries a metal the prepared ligand lacks: 0.**

No silent metal loss anywhere in the set. The failure mode that section
describes was real and is fixed, and this is the first time that was
established over the whole benchmark instead of on the three entries it was
found on.

It also settles a count: MAESTRO.md section 1b says "20 distinct ligands across
23 entries, 45 instances". Derived from the prepared ligands it is **21 entries
and 43 instances**. The difference is bookkeeping in the older figure, not loss
-- the zero above rules loss out. Seven metal instances sit outside the
`3-metal` batch (`2MCC`, `2MCO`, `7QVQ` x4 and `8IJC`), which is why the batch
column cannot be used to count them.

## The three results that are about the field, not the league table

Added 25 December, from `analyse.py`. The per-arm tables say which program
scored highest. These say what is actually wrong, and they are the results the
paper should lead on.

### Scoring is the bottleneck, not sampling

Best-of-10 is what the search **found**. Top-1 is what the scoring function
**ranked**. The gap between them is a pose the program already had in hand and
then put second or worse.

| arm | top-1 | best-of-10 | found but misranked | ranked first, of those found |
|---|---:|---:|---:|---:|
| Glide SP | 20.8% | 44.4% | 23.6% | **46.8%** |
| Glide SP+NA | 20.2% | 43.3% | 23.0% | 46.8% |
| Glide XP | 16.8% | 33.7% | 16.8% | 50.0% |
| Glide XP+NA | 19.0% | 32.6% | 13.6% | 58.3% |
| RxDock | 15.5% | 48.1% | **32.5%** | **32.3%** |
| Vina | 11.5% | 29.5% | 18.0% | 39.0% |
| Vinardo | 14.0% | 32.0% | 18.0% | 43.8% |
| Vina, tight | 9.0% | 27.5% | 18.5% | 32.7% |
| Vinardo, tight | 10.0% | 31.0% | 21.0% | 32.3% |

**No program ranks first more than 58% of the poses it already generated, and
the best overall performer ranks 46.8%.** RxDock is the extreme case: it
generates a correct pose for nearly half the benchmark and ranks it first for
one complex in six. On this evidence the limiting step for quadruplex docking
is the scoring function, not the search, and a paper that reports only top-1
rates cannot tell the two apart.

This also reframes the SP-versus-RxDock tie. They are tied on best-of-10
because both searches are comparably good; SP's top-1 advantage is its function
ranking better, and RxDock's best-of-10 edge is its search finding more. Those
are different claims about different components.

### A third of the benchmark defeats every program

Counting the four independent programs -- Glide SP, RxDock, Vina, Vinardo; the
+NA and tight arms are the same programs under a different setting and counting
them would weight Glide and Smina twice over and call it agreement:

| solved by, best-of-10 | instances | share |
|---|---:|---:|
| 4 of 4 | 20 | 9.7% |
| 3 of 4 | 32 | 15.5% |
| 2 of 4 | 42 | 20.4% |
| 1 of 4 | 41 | 19.9% |
| **none** | **71** | **34.5%** |

**71 of 206 complexes are not solved by any of the four, even allowing
best-of-10.** Only 20 are solved by all four. The difficulty is therefore a
property of the complexes rather than of the software, which is the argument
for a curated structural benchmark existing at all: these 71 are a defined,
reusable hard set, and no amount of choosing between the current programs
addresses them.

### The programs disagree usefully, and nothing can exploit it

On the 173 instances all four answered:

| | top-1 | best-of-10 |
|---|---:|---:|
| Glide SP | 21.4% | 44.5% |
| RxDock | 15.6% | 46.8% |
| Vina | 11.6% | 28.9% |
| Vinardo | 15.0% | 32.9% |
| **any of the four** | **39.3%** | **66.5%** |

The union is **17.9 points above the best single program at top-1** and 19.7
above it at best-of-10. So the right answer is present in some program's top
pose for two complexes in five, against one in five for the best single
program, and the information is spread across programs rather than concentrated
in the best one.

**But nothing available can extract it.** A 3-of-4 majority at top-1 is correct
for 13 of 173 instances, 7.5% -- far worse than Glide SP alone, because the
programs agree mostly when they are all wrong. The union figure is an oracle:
it requires knowing which program to believe for each complex, which is the
problem itself. Reported here as the size of the prize and an explicit negative
result on naive consensus, not as a method.

## What is not settled

- 43 metal instances across 21 entries are in this run, of which **28 now pass
  through `metal_fix.py`**. It restores the metal-donor bonds prepwizard broke
  and sets the charge for all nine metal compounds it covers -- four from the
  depositors' papers, four from this set agreeing with itself, and `6LNZ` EL9
  from its own paper on 24 December. The headline table is post-repair
  throughout. See METALS.md and `ligand_charges.tsv`.
- **Eleven rows still score `inf`, and four of them we created.** `6XCL` V4A's
  three references carried platinum bonds the matching ligands did not have;
  stripping those bonds made all three dock and score in RxDock -- three hits
  that were being recorded as chemical failures -- and simultaneously broke
  four Glide rows that had matched the unstripped reference. Net over the
  repair: 22 `inf` rows resolved, 4 created. The root cause is structural and
  is deliberately left unfixed: a pose's metal bonds are re-derived from its
  own coordinates at scoring time while the reference's are frozen, so for a
  ligand whose donors sit near the 2.60 A threshold **no single reference can
  match every pose**. **Settled 25 December**: the rule now strips every metal
  bond from both sides, all eleven are scored and none remain. The paragraph
  below is kept as the reasoning that led there. Comparing on a fixed topology
  would settle all eleven and
  would change the central metric, so it is a decision for the paper, not a
  quiet patch. QC2.md has the row-by-row account.
- **Settled 24 December: Glide XP's 6 outright ligand rejections are XP's, not
  ours.** All six were re-run in XP on their pre-repair ligands and none
  produced a pose; two of the six are byte-identical before and after the
  repair, so there were never any bonds of ours in them to blame. There had
  been seven until EL9 turned out to be our own preparation error, which is why
  this was measured rather than assumed. What remains open is the narrower
  question of *why* XP cannot pose polynuclear platinum when SP, RxDock and
  Smina all can -- a question for the discussion, not a pending test.
- Receptors are dry; no program can reproduce a water-mediated contact.
- All nine arms used the repaired receptors: the phosphate repair landed
  at 12:00 and every Smina and RxDock result for those entries was written
  between 12:39 and 12:47, so the comparison is like for like.
- Three receptors still fail `check_prep.py`, and these are real losses rather
  than the documented repair: `26JR` has lost its single channel ion, `6PNK` an
  `O3'` and an `O5'` beyond its phosphates, and `7OTB` about a whole nucleotide
  (41 atoms of 446). `7OTB` is also one of the entries no program can pose.
  `fix_phosphate.py --ledger` writes `prep/phosphate_fix.tsv`, which matches
  deposited atoms to prepared ones by position and credits an entry only if
  every missing atom is named `P`, `OP1`, `OP2` or `OP3`. Four entries pass
  that test and are now reported as notes rather than failures; the rest stay
  failing on purpose, so being named in a repair script is not enough to be
  waved through.

## The full comparison matrix

Every arm against every other, paired, exact two-sided binomial on the
discordant pairs. Generated by `qc_matrix.py`; the printed matrix is in
`MATRIX.txt`.

**Best-of-10.** Glide SP and RxDock sit together at the top and are **not
separable from each other**. Both are significantly better than six of the
seven remaining arms -- Glide XP, Glide XP+NA, Vinardo, Vina and both
Glide-box variants -- and neither separates from Glide SP+NA. Nothing in the study is significantly better than either of them:

> arms significantly better than Glide SP on best-of-10: **none**
> arms significantly better than RxDock on best-of-10: **none**

**Top-1.** Glide SP is **not separable** from Glide SP+NA, Glide XP, Glide
XP+NA, RxDock or Vinardo. It separates only from Vina and the two Glide-box
arms. So the apparent top-1 ranking in the headline table is, for the top six
arms, not a ranking at all.

That is the central result stated at full strength: on this benchmark the
programs are mostly indistinguishable from one another, and all of them are
poor -- no arm exceeds ~22% top-1.

## Superseded material

Two earlier result sets -- the first pass on undersized Glide boxes, and the
pre-metal-repair run -- were cut from this document on 24 December 2026. They
stated figures the headline table has replaced, in the present tense, which is
how this file came to carry three different values for the same number. They
are in the git history (`git log -p RESULTS.md`), which is where superseded
results belong.
