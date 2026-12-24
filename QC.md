# QC audit of the docking and scoring

Every layer re-checked independently of the scripts that produced it: files,
parameters as actually written, reference/pose correspondence, RMSD, where
the poses physically sit, and the arithmetic of the headline table. Three
faults found, two of which change the paper's central claim.

> **Re-read end to end on 25 December, against the clean nine-arm pass.** This
> document was written before the metal repair and before the clean run, and
> several of its figures and two of its conclusions had gone stale while still
> reading as current -- the same fault QC2.md was corrected for. Every section
> below now says which pass it measured. Where a claim has been withdrawn the
> old wording is kept in place, struck through in prose rather than deleted, so
> a reader of an earlier draft can see what went and why.

## What passed

Measured on the 23 December rebuild unless marked otherwise. The counts are
restated for the clean pass where they moved.

- **Outputs present and whole.** Then: 179 SP, 173 XP, 210 RxDock, 204 Smina,
  204 Vinardo, no zero-byte files. **Now, on the clean pass: 181 SP, 181 SP+NA,
  188 XP, 188 XP+NA, 210 RxDock, and 204 in each of the four Smina arms.**
- **No stale results.** Then: every SP pose stamped 14:00-15:00 and every XP
  pose 15:00 on the rebuild day. `run_dock.ps1` skips an instance whose output
  already exists, so a surviving run-1 file would have silently mixed two box
  sizes into one table. **On the clean pass the same check holds and is
  stronger: every Glide arm was docked into an empty directory between 14:37
  and 17:03 on 24 December, and exactly one file per arm is newer -- the EL9
  amendment at 17:13-17:27.** Nothing else survived from any earlier run.
- **Parameters uniform.** All 210 SP inputs carry `PRECISION SP`,
  `DOCKING_METHOD confgen`, `POSES_PER_LIG 10`, `FORCEFIELD OPLS4`; all 210 XP
  the same with `PRECISION XP`. No instance was docked under different settings.
  This check predates the two nucleic-acid-mode arms and has not been re-run
  over them; it is quoted as what it measured.
- **The box rule holds.** All 210 grids satisfy `OUTERBOX >= INNERBOX + 20`.
- **The headline table reproduces exactly** from `pose_rmsd.tsv`. Re-verified
  on the clean pass, including the full pairwise matrix.
- **Poses sit in the site** for Glide and RxDock: centroid-to-crystal-ligand
  median 1.8 A (SP), 2.0 A (XP), 1.7 A (RxDock), none beyond 13.4 A. **Measured
  on the pre-repair run and not recomputed since**, so it is evidence that the
  search finds the site, not a current figure.
- **Inputs and program versions are now frozen and checked.** `inputs.sha256`
  records sha256 for all 2422 files a run reads and the versions of all four
  programs; every docking entry point verifies it and aborts naming what moved.
  Added 25 December, after this document's other checks.

## Fault 1: 18 ligands were docked in pieces

**18 of 210 docking inputs are not a single connected molecule.** They are the
metal complexes whose dative bonds were never perceived -- 3 or 4 disconnected
fragments each. RxDock and the Vina family dock one connected ligand, so they
kept the largest piece and dropped the rest:

| instance | parts | docked | of the whole ligand |
|---|---:|---:|---:|
| `7V3T_5L1_A101` | 3 | 15 atoms | 38% |
| `5MVB_AUZ_A103` | 3 | 14 | 44% |
| `5LS8_KSB/QHL` (6 inst) | 4 | 24 | 45% |
| `5CCW_51O` (3 inst) | 3 | 15 | 48% |
| `6H5R_FTQ` (4 inst) | 3 | 10 | 48% |
| `5Z8F_9F0` (3 inst) | 3-4 | 40-47 | 66-77% |

The inputs on disk are complete -- `prep/lig_v2000/5LS8_KSB_A101.sdf` has all
39 carbons and the ruthenium. The programs discarded the fragments themselves,
and not even consistently: for `7V3T_5L1_A101` RxDock kept the platinum piece
and Smina kept a different piece with no metal at all.

Those instances score `inf` and are counted as misses, in the denominator.
**RxDock carries 18 such automatic misses, Smina and Vinardo 14 each.**

> **Resolved.** `metal_fix.py` restores the dative bonds and removes the
> spurious protons, and the fragmented-input count went from 18 of 210 to
> **zero**. The sentence above is true of the run it measured and false of
> every run since; it is kept because it is the evidence for the repair. What
> remains is eleven `inf` rows from a different cause -- reference and pose
> topology derived at different times -- which QC2.md accounts for row by row.

## Fault 2: Glide XP strips the metal bonds on output

A second, independent 18 instances -- the metal complexes whose perception
*worked* -- are unscoreable in the XP arm only. For `2MCC_RUL_A101`:

- reference: `[Ru+2]123(N4=c5c(=CC=C4)...` -- one connected complex
- **SP pose: identical**, bonds preserved, scores 
- **XP pose: `[Ru+2].[Ru+2].n1cccc2c1c1ncccc1...`** -- the dots are
  disconnected fragments; XP wrote the poses with the metal bonds removed

`obrms` cannot match a fragmented pose to a connected reference, so it returns
`inf`. **XP carries 18 automatic misses that SP does not**, for a reason that
has nothing to do with XP's scoring.

## What faults 1 and 2 do to the headline

> **Superseded, and the conclusion below should not be quoted.** This section
> removed 41 metal instances to get a comparison free of the metal faults. That
> subset was itself an artefact: dropping 41 instances removes different things
> from different arms, so the table below measures the exclusion as much as the
> scoring. With the metal complexes **repaired rather than removed**, Glide SP
> and RxDock are not separable on best-of-10 -- 79 hits against 82 of the same
> 178, discordant 27:30, p = 0.791. RESULTS.md carries that comparison and this
> one is kept only as the record of a ranking that moved twice under changes
> that had nothing to do with the scoring functions.

Glide SP is the only arm carrying no artefactual misses. Removing the 41 metal
instances gives the comparison free of all three metal faults:

| arm | all 206: top-1 / best-10 | 165 non-metal: top-1 / best-10 |
|---|---:|---:|
| Glide SP | 21.0% / 44.3% | **24.0% / 47.3%** |
| Glide XP | 13.6% / 29.0% | 15.2% / 32.5% |
| RxDock | 12.1% / **42.7%** | 11.5% / 45.5% |
| Vinardo | 13.0% / 28.0% | 11.7% / 27.6% |
| Vina | 11.0% / 26.5% | 9.2% / 25.2% |

**The claim that RxDock beats Glide SP on best-of-10 does not survive.** It
reverses: 47.3% against 45.5%. RxDock's apparent lead came from Glide XP and
the free programs carrying artefactual zeros that Glide SP did not. The two
are close, and "a free program comes within two points of Glide on best-of-10"
is still a real and reportable result -- but it is not a win, and the earlier
version of this table should not be quoted.

**And that reversal did not survive either.** Repairing the metals instead of
excluding them puts the two back level, with RxDock nominally ahead by three
hits and no significant difference. So this number has now read three ways --
RxDock ahead, Glide ahead, tied -- under three treatments of the same metal
problem, and only the third was measured on inputs that were chemically
correct. The paper reports the third and reports that it moved.

## Fault 3: the programs were not asked the same question

**Superseded -- and the conclusion was wrong. See BOX.md.**

The search volumes do differ in kind: Glide confines the ligand centre to a
12 A inner box, RxDock uses a mapped cavity plus 8 A, and Smina's
`--autobox_add` of `span/2 + 4` gives a ~48 A edge, 3.5x the volume. Smina
puts 10 top poses more than 15 A from the crystal ligand and Vinardo 11, out
to 21.4 A, where Glide and RxDock never exceed 13.4 A.

What was wrong was the inference drawn from it -- that part of Smina's deficit
was therefore the harder question rather than its scoring. Re-running both
arms in Glide's literal box made Smina no better and Vinardo **significantly
worse** at top-1 (9 hits lost, 0 gained, p = 0.0039), because Vina samples
torsions inside the box while Glide places pre-built conformers, so the same
cube constrains it harder. The loose box is Smina's best case, not a handicap.


## The no-pose class is explained

Glide writes a `_skip.csv` per instance, which nobody had read. All 29 SP
no-pose instances carry the identical message:

> `ROUGH POSE REFINE FAILED` -- "No poses survived greedy-score screening.
> No further scoring done."

So Glide did generate rough poses and its own greedy pre-screen rejected every
one. That is a scoring-stage rejection, not a sampling failure, which is a
much more interesting finding than "Glide failed": for 29 of 206 quadruplex
complexes Glide's pre-filter discards poses it never scores, including
`3R6R`, where the crystal pose scores -6.23 when placed in place.

The class is enriched in charge and concentrated in a few compounds.

**Superseded twice.** The figures were first +3.14 against +1.43, computed
before the metal charges were repaired -- inflated by the very perception bug
METALS.md documents, with a +12 in the set that was an artefact. Recomputed
against the corrected charges they read +2.29 across 31 no-pose instances
against +1.30 for the 179 that docked. **Recomputed again on the clean pass,
where SP poses 181 of 210: mean +2.24 across the 29 no-pose instances against
+1.38 for the 181 that docked, median +2 against +1, maximum +6 in both
groups.** The enrichment survives all three recomputations, which is the point
worth keeping: a ligand Glide refuses carries about one more positive charge
than one it poses, and the effect was never an artefact of the charges even
when their values were.

By compound, on the clean pass: `MMP` fails 10 of 13, `9F0` 5 of 5, `LG1` 3 of
12, `0K8` 2 of 2, `D6F` 2 of 2. `51O`, which failed 2 of 3, now poses all
three -- those are the two recoveries RESULTS.md cannot account for.

## Smaller things

- ~~**The `NUCLEIC_ACID_MODE` arms were never run.**~~ **They have been.** Both
  were docked in the clean pass, 181 and 188 of 210, and both are in the
  headline table. Nucleic-acid mode changes nothing measurable: SP 20.8% vs
  SP+NA 20.2% top-1 (p = 1.000), XP 15.8% vs XP+NA 16.8% (p = 0.845). A useful
  negative result, and a clean comparison -- all 210 inputs differ in that one
  keyword and nothing else.
- ~~**Hit flags use a strict `<`.**~~ **Wrong on both counts.** `score_poses.py`
  tests `t1 <= cut`, which is inclusive, and the two instances named here do not
  sit at 2.0000: `2JT7_DMY_B7` SP best-of-10 is **2.003** and `2MB3_L2H_A25` XP
  top-1 is **2.002**. They are misses by three and two thousandths, not by a
  convention. The error came from reading two-decimal output, which printed
  both as "2.00"; the file now prints three decimals for exactly this reason,
  and no row in the current `pose_rmsd.tsv` sits exactly on its cut. The
  convention still belongs in the methods -- it is inclusive -- but it accounts
  for no discrepancy, because there is none.

## What I did not check

Interaction geometry beyond centroid distance -- no check that poses stack on
the terminal G-tetrad rather than merely sitting near it, which is the
chemically meaningful test for this target class and would need a tetrad-plane
calculation per instance.
