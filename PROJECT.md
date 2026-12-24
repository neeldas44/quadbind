# QuadBind — where the project stands

A curated structural benchmark of G-quadruplex–ligand complexes, and a systematic
assessment of how well docking and scoring work on quadruplex targets.

**Where it goes.** Briefings in Bioinformatics first, asking for an APC waiver before
submission. If that does not come off, in rough order of fit:

| venue | why it fits |
|---|---|
| **J. Chem. Inf. Model.** | the natural home for a docking benchmark; publishes exactly this |
| **J. Chem. Theory Comput.** | fits if the emphasis lands on scoring-function behaviour |
| **Structure** | fits if the emphasis lands on the structural curation and the tiering |
| **Biophysical Journal** | fits, but the method-assessment angle is the weakest match |

The work does not change with the venue. What changes is which half leads: the curated set,
or the assessment of the methods against it.

This file is the map. `README.md` is the working log, with the evidence and the arguments
behind every decision. `MAESTRO.md` is the bench protocol — what to click, in what order.

---

## Why this project exists

The G4 ligand literature docks things constantly and almost never says whether the docking
worked. There is no standard set of quadruplex complexes to test against, no agreed
success threshold, and no published account of where these methods fail on this target
class. Meanwhile a quadruplex is exactly the target docking programs were not built for:
a polyanionic, highly symmetric, largely flat binding surface with a potassium channel
running through it, bound by flat cationic ligands.

So the question the paper answers is narrow and checkable: **given a deposited
quadruplex–ligand complex, can current docking software put the ligand back where the
crystallographer or spectroscopist found it?**

Everything here is CPU-only by design. No GPU is needed at any stage.

---

## The path being followed

```
  collect  ->  triage  ->  curate  ->  prepare  ->  dock  ->  score  ->  write
   DONE        DONE        DONE        DONE        DONE      DONE      todo
```

1. **Collect** every PDB entry that is a quadruplex with a bound small molecule.
2. **Triage** them: is the ligand real or a crystallisation additive, is the pose
   trustworthy, does a measured affinity exist.
3. **Curate** into a benchmark with a defensible reference pose and a per-entry success
   threshold, plus the missing channel cations placed deterministically.
4. **Prepare** receptors and ligands — `prep_all.py`, scripted rather than by hand, so
   the preparation can go in the paper and be repeated.
5. **Dock** with four Glide arms, Smina under two scoring functions, and RxDock.
6. **Score** poses against the deposited reference, and classify the failures.
7. **Write** it up.

---

## What is done

### The benchmark set

**126 dockable entries, 210 ligand instances**, from 154 structures screened.
113 instances come from X-ray, 97 from solution methods.

Every instance carries a reference pose, a success threshold, and a pose-quality tier:

| tier | entries | meaning | how it is treated |
|---|---:|---|---|
| **A** single pose | 61 | occupancy 1, no alternates, RSCC ≥ 0.80 | headline set |
| **B** multiple positions | 11 | alternate locations or partial occupancy | reported separately |
| **C** weak density | 11 | RSCC < 0.80, the reference itself is uncertain | reported separately |
| **D** no density data | 71 | mostly NMR — nothing to validate against | scored vs model 1, with spread |

Tiers B and C were deliberately **kept**. A benchmark that drops its hard cases measures
how well a method does on the problems it was never going to get wrong.

### Things that had to be solved before any docking could be honest

- **Missing channel cations.** 59 entries have no modelled K⁺ in the channel, and docking a
  cationic ligand into an empty channel is meaningless. `ion_place.py` places them from
  guanine O6 pair midpoints: **92 ions into 53 entries**, calibrated against the 67 entries
  that already had them at **97 % recovery, 0.13 Å median error, 1 false positive in 168**.
  Six entries have no cage to fill. Every result will be reported **with and without** this
  intervention, because it is a modelling choice made to the target.
- **The NMR reference moves.** Across 63 ensembles, **11.5 % of reference poses already
  exceed 2 Å spread before any docking happens**. A flat 2 Å success threshold would be
  measuring noise on those, so each such entry carries its own threshold.
- **Affinities.** 57 measurements over 42 entries, normalised; 15 ligands have no reported
  value; 4 are permanently unrecoverable.
- **Chemical diversity, counted rather than assumed.** 44 ring systems across 99 entries
  (62 across all 126). Tier A alone has only 14, which is why tier A cannot be the headline
  set on its own.

### The docking inputs

Receptors, reference ligands and run inputs are generated and verified:

| what | count | where |
|---|---:|---|
| receptors, channel ions merged in | 126 | `dock/receptor/` |
| receptors without placed ions | 126 | `dock/receptor_noions/` |
| reference ligands (the answer key) | 210 | `dock/ref/` |
| Glide grids | 210 | `glide/grid/` |
| Glide docking inputs, 4 arms | 840 | `glide/dock_{sp,sp_na,xp,xp_na}/` |

**Programs: Glide, Smina, RxDock.** HADDOCK was deliberately excluded — it is *High
Ambiguity Driven* docking, and supplying interaction restraints in a blind pose benchmark
hands the method the answer. Vina is superseded by Smina, DOCK6 by RxDock, and gnina needs
a GPU.

The four Glide arms are SP and XP crossed with `NUCLEIC_ACID_MODE`, Glide's own
nucleic-acid scoring (electrostatics ×0.75, van der Waals ×1.75), which is off by default
and which a quadruplex paper would be asked about if it were ignored.

### Three silent failures caught by testing rather than reading

These are in the paper because they would have changed somebody's results:

- **RxDock would have docked into a positively charged quadruplex.** Its charge table
  assigns phosphate charges by residue name, and ships RNA names (`A`, `G`, `O1P`). Every
  receptor here is DNA (`DA`, `DG`, `OP1`). Unpatched, RxDock assigned **8** formal charges
  to a whole receptor — the four K⁺ ions, net **+4** — instead of **96**, net ≈ **−40**, and
  would have repelled exactly the cationic ligands this benchmark is made of. It completes
  and reports plausible scores either way.
- **Five ligands vanished into their own receptors.** The five entries with no legacy PDB
  file are exactly the five with five-letter chemical component codes, which the PDB
  residue-name field cannot hold. Truncated to three letters, they stopped matching and
  were filed as nucleic acid. 204 reference ligands were written where 210 were expected,
  with no error.
- **An altloc filter erased a ligand.** 6KN4 deposits its daunomycin entirely under
  altloc `D`; keeping only altloc `A` or blank deleted it silently.

---

## What remains

### 1. Structure preparation in Maestro — done, and scripted rather than by hand

126 receptors and 210 ligands, worked in batch order from `dock/instances.tsv`:

| batch | entries | instances | what is different |
|---|---:|---:|---|
| `1-routine` | 80 | 128 | nothing — the standard recipe |
| `2-oversize` | 17 | 21 | same prep, wider box at grid generation |
| `3-metal` | 17 | 36 | ligand bypasses LigPrep, charge set by hand |
| `4-special` | 12 | 25 | needs a decision first |

Export `prep/rec/<id>.pdb`, `prep/rec/<id>.mae` and `prep/lig/<instance>.sdf`, then run
`python check_prep.py` **after each batch**. It compares what came out of Maestro against
the deposited file and fails on lost channel ions, deleted atoms, an unprepared file, a
ligand left inside the receptor, or extra ligand states.

~~`8GP7` and `8IJC` are covalent and are excluded rather than prepared.~~

**That is not true, and it was never true.** Both are in `dock/instances.tsv`, both were
prepared, and both were docked non-covalently in all nine arms. `8IJC_Q3Z_A101` is scored
a best-of-10 hit by XP and `8GP7_JOC_A101` a top-1 hit by RxDock -- hits for reproducing,
without a covalent bond, the pose of a ligand that is covalently attached. Two instances
cannot move a headline, but a sentence asserting an exclusion that was not performed is
worse than no sentence: it is the kind of claim a reviewer checks.

**Decided 25 December: both stay in the set, flagged `COVALENT` in `flags.tsv`, and
every reported figure is broken out clean against flagged.** One policy for all sixteen
wrongly-included instances rather than two.

### 2. The docking runs

Four Glide arms, Smina under Vina and Vinardo, RxDock. Both free programs are installed and
smoke-tested in WSL; Glide is verified end to end on this machine.

Rough cost: SP ≈ 1 h per arm, XP ≈ 7 h per arm, by extrapolation from one ligand. Run arms
one after another — parallel arms contend for the same Glide licence tokens.

**Measured, from the clean pass's own log, at `-Jobs 6`: SP 17 min, SP+NA 17 min, XP 52
min, XP+NA 59 min, RxDock 3 min.** The extrapolation from one ligand was out by four to
eight times, in the pessimistic direction. Kept so the estimate and the measurement can
be compared.

### 3. Scoring and analysis

- Pose RMSD against the deposited reference, per-entry threshold, with and without placed ions
- A **failure taxonomy** — the actual contribution. Not "method X scored 54 %" but *which
  kinds of quadruplex complex break which programs, and why*
- One Glide arm must be **declared primary before the results are seen**, not after

### 4. Known gaps and open decisions

- **The scoring-power arm is dead.** Only 8 entries carry a comparable affinity *and* are
  dockable *and* have a channel ion *and* are not metal complexes. Not enough. Cut it and
  say why, rather than reporting a correlation over 8 points.
- **The two Glide arms run on two different engines.** In 2025-3, SP runs the optimized
  backend and XP runs the legacy one. There is no flag that reconciles them, so any SP-vs-XP
  difference is partly a backend difference. This has to be disclosed.
- **XP is deprecated** in 2025-3 and prints a warning. It is kept because it is the mode
  most of the literature being audited used. The build number and the warning belong in
  the methods section.
- **The metal entries are partly undockable, and that is a finding.** Tested on three:
  platinum (`6LNZ`) docks cleanly; the gold complex (`6H5R`) is pulled apart by the
  Protein Preparation Wizard into two metal-free fragments with the gold left in the
  receptor, silently; and the large ruthenium complex (`6RNL`, 51 atoms, +2) cannot be
  placed by Glide at all under any sampling setting, in its own site or a foreign one.
  Five more large Ru entries are likely to behave the same way. Report "no pose" and
  "wrong pose" as different failures.

  **The `6RNL` half is now wrong.** After the metal repair it places three of its four
  instances in both SP and XP, and `5LS8` places all six of its own. The refinement
  failure was caused by coordination spheres our preparation had mis-perceived, not by
  the ligand's size. Three entries still produce nothing in either precision -- `8P6B`,
  `5Z80`, `5Z8F` -- and atom count does not explain which: `5LS8` at 53 atoms docks
  everywhere, `5Z80` at 61 nowhere. See MAESTRO.md §1b for the per-entry table. The
  "no pose" vs "wrong pose" instruction stands and is what the taxonomy does.

---

## The rule this project runs on

Every number here was produced by code that is in the repository and has a self-test, or by
a command that was actually run on this machine. Where something was assumed and later
measured, the measurement replaced the assumption and the correction is recorded.
That is the only reason a benchmark is worth more than the papers it audits.
