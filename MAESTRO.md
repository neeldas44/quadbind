# Running QuadBind in Maestro

Everything below is computed from the 154 benchmark structures, not from general
docking advice. Per-entry numbers are in **`maestro_runsheet.tsv`** — one row per ligand
instance, with the grid centre, box size, charge, and the RMSD cutoff that entry earns.

**126 entries carry a real ligand; 210 instances in total. After ion placement, 69 entries are
ready to dock** — up from 28. What remains is below, in the order it bites.

Nine components were removed from an earlier draft of this sheet because contacting the DNA is
not the same as being a ligand: glycerol, PEG, tetraethylene glycol, MPD, spermine (both
forms), HEPES, thymidine and cobalt hexammine. They all touch the nucleic acid; none is a drug.

**Size and diversity both have to be quoted: 99 entries after exclusions, but only 44 distinct
ring systems, with the top five covering 38 %.**

---

## 1. Before Maestro opens: three blockers

### 1a. 59 entries have no channel cation — this is the big one

A G-quadruplex holds together because K⁺ sits *between* the tetrads, coordinated by eight
guanine O6 carbonyls. Strip those ions and the channel becomes eight unbalanced carbonyl
oxygens pointing at each other: a deep artificial negative well running down the middle of the
target. Glide will find it. Cationic ligands — which is most of this set — will be threaded
into the channel and scored brilliantly, and the run will look like it worked.

I measured this rather than assuming it: a cation counts as structural only when ≥4 guanine O6
atoms lie within 3.5 Å. **59 of the 126 dockable entries have none**, almost all solution NMR
(NMR rarely sees the ion directly, so depositors often leave it out).

**This is now done.** `ion_place.py` has placed **92 ions into 53 of the 59 entries**. Merge
`ions_placed/<entry>.pdb` into the prepared receptor — they are plain HETATM K records, written
as a fragment so the deposited coordinates stay untouched and the addition stays visible.

The placement was calibrated before being trusted: run blind on the 67 entries whose ions *are*
deposited it recovers **97 %** of inter-tetrad ions to a **median 0.13 A**, with one predicted
site of 168 lacking a deposited ion. Restrained-minimise after merging.

**Report every result both ways — with and without the placed ions.** The run sheet keeps
`ions_deposited`, `ions_placed` and `ions_source` as separate columns precisely so this is
auditable. Adding 92 atoms to 53 targets is a modelling intervention on the benchmark; if it
is not declared, a reviewer will read it as tuning the target to the method, and they would be
right to.

**Six entries have no cage to fill** and should be excluded rather than forced: `3QCR` and
`3TVB` (too few guanines in the asymmetric unit — generate the biological assembly first),
`2KVY`, `6KXZ`, `6SX3`, `7CSK` (2-5 coordination anywhere). Flag: `NO_CHANNEL_ION`.

> **This exclusion was never carried out.** All six are in `dock/instances.tsv` and all
> **14 of their instances were docked in every arm**, each with `ions_deposited 0` and
> `ions_placed 0`. So fourteen instances went through the pipeline in exactly the state
> the top of this section says makes a run meaningless.
>
> **What they actually do is the opposite of what this section predicts.** The warning
> above is that an empty channel is a deep artificial negative well, that Glide will find
> it, and that cationic ligands will be threaded into it and "scored brilliantly" -- an
> inflated success rate. Measured on the clean pass, best-of-10, the no-cation subset is
> *far worse* than the rest in every one of the nine arms:
>
> | arm | no cation (n=14) | the rest | arm | no cation (n=14) | the rest |
> |---|---:|---:|---|---:|---:|
> | SP | 21.4% | 46.9% | RxDock | 28.6% | 49.5% |
> | XP | 7.1% | 34.5% | Vina | 7.1% | 31.5% |
> | SP+NA | 21.4% | 45.7% | Vinardo | 0.0% | 34.2% |
>
> Including them therefore *depresses* the headline by 1.5-2.5 points rather than
> inflating it (SP best-of-10 44.9% with, 46.9% without). The predicted artefact did not
> materialise. That is worth saying plainly: a mechanism argued from first principles,
> and a reasonable one, did not survive measurement.
>
> It does not make keeping them right. They are confounded several ways at once -- `6KXZ`
> and `7CSK` are also on the ambiguous-reference list below, `3QCR` and `3TVB` also need
> the biological assembly built -- so the subset cannot be read as a clean "no cation"
> result either.
>
> **Decided 25 December: keep them in the set and report them apart.** Dropping
> instances that are depressing the headline is the move a reviewer is trained to look
> for, and this project's own rule is that hard cases stay. `flags.py` derives the
> subset and writes `flags.tsv`; `python3 flags.py --check` re-derives it and fails if
> any count moves. See RESULTS.md, "The headline tie is two opposite results
> cancelling" -- splitting on these flags turned out to matter far more than the
> fourteen instances themselves did.

### 1b. 23 entries are metal complexes — OPLS4 cannot type them

Ru, Pt, Au, Ir, Ni, Cu, Co: **20 distinct ligands across 23 entries, 45 instances**. OPLS4 has
no bonded parameters for polypyridyl metal centres. LigPrep will either refuse them or invent
something.

Worse, **the deposited SMILES charge is wrong for these.** The CCD writes dative
metal–nitrogen bonds as charge-separated, so λ-[Ru(tap₂-dppz-CN)]²⁺ is stored with six `[n+]`
centres and a neutral Ru — anything reading it literally builds a 6+ ion and the Coulomb term
becomes fiction. The run sheet puts `CHECK` in the charge column for every one of them rather
than a number I don't trust.

Treat these as a **separate, explicitly reported subset**. "Current docking cannot handle
metal G4 binders" is a legitimate result for the paper — burying them in the main average is
not. Flag: `METAL`.

#### Measured, on three of them

Pt (`6LNZ`), Ru (`6RNL`) and Au (`6H5R`) were prepared and docked for real. The prediction
above was half right and half wrong, and both halves matter.

**OPLS4 types them fine.** No force-field complaint on any of the three, and Glide reads a
coordinated metal as a metal centre without being told to. `6LNZ`'s Pt complex docks
cleanly: 27 heavy atoms, formal charge 0, GlideScore −8.54.

**But the Protein Preparation Wizard pulls a metal complex apart.** `6H5R`'s ligand is a
gold(I) bis-carbene, 21 heavy atoms with the Au at the centre. After prepwizard it is
**two separate 10-atom carbene fragments with no metal**, and the gold atom has been
absorbed into the receptor. Nothing warns you. Export that and you dock half a molecule
into a target that now has an extra gold atom bonded to nothing, and it scores.

Check every metal export against `dock/ref/<instance>.pdb` for heavy-atom count **and** for
the metal itself. `check_prep.py` catches the count; the metal needs an eye.

**And Glide cannot place the large ruthenium complexes at all.** `6RNL`'s RKL, 51 heavy
atoms, charge +2, fails with

    SKIP LIG 1: ROUGH POSE REFINE FAILED

under `confgen`, under `rigid`, with `EXPANDED_SAMPLING`, and with `NENHANCED_SAMPLING 4`.
It is the ligand and not the site: the same ligand fails in `6LNZ`'s grid too, while
`6LNZ`'s Pt ligand docks in `6RNL`'s grid. Every rough pose fails refinement and no pose is
reported.

That likely takes out the other large Ru entries -- `5LS8` (53 atoms), `7OTB` and `8P6B`
(61), `2MCC` and `2MCO` (80) -- and possibly `5Z80`/`5Z8F` (61 atoms, three Pt). **This is a
result, not an obstacle.**

> **Measured after the metal repair, 25 December: the prediction above is mostly wrong,
> including for `6RNL` itself.** Poses produced, of inputs, in the clean pass:
>
> | entry | SP | XP | | entry | SP | XP |
> |---|---|---|---|---|---|---|
> | `6RNL` | 3/4 | 3/4 | | `5Z80` | 0/1 | 0/1 |
> | `5LS8` | 6/6 | 6/6 | | `5Z8F` | 0/4 | 0/4 |
> | `2MCC` | 1/1 | 1/1 | | `8P6B` | 0/1 | 0/1 |
> | `2MCO` | 0/1 | 1/1 | | `7OTB` | 0/1 | 1/1 |
>
> `6RNL`, the entry this whole paragraph was built on, now places three of its four
> instances in both precisions, and `5LS8` places all six. The `ROUGH POSE REFINE FAILED`
> above was real, but it was a consequence of the metal bonds our own preparation had got
> wrong, not of the ligand's size: repairing the coordination spheres fixed it. The
> prediction survives only for `8P6B`, `5Z80` and `5Z8F`.
>
> The claim worth keeping is the narrow one: **size alone does not stop Glide here, and
> the failures that remain are not explained by atom count** -- `5LS8` at 53 atoms docks
> in every arm while `5Z80` at 61 docks in none. Left in place because the reasoning was
> sound on the evidence then available, and because the correction is the point. A benchmark whose job is to say where docking fails has just
found a class where one of the three programs returns nothing at all. Record the skip
reason verbatim per instance; "no pose" and "wrong pose" are different failures and the
taxonomy must not merge them.

### 1c. 31 ligands are longer than Glide's default box

Glide ships set to dock ligands ≤ 20 Å. **31 instances across 24 entries exceed that**, up to
**26.2 Å** (`3T5E`/T5E). They will be silently rejected or clipped. The run sheet's
`outer_box_A` column gives the size each one needs (ligand span + 6 Å each side); the largest
is **38 Å**. Flag: `OVERSIZE_LIGAND`.

---

## 2. Receptor preparation

**Import `dock/receptor/<pdb_id>.pdb`, not the raw PDB entry.** `split.py` writes one of
these per entry: model 1, hydrogens stripped, one alternate location per atom, waters gone,
the cognate ligand and the nine additives removed, groove and surface cations removed, the
structural channel cations kept, and `ions_placed/<entry>.pdb` merged in. Modified
nucleotides stay, because the filter is an exclusion list — an inclusion list would have
deleted part of the strand.

It also writes `dock/receptor_noions/<pdb_id>.pdb`, the same file without the placed ions, so
the both-ways comparison needs no second preparation pass, and `dock/ref/<id>.pdb`, the
reference ligand in **deposited** coordinates. Never prepare, minimise or protonate the
reference: it is the answer key, and the moment it is touched the RMSD measures preparation
instead of docking. `dock/instances.tsv` indexes all 210 with the span and cutoff each needs.

One trap it already caught: the five entries with no legacy PDB file (`26JR`, `26JT`, `9C73`,
`9E8E`, `9L4E`) are exactly the five with **five-letter CCD codes**, which the PDB residue
field cannot hold. Their ligands are written with residue name `LIG` and the true component
id in a REMARK and in `instances.tsv`.

Then **do not run Protein Preparation Wizard on defaults.** Specifically:

- **Do not let it delete the ions.** Waters go; K⁺ and Na⁺ must stay. Check the het list before
  you accept.
- **Do not run "Generate het states with Epik"** on the receptor pass — it will attack the
  ions and the cognate ligand.
- **Do not run Prime loop/side-chain filling.** It is meaningless for DNA and can corrupt
  backbone geometry.
- **Check bond orders on modified nucleotides.** PPW assigns from the CCD; the modified
  residues in this set are where it goes wrong.
- **Waters:** delete beyond 5 Å of the ligand. G4 groove waters are rarely load-bearing for
  docking and they cost you grid volume.
- **pH 7.4**, phosphates deprotonated. A 22-mer receptor sits around −21 net; that is correct,
  not a bug, but it means the Coulomb term dominates and cationic ligands will always score
  well. This is exactly the bias the benchmark exists to expose, so do not "fix" it.
- **Restrained minimisation**, OPLS4, heavy-atom RMSD **0.30 Å**. If tetrads distort, tighten
  rather than loosen — a splayed tetrad invalidates the pose comparison.

## 2a. This is now scripted — `prep_all.py`

**Sections 2 and 4 describe what the preparation does, not what you have to click.**
`prep_all.py` runs the Protein Preparation Wizard and LigPrep from the command line, with
the same settings for all 126 entries, and writes `prep/rec/<id>.{mae,pdb,mol2}` and
`prep/lig/<instance>.{mae,sdf,mol2}`.

    $SCHRODINGER/run prep_all.py --jobs 12

That change is not about saving effort. 126 receptors prepared by hand over several
sittings cannot be written into a methods section and cannot be repeated by a reviewer,
which for a benchmark whose entire argument is reproducibility is a hole in the middle of
the paper. A script can be published.

What it does per entry, and why:

- **One prepwizard run, on the complex, not two runs.** The ligand only gets correct bond
  orders when it is prepared inside the structure; a PDB has none, and `structconvert`
  invents none. The receptor is then rebuilt by keeping exactly the residues
  `dock/receptor/<id>.pdb` holds, so it matches the benchmark's own definition of the
  target by construction.
- **`-noimpref`.** No restrained minimisation. A pose benchmark compares docked coordinates
  against deposited ones, and relaxing the structure first moves the answer key.
- **`-noepik` on the complex, Epik inside LigPrep.** Ionisation is decided once, at one
  stated pH, where it can be reduced to one state — §4's rule, applied uniformly.
- **Ligands matched to prepared residues atom by atom, not by residue name.** This is the
  part that matters most. prepwizard breaks the Au–C bonds of `6H5R`'s gold bis-carbene and
  gives the gold a residue of its own; a residue-name or centroid match then hands back a
  10-atom fragment with no metal, and the benchmark docks half a molecule. Because
  `-noimpref` leaves every heavy atom where the depositor put it, each deposited atom can
  be matched to the prepared atom standing on it, whatever residue preparation decided it
  belongs to. With that, `6H5R` comes back at its full 21 atoms with the gold in place.
- **Metal complexes bypass LigPrep**, as §4 requires, and are written straight from the
  prepared complex.
- **Resume.** An entry whose receptor and ligands already exist is skipped, so a re-run
  after a failure costs nothing for the work already done.

Three formats per ligand, all written by Schrödinger from the same prepared structure:
`.mae` for Glide, `.sdf` for Smina, `.mol2` for RxDock. Converting between them with
openbabel instead would re-perceive the bonds, and openbabel has already been caught doing
that wrong on this set.

**Run `python check_prep.py` afterwards regardless.** It compares what was produced against
the deposited files and does not care how it was made.

### The batch order, if you ever do prepare one by hand

`dock/instances.tsv` carries a `batch` column. Work it in that order: the uniform recipe
first, so most of the set is finished before you meet anything that needs thought.

| batch | entries | instances | what is different |
|---|---:|---:|---|
| `1-routine` | 80 | 128 | nothing — section 2 as written, unchanged |
| `2-oversize` | 17 | 21 | same prep; the box changes at grid generation, not here |
| `3-metal` | 17 | 36 | ligand bypasses LigPrep; formal charge set by hand from the compound name |
| `4-special` | 12 | 25 | needs a decision before you start — see §7 |

Export, with exactly these names, or the run scripts will not find them:

- **`prep/rec/<pdb_id>.pdb`** — the prepared receptor, hydrogens included, channel ions
  still in it. One per entry, so an entry with three ligand instances is prepared once.
- **`prep/rec/<pdb_id>.mae`** — the same prepared entry, exported again. Glide's grid
  generation reads this one; `check_prep.py` and the two free programs read the PDB.
- **`prep/lig/<pdb_id>_<comp>_<chain><resseq>.sdf`** — one file per instance, named exactly
  as the `ref_file` column but with `.sdf`. One state per ligand.

**Then run `python check_prep.py`, after every batch rather than at the end.** It compares
what you exported against the deposited file and fails on: channel ions deleted, heavy atoms
deleted, no hydrogens (so the file was never prepared), a ligand left inside the receptor,
more than one state per ligand, and a ligand whose heavy-atom count no longer matches the
deposition. It writes `prep_check.tsv` and exits non-zero.

That check exists because the Wizard deletes the ions on defaults and the result still looks
like a quadruplex, still docks, and still produces numbers. Verified against a receptor with
its ions stripped: *channel ions lost: 0 of 4 left; 4 heavy atoms deleted*.

## 3. Grid generation

- **Centre** on the deposited ligand centroid. `grid_x/y/z` in the run sheet, per instance.
- **Outer box**: `outer_box_A` per instance. Do not use one global box.
- **Inner box**: 10 Å is fine below ~20 Å span; raise to 12–14 Å for the oversize set.
- **Keep the channel ions inside the receptor** at grid generation. They are part of the target.
- **No constraints** in the primary arm — no metal coordination, no H-bond constraints. A
  constrained run is a legitimate second arm, reported separately; it is not the baseline.
- Leave vdW scaling at default (1.0, 0.25 partial-charge cutoff) for the primary arm.

**The 210 grid input files are already written**, by `python glide_inputs.py`, into
`glide/grid/<instance>.in` -- one per ligand instance, not one per entry. 48 entries hold
more than one ligand and their site centres sit a median 18.3 A apart (max 81 A, 8TWH), so
a single grid per entry would dock half the benchmark into a box its ligand is not in, and
Glide would return poses rather than an error.

Every centre was checked against `maestro_runsheet.tsv` and all 210 agree within 0.06 A.
The centroid is not the centre of the ligand's bounding box -- they differ by up to 3.0 A
on 3QCR -- so the generator also measures, per instance, the gap between the outermost
ligand atom and the box wall, and refuses to write a file below 2 A. The tightest in the
set is 3CDM at 4.0 A, so nothing was dropped. Inner boxes came out 10 A on 179 instances,
12 A on 24 and 14 A on 7.

Then, from the project root:

    powershell -File glide/run_grids.ps1

It skips, loudly, any instance whose receptor is not prepared yet, and skips silently any
grid already built, so it is safe to re-run after each prep batch.

**This needs `prep/rec/<pdb_id>.mae` as well as the `.pdb`.** Glide will not take the PDB,
and will not take a `.mae` made by `structconvert` either. Both die at

    FATAL mmlewis_apply(): Unable to handle mol 1

because neither carries bond orders. Only a real Protein Preparation Wizard run produces a
receptor Glide will build a grid from. Tested on 1L1H: the converted file dies on the Lewis
structure, the prepared one gives a 10 MB grid in a few seconds.

**All of this was run, not read off a tutorial.** Every keyword was checked against
`glide.exe -gridgen-keywords` and `-docking-keywords` on the installed Suite 2025-3, and
one grid was built end to end before 210 were generated. Two things that turned up:

- The Windows launcher is **`glide.exe`**. There is no `glide.bat`.
- **`SCHRODINGER` is not set as an environment variable on this machine.** The installer
  does not create one; the Schrodinger Command Prompt shortcut sets it for its own shell,
  and Maestro never needs it. Both drivers therefore find the install themselves, and say
  so on the first line of their output.

### The docking inputs

`glide_inputs.py` also writes four docking arms, 210 instances each, 840 files. From the
project root, one arm at a time:

    powershell -File glide/run_dock.ps1 dock_sp      # SP, Glide default
    powershell -File glide/run_dock.ps1 dock_sp_na   # SP, NUCLEIC_ACID_MODE
    powershell -File glide/run_dock.ps1 dock_xp      # XP, Glide default
    powershell -File glide/run_dock.ps1 dock_xp_na   # XP, NUCLEIC_ACID_MODE

Every arm writes `NUCLEIC_ACID_MODE` explicitly, including the two that set it to Glide's
own default of `False`. An input file that records the setting it is not using can be told
apart from one written before anybody knew the setting existed.

Each job is launched from inside its arm directory, because Glide has no output-directory
keyword: `<jobname>_lib.sdf` and `<jobname>.csv` are written wherever the job started, and
from the root that would be 420 files in the project directory. The paths inside the `.in`
files are written relative to the arm directory to match. Verified on 1L1H: the grid
resolved and loaded (88x88x88 fine grid) from `../grid/`, and the ligand from
`../../prep/lig/`.

Poses come out as `ligandlib_sd` -- the ligand alone, in SDF -- because what reads them
next is a plain Python RMSD script, not Maestro. Ten poses per ligand, so top-1 and
best-of-N come from one run.

**XP is deprecated in 2025-3.** `PRECISION` lists only `SP` and `HTVS`; XP still runs and
still loads GlideScore XP5.0, but prints

    *** WARNING *** XP mode is deprecated. Please use SP instead.

SP stays the primary arm and XP is the second arm, decided and kept. The deprecation is a
result, not a reason to drop it: XP is the mode most of the G4 docking literature this
benchmark is measured against was run in, so dropping it would make QuadBind
non-comparable with the very papers it audits, and a quadruplex set is exactly where XP's
extra desolvation terms might or might not earn their cost. That is a question worth an
answer.

What this obliges the methods section to say, in these terms:

- Glide 2025-3 **build 131**, `PRECISION XP`, which emits
  `*** WARNING *** XP mode is deprecated. Please use SP instead.`
- XP runs on **GlideScore XP5.0**, and on the legacy backend: SP in 2025-3 runs the
  optimized Glide that became the default this release, so **SP and XP are not two settings
  of one engine here** and the difference between the arms is not only the scoring function.

State it plainly rather than let a reviewer find it. Concealing a deprecation warning is
the kind of thing that costs a paper more than the warning ever would.

**`-new` does not fix this.** `glide.exe -h` advertises `-new` as "Run new Glide backend".
Passed with `PRECISION XP` it is accepted without complaint, and changes nothing: the log
still says `Glide Extra Precision Mode active` and `GlideScore version XP5.0 will be used`,
and never `Running the optimized Glide.` There is no `-old` or `-legacy` flag either, so SP
cannot be pushed onto the legacy backend to meet XP halfway. The two arms run on two
engines and that cannot be avoided from the command line. Tested on 1L1H, all three ways.

### NUCLEIC_ACID_MODE

Looking for that flag turned up a docking keyword neither of us had considered:

    NUCLEIC_ACID_MODE = boolean(default=False)  # the docking mode optimized for nucleic acids

It is a docking keyword, not a gridgen one, so it costs no regenerated grids. The GUI
equivalent is the "Use RNA receptor scoring (beta)" checkbox under More Options. It is off
by default. **The benchmark runs it both ways** -- `dock_sp_na` and `dock_xp_na` -- so the
question is answered rather than assumed. Note Schrodinger's own "(beta)", which belongs in
the methods section alongside the build number.

It is not cosmetic. The legacy backend prints what it does:

    Using nucleic acid mode:
     coeff_ec =   0.750000000000000
     coeff_evdw =    1.75000000000000
     default _ZINTE and GLIDE_POSTDOCK_ZINT set to 1.0

Electrostatics down to 0.75, van der Waals up to 1.75 -- a reweighting aimed exactly at the
problem this benchmark is made of, a polyanionic target and cationic ligands.

Measured on 1L1H, one ligand, prepared properly and docked four ways:

| arm | GlideScore | evdw | ecoul |
|---|---:|---:|---:|
| SP, mode off | -7.77 | -58.4 | -5.36 |
| SP, mode on | -8.88 | -96.8 | -1.73 |
| XP, mode off | -7.63 | -55.8 | -2.26 |
| XP, mode on | -7.33 | -91.1 | +0.38 |

The optimized SP backend does **not** print the banner, which looked at first like the
keyword being silently ignored there. It is not: SP's score moves by 1.1 units and its
van der Waals term nearly doubles. The banner is a logging difference, nothing more. Worth
recording because the obvious inference from the logs is the wrong one.

**What this does not show.** Pose RMSD against the deposited ligand on that one entry came
out 11.2 / 10.9 / 6.6 / 5.9 A for the four arms -- all failures, on 25 of 34 heavy atoms
matched by name, with no symmetry correction, from a single oversize entry. That is a smoke
test, not a result, and it must not be quoted as one. What it does establish is that the
setting moves poses as well as scores, so it is a real fork in the protocol rather than a
detail.

**This is a decision the benchmark makes rather than assumes.** A reviewer of a quadruplex
docking paper will ask why Glide's own nucleic-acid mode was or was not used, and "it
defaults to off" is not an answer. It costs one extra arm per precision -- 840 docking
inputs instead of 420, and no new grids, because the keyword does not touch the grid.

Two things to settle once there are real numbers:

- **The 17 metal-complex entries.** Down-weighting electrostatics to 0.75 plausibly matters
  most exactly where a coordinated metal carries the interaction. Report that subset apart
  from the rest rather than letting it average in.
- **What "primary" means.** With four Glide arms, the paper needs one named as primary and
  the others as comparisons, chosen on the full set and stated before the results, not
  after. Four arms and no declared primary is how a benchmark turns into a fishing trip.

## 4. Ligand preparation

- LigPrep with OPLS4, **Epik at pH 7.4 ± 0.0**. Not ±2.0 — a wide window multiplies states and
  turns the benchmark into best-of-N, which inflates success and is not comparable between
  programs.
- **One state per ligand in the primary arm.** Keep multi-state as a separate arm if you want it.
- **Retain specified chirality.** Critical here: `2MCC`/`2MCO` are Λ/Δ diastereomers of the
  same complex differing 39-fold in affinity. If LigPrep re-enumerates stereocentres you
  destroy the one clean stereochemical test in the set.
- **37 ligands are deposited neutral but carry an aliphatic amine** Epik will protonate.
  Physically that is probably right at pH 7.4, but it changes the charge relative to the
  deposited model. Decide once, apply uniformly, write it down. Marked `0?` in the run sheet.
- **Metal complexes bypass LigPrep.** Import CCD ideal coordinates, set formal charge by hand
  from the compound name (not the SMILES), hold the coordination sphere rigid.

## 4b. Which programs, and why not HADDOCK

**Glide + Smina + RxDock.** Three, not five.

- **Glide** (SP primary, XP as a second arm) — you have Maestro, and it is the commercial
  reference everyone compares against.
- **Smina, not Vina.** Vina's pain is AutoDockTools and PDBQT, not Vina. Smina is a Vina fork
  with the *identical* scoring function that reads SDF/MOL2/PDB directly — no PDBQT, no ADT,
  one static binary, command line only. It also ships Vinardo, so you get a second scoring
  function for no extra preparation. The Vina function is the one most of the G4 literature
  actually used, so it has to be in the comparison; Smina is simply the painless way to run it.
- **RxDock** — the only one of the three whose scoring function was *parameterised and
  validated against nucleic-acid targets*; it descends from RiboDock, which was built for RNA.
  Note the precise claim: it is one general function, not a separate DNA term. I checked the
  installed data files and there is no nucleic-acid scoring file — what is nucleic-acid
  specific is the CHARMM topology (`top_all22_prot_na.inp`) and the formal-charge table.
  Leaving it out would still be the real gap in the paper, but do not overstate it.

  **It needs patching before it is used, and this is measured, not predicted.** RxDock's
  `ionic-atom-charges.json` assigns the −0.5 phosphate charges by residue name, and the names
  it ships are RNA — `A`, `G`, `C`, `U` — with the pre-2008 atom names `O1P`/`O2P`. Every
  receptor here is DNA (`DA`, `DC`, `DG`, `DT`, `DI`) with modern `OP1`/`OP2`. Not one
  phosphate matches.

  Run on `1L1H` with the stock table, RxDock assigns **8 formal charges to the whole
  receptor: the four K⁺ ions, at +1 each.** A quadruplex that should sit near −40 is handed
  to the scoring function at **net +4**, actively repelling the cationic ligands that are
  most of this benchmark. With the patched table it assigns **96**: 88 phosphate oxygens at
  −0.5 plus the four ions. The run completes either way and reports plausible scores either
  way. `rxdock_params.py` builds the patched copy; `run_rxdock.sh` counts the assignments on
  the first entry and refuses to continue below 10.
  It is Linux/conda, but **WSL2 Ubuntu is already installed on this machine and `D:` is
  visible inside it at `/mnt/d`**, so there is no porting problem and no need for GOLD. Both
  non-Schrödinger programs run in that one environment:

```
curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xvj bin/micromamba
./bin/micromamba create -n quadbind -c conda-forge -c bioconda rxdock openbabel smina
```

  Smina is installed there too rather than hunting a Windows build — same binary, same
  results, one environment to describe in the methods.

Dropped: **Vina** (superseded by Smina above), **DOCK6** (Unix-only, and RxDock covers the
nucleic-acid-scoring slot), **gnina** (needs a GPU).

### HADDOCK is the wrong tool here

Not because it is weak — because it answers a different question. HADDOCK is *High Ambiguity
Driven* docking: you supply Ambiguous Interaction Restraints naming the interface residues.
In a blind pose-prediction benchmark that leaks the answer — you would tell it where the
ligand binds and then measure whether it put the ligand there. Its ab-initio mode (centre of
mass plus random AIRs) is not what the program is for and performs accordingly.

Three further blockers: small-molecule docking needs hand-built CNS topology and parameter
files per ligand, CNS has no parameters for the 20 metal complexes, and the web server's job
limits will not absorb 105 entries by three arms.

HADDOCK would be the right choice for a *different* paper — one asking how well a
restraint-driven method reproduces a known G4-ligand interface given NMR chemical-shift
perturbations as input. That is a real question. It is not this benchmark.

## 5. The runs

- **Glide SP as primary.** Run XP too, but expect it to do *worse*: XP's desolvation penalties
  are parameterised on enclosed protein pockets, and a G-tetrad face is a flat, solvent-exposed
  stacking platform. If XP underperforms SP, that is a finding, not a mistake.
- **Cognate redocking first** — each ligand back into its own structure. That is the baseline;
  cross-docking is a harder, separate arm.
- **Write 10 poses per ligand.** Report **top-1 success** and **best-of-10 sampling success**
  separately. The gap between them is the single most informative number in the paper: it
  separates "cannot sample the pose" from "samples it but cannot rank it", and almost nobody
  reports both.
- **Both pipelines are tested end to end**, on `1L1H`/`PYN` with openbabel standing in for
  Maestro: Smina returns 5 poses under both functions (top −9.5), RxDock 3 poses (−33.1).
  The stand-in inputs were deleted afterwards — `prep/` must come from Maestro.
- **This RxDock does not match any rDock tutorial you will find.** The commands are
  `rxcmd cavity-search` and `rxcmd dock`, not `rbcavity`/`rbdock`; the receptor parameter
  file is **JSON**, not `RBT_PARAMETER_FILE_V1.00`; `RBT_ROOT` must point at the directory
  *containing* `data/`, and if it does not, RxDock hands an empty stream to its JSON parser
  and aborts naming no file; the receptor section needs `topology-file` **and**
  `coordinate-file`, both the MOL2; and `obabel --partialcharge gasteiger` silently converts
  **0 molecules** on these receptors — which is harmless, because RxDock assigns its own
  formal charges and never wanted partial ones.
- **The cavity radius is a margin around the ligand atoms, fixed at 5 Å**, not scaled with
  the ligand. Scaling it produced a 23,365 Å³ cavity spanning the entire molecule: a
  G-tetrad face is an exposed platform and cavity detection has nothing to enclose. 5 Å
  gives ~1,800 Å³, the analogue of Glide's inner box.
- **Smina and RxDock run from `dock/run_smina.sh` and `dock/run_rxdock.sh`**, both reading
  `dock/instances.tsv`. They expect `prep/rec/<pdb_id>.pdb` and `prep/lig/<id>.sdf` exported
  from Maestro after steps 2 and 4, so all three programs dock the *same* prepared molecules
  and any difference is the scoring function, not the preparation. Both fix the seed and size
  the box from the ligand span rather than a global 20 Å. Skipped instances are reported, not
  silently dropped.
- The box is centred on the reference ligand in all three programs. That is standard for
  cognate redocking and keeps the question identical across them, but it means the benchmark
  measures **pose reproduction, not site finding**. State it.
- For the 63 NMR entries, dock into **model 1** as primary. Ensemble docking across all models
  is a good second arm.

## 6. Scoring a hit

- Use **`rmsd_cut_A`** from the run sheet: 2.0 Å by default, raised to that entry's own
  ensemble spread for the 8 entries whose reference pose is internally looser than 2 Å
  (`2MCC`, `2MGN`, `5MVB`, `6K3Y`, `6KN4`, `6KXZ`, `7CPS`, `7CSK`). Scoring those at 2.0 Å
  measures the deposition, not the docking. Seven of the eight are in the benchmark and
  carry their raised cut in `instances.tsv`; **`6K3Y` is not in it at all.** It was dropped
  at triage, correctly -- its "ligand" is 3'-3' cGAMP, a cyclic dinucleotide, not a
  drug-like G4 binder -- and this list was written before that drop.
- **Use symmetry-aware RMSD.** Non-negotiable. TMPyP4 (`POH`) is four-fold symmetric; a
  correct pose rotated 90° scores as a ~4 Å failure without it.

  **Verified on POH, 25 December, and not with the tool this line originally named.**
  Scoring uses openbabel's `obrms`, not Schrödinger's RMSD utility, and the check this
  line called non-negotiable had never actually been run. It has now, on
  `2HRI_POH_A26` (one of four POH instances), two ways, against a symmetry-blind
  in-place RMSD written for the purpose as the control:

  | test | symmetry-blind control | `obrms` |
  |---|---:|---:|
  | same coordinates, atom records reversed | 7.667 Å | **0** |
  | rotated 90° about the porphyrin 4-fold axis | 7.859 Å | **1.716 Å** |

  So `obrms` is fully order-independent, and on the 90° rotation it finds a mapping
  worth 6.1 Å over the naive one: it is exploiting the four-fold equivalence, which is
  exactly what this line demands. The residual 1.716 Å is the molecule's real departure
  from C4 -- the deposited porphyrin core is ruffled and the four N-methylpyridinium
  arms sit at different twist angles -- not a failure of the matching. A pose that is
  the true pose turned 90° therefore scores ~1.7 Å and counts as a hit at the 2.0 Å cut,
  which for a four-fold symmetric ligand on a tetrad face is the right answer.

  One caveat kept rather than buried: `obrms` prints *Failed to kekulize aromatic bonds*
  on the porphyrin. It still matched the graph exactly (the 0 above), so the kekulization
  failure does not break the matching, but it is in the log and belongs in the methods.
- Report per-tier. Tier A (61 entries) is the clean set; B and C exist so the benchmark
  includes the hard cases, not so they can be averaged away.

## 7. Entry-specific traps

| entry | trap |
|---|---|
| `7QVQ` | four ligand positions at 0.25 occupancy each — reproducing **any** of the four is a hit |
| `7CPS`, `6KXZ`, `6KN4`, `7CSK` | anthracyclines; reference is genuinely ambiguous while the pocket is rigid |
| `8GP7`, `8IJC` | **covalent** — exclude from non-covalent docking entirely |
| `3CCO`, `3TVB` | symmetry-completed pair; the biological unit needs building before docking |
| `3NYP`, `3NZ7` | affinity exists but the assay DNA is unknowable — never correlate score with affinity here |
| `2MCC`, `2MCO` | Λ/Δ pair, 39-fold apart; the stereochemistry test — do not let LigPrep touch it |

Entries where the assay sequence differs from the deposited one are flagged in
`affinities.tsv`. Score-versus-affinity correlation is only meaningful where they match.

---

## What the run sheet columns mean

| column | |
|---|---|
| `charge` | `+n` trustworthy, `0?` neutral but Epik will likely protonate, `CHECK` metal — set by hand |
| `ions_deposited` | structural cations in the deposition (≥4 guanine O6 within 3.5 Å) |
| `ions_placed` | cations added by `ion_place.py`; **report results with and without these** |
| `ions_source` | `deposited`, `placed`, or `none` — six entries have no cage to fill |
| `other_ions` | groove/surface cations — not structural, safe to drop |
| `lig_span_A` | longest interatomic distance; `outer_box_A` is this + 12 |
| `grid_x/y/z` | deposited ligand centroid — the grid centre |
| `rmsd_cut_A` | what counts as a hit for this entry |
| `ensemble_spread_A` | how far the reference itself moves across the NMR models |
