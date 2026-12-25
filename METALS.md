# The metal complexes: the fault, the repair, and what is still open

Two parts. Everything above the horizontal rule is the diagnosis exactly as
it stood **before any file was touched** -- kept because it is the evidence for
the charges that were then set. Everything below that rule is what was actually
done to the files, and what is still unsettled.

22 of the 109 compounds carry a transition metal (Ru, Pt, Au, Cu, Ni) across
about 40 instances. Nine instances were flagged `IMPLAUSIBLE` for charges of
+6, +11 and +12. **The charges are a symptom. The fault is bond perception.**

## The evidence

Coordination number measured by distance (1.9-2.3 A for a donor bond; the
aurophilic Au...Au contact at 2.8-3.0 A deliberately excluded) against what
Schrodinger's perception believed:

| entry | compound | geometry says | perception saw | total | coordinated N wrongly protonated |
|---|---|---|---|---:|---:|
| 5LS8 | KSB | Ru-N6 | `Ru()` -- no bonds at all | **+6** | 6 |
| 5LS8 | QHL | Ru-N6 | `Ru()` -- no bonds at all | **+6** | 6 |
| 5Z8F | 9F0 | 3x Pt-N4 | `Pt(N1)` x3 | **+12** | 9 |
| 5Z8F | 9F0 | 3x Pt-N4 | `Pt(N1)`, `Pt(N2)` | **+11** | 8 |
| 5MVB | AUZ | 2x Au-N2O2 | `Au(Au1,O2)` | +4 | 4 |

Every inflated charge is exactly a bare metal plus one spurious proton per
donor nitrogen. When perception loses the metal-ligand bond, the pyridyl
nitrogen stops being coordinated and looks like a free pyridine, so Epik
protonates it at pH 7.4. Six lost bonds, six protons, +6. This is the failure
MAESTRO.md section 1b predicted.

## Most of it we can fix without guessing

The same compound, with the same coordination sphere, is perceived correctly
elsewhere in our own set. Those instances supply the answer:

| needs fixing | identical geometry, perceived correctly | so the charge should be |
|---|---|---:|
| `5LS8` KSB, QHL (Ru-N6) | `6RNL` RKL, `7OTB`/`8P6B` 0K8, `2MCC` RUL -- all Ru-N6, all perceive | **+2** per Ru |
| `5Z8F` 9F0 (3x Pt-N4) | `5Z80` 9F0 -- **the same compound in another entry** | **+3** |
| `9B6Z` H9C (Pt-N4, now +0) | `8YU3` H9C -- same compound | **+2** |

Octahedral Ru(II) with six neutral polypyridyl nitrogens is +2; four of our
entries already say so. That is not me asserting chemistry, it is our own
pipeline agreeing with itself everywhere perception held.

## Three that needed a decision (taken below, from the papers)

Geometry fixes the coordination number but not the oxidation state, and for
gold both +1 and +3 are real. For these the cationic nitrogens are **not** in
the coordination sphere, so they are genuine side-chain cations, not artefacts:

| entry | compound | sphere | current | +1 N outside the sphere | if Au(I) | if Au(III) |
|---|---|---|---:|---:|---:|---:|
| `5CCW` | 51O | Au-C2 | +3 | 2 | +3 | +5 |
| `6H5R` | FTQ | Au-C2 | +1 / +2 | 2 | **+3** | +5 |
| `7QVQ` | I6K | Au-Cl1N3 | +0 | 0 | +0 | **+2** |
| `5MVB` | AUZ | 2x Au-N2O2 | +4 | 4 (and 4 artefacts) | -- | -- |

`5CCW` at +3 is already consistent with Au(I) biscarbene plus two cations.
`6H5R` FTQ has the same Au-C2 sphere and the same two cations but reads +1 or
+2, because the gold itself was given -1 in two instances and 0 in two.

## Also inconsistent, same compound, different answer

- `6H5R` FTQ: +1 in two instances, +2 in two. Same molecule.
- `9B6Z` vs `8YU3` H9C: +0 and +2.
- `6XCL` V4A: perceived as Pt-C2N4, Pt-C3N4 and Pt-C3N5 in three instances --
  the charge survived at +2 each time, but the spheres disagree. Resolved on 24
  December, and not the way this line assumed: see "`6XCL` V4A: the answer key
  was wrong" below.

A compound's charge must not depend on which instance it appears in. That
invariant is worth enforcing in code and testing, whatever values we choose.

## What a charge change costs

Every charge change forces a re-preparation and a re-dock of the affected
entries. The expectation here was that it would matter to Glide and to
RxDock, both of which use formal charge in their electrostatics, and barely
to Vina and Vinardo, which score on atom types.

**Measured, only Glide sees it.** When the last two charges were applied on
24 December the five affected files were re-docked in all nine arms: the four
Glide arms moved, and RxDock, Vina, Vinardo and both tight-box arms returned
scores identical to the digit. So the cost of a wrong metal charge falls on
Glide alone, and the sentence above was half wrong until it was tested.

---

# What was done, and what was not

## The oxidation states, settled from the depositors' own papers

| entry | compound | source | charge |
|---|---|---|---:|
| `5CCW` | 51O | "Determinants for Tight and Selective Binding of a Medicinal **Dicarbene Gold(I)**", 10.1002/anie.201511999 | +3 |
| `6H5R` | FTQ | "Interaction of a **gold(i) dicarbene** anticancer drug...", 10.1039/c8dt03607a | +3 |
| `7QVQ` | I6K | "Computationally enhanced X-ray diffraction analysis of a **gold(III) complex**", 10.1016/j.ijbiomac.2022.05.033 | +2 |
| `5MVB` | AUZ | **Auoxo6**: "two bipyridyl **gold(III)** moieties connected through a dioxo bridge", 10.1002/anie.201702135 | +2 |
| `6LNZ` | EL9 | "a non-charged and non-planar **platinum(II)** structure Pt1 that is transformed into a positive monovalent planar structure which binds G4s", 10.1002/anie.202104624 | +1 |

`5MVB` is the only one that needed the paper itself rather than its title.
Auoxo6 is 2 x Au(III) at +6 with two bridging oxo ligands at -4, so the cation
is +2. `5CCW` at +3 was already right: Au(I) plus two side-chain cations.

The rest came from this set agreeing with itself -- `KSB`/`QHL` are Ru-N6 like
`6RNL` and `0K8`, which perceive correctly at +2; `9F0` in `5Z8F` is the same
compound as in `5Z80`, which perceives correctly at +3.

## What `metal_fix.py` did

20 instances. Bonds added where the geometry shows coordination, spurious
protons taken back off the donors, the remaining charge placed on the metal:

| compound | components | charge |
|---|---|---|
| KSB, QHL | 4 -> 1 | +6 -> +2 |
| 9F0 (`5Z8F`) | 3-4 -> 1 | +11/+12 -> +3 |
| AUZ | 3 -> 1 | +4 -> +2 |
| 51O | 3 -> 1 | +3 (unchanged) |
| FTQ | 3 -> 1 | +1/+2 -> +3 |
| 5L1 | 3 -> 1 | 0 (unchanged) |

`5Z80_9F0_A101` and `5Z8F_9F0_A101` were already whole at +3 and were left
alone, which is the check working: the target agreed with the instances that
never needed repairing.

**Fragmented inputs: 18 of 210 before, 0 after.**

### Two traps on the way

- **obabel discards metal bonds when writing V2000.** It reads our repaired
  V3000 correctly -- its SMILES shows the gold bonded -- then drops the two
  Au-C bonds on output, 60 bonds in and 58 out. RxDock reads V2000 only,
  so `metal_fix.py` now writes that file itself.
- **Line 2 of an MDL file is not free text.** Columns 21-22 hold the
  dimensionality code. Without `3D` there, RxDock throws `RBT_MODEL_ERROR` at
  `MdlFileSource.cxx:75`, then reports "all ligands docked without errors"
  and writes nothing.

RxDock now docks these with the metal in place: `[Ru]12(N3=CC=C4)...`.

## The last two, applied 24 December

For a day this file recorded two charges that `metal_fix.py` never applied,
because its `TARGET` table held seven compounds and these were not among them.
Measured on disk at the time: 43 metal instances across 21 entries docked, 20
repaired, 23 untouched. Almost all of the 23 were untouched because perception
held. Two were not.

| compound | files | was | now | why |
|---|---:|---:|---:|---|
| `7QVQ` I6K | 4 (A104 excluded from scoring) | +0 (Au +1, Cl -1) | **+2** (Au +3, Cl -1) | C15H9N9 is neutral TPymT; the gold has four donors, and no Au(I) does. The depositors' paper says gold(III) |
| H9C `9B6Z` | 1 | +0 | **+2** | C24H16N4 is two neutral phenanthrolines on a square-planar Pt. `8YU3` already perceived it |

Neither was a judgement call once the formula was written out, and neither
needed the paper to decide it -- I6K's own connectivity rules out Au(I), and
H9C's two instances are the same molecular graph, which cannot carry two
charges. The paper agrees with the geometry rather than settling it.

The change is charge only. Diffed against the pre-repair backups, each file
differs in its `CHG` field and in the matching `ZCH` data field, and nowhere
else: no atom moved and no proton was added or removed, so the references and
every `obrms` comparison are untouched. The five files were re-docked in all
nine arms; what moved is in RESULTS.md, and it is two best-of-10 hits gained
and one lost across 206 instances.

Twenty-eight instances now pass through `metal_fix.py`, `6LNZ` EL9 included
from 24 December. The twenty repaired earlier came through it again unchanged
-- 0 bonds, 0 protons, charge already at target -- which is the idempotence
claim holding rather than being asserted.

The EL9 amendment was applied under a guard: `el9_amend.ps1` hashes all 210
prepared ligands before and after, and refuses to re-dock unless EL9 is the
only file that changed. It printed `changed ligand files: 6LNZ_EL9_A101.mae`.
The guard hashes `.mae`, which only Glide reads, so the `.sdf` side that Smina
and RxDock read was checked separately afterwards: 209 of 210 unchanged, one
changed, none absent, and the one was EL9. The hand-written V2000 writer is
byte-deterministic on both.

## `6LNZ` EL9: a carbene that was never bonded

Found 24 December, after the charges were settled. Perception left the carbene
carbon unbonded to the platinum, so Epik protonated it: the deposited compound
is **C20H15F2N4Pt** (544.4) and ours was **C20H17F2N4Pt**, two hydrogens too
many. The compound was also docking at +0.

The depositors' paper decides every part of it, and was read before anything
was changed:

- *"a non-charged and non-planar platinum(II) structure Pt1 that is transformed
  into a positive monovalent planar structure which binds G4s"* -- the bound
  species is **+1**, not +2, so the charge is +2 on the platinum and -1 on the
  carbanion donor of the cyclometalated ligand.
- *"the platinum of Pt1 is coordinated by a bidentate cyclometalated ligand, a
  unidentate N-heterocyclic carbene ligand, and a chloride anion"* -- the
  carbene **is** a donor, and the deposited ligand has lost its chloride
  (*"Cl--dissociation upon G4-binding"*), which is why ours has no Cl.

Connectivity confirms it independently: C16's neighbours are N17 and N21, which
is a textbook NHC carbene carbon.

`metal_fix.py`'s existing rule only de-protonated *nitrogen* donors. It was
extended to strip hydrogens from a **carbon** donor it has just bonded, with the
limit written into the code: that is right for a carbene and would be wrong for
a genuine agostic C-H contact. A scan over all 210 prepared ligands found four
unbonded donors in total -- this carbene and three `6XCL` V4A carbons that carry
no hydrogen at all -- so no entry in this set has such a contact. There is a
self-test for it (`carbene_selftest`), alongside the KSB one.

### One thing the paper says that our files still get wrong

*"The nitrogen donor of the carbene ligand does not coordinate to the platinum
center probably due to the ring tension of the carbene."* Our files have a
Pt-N23 bond, and N23 is a pyridine-type nitrogen of the carbene ligand -- so
that bond is spurious by the depositors' own account.

**It was left in place, deliberately.** Pose and reference carry it identically,
so every `obrms` comparison is unaffected; removing it would be a cosmetic
change to a file that scores the same either way, at the cost of another
re-dock. It is recorded here because a reader checking our connectivity against
the paper will find it.

Measured afterwards: platinum donors N1, C9, C16, N23; charges Pt +2 and C9 -1,
net +1; formula C20H15F2N4Pt. EL9 then started docking in Glide XP and XP+NA,
where it had been rejected outright as `INVALID ATOM(S), ETC.` -- so one of
XP's seven metal rejections was our artefact, not XP's.

### The other six were tested, and they are not ours

Because EL9 turned out that way, the remaining six XP rejections could not be
left as an assumption. Each was re-run in XP on its `.premetal` ligand, same
grid, same keywords. **None produced a pose**, so our zero-order bonds are not
what XP is refusing.

The decisive pair is `5Z80_9F0_A101` and `5Z8F_9F0_A101`: `metal_fix.py` left
both **byte-identical**, `.mae` and `.sdf`, because prepwizard had already
perceived all twelve Pt-N bonds. XP rejects them with `INVALID ATOM(S), ETC.`
either way. The other four fail pre-repair too, as `PROBLEM IN CONFGEN` -- a
different message, but still no pose, and their pre-repair files are fragmented
inputs so that half of the test proves less. The repair changed the name of the
failure for four instances and the outcome for none.

The jobs and logs are kept in `glide/dock_xp_premetal/`.

## `6XCL` V4A: the answer key was wrong

This file recorded V4A for a day as "the only metal entry left whose perception
disagrees with itself", and read its three `inf` scores as a chemical failure.
That reading was wrong, and the measurement that killed it is a direct one.

A read-only comparison of the metal coordination in `prep/lig` against
`prep/ref`, across every metal instance, found **exactly four disagreements**:

| instance | ligand donors | reference donors |
|---|---|---|
| `6LNZ_EL9_A101` | C N N | C C N N |
| `6XCL_V4A_A101` | N N N N N | C C C N N N N N |
| `6XCL_V4A_A103` | N N N N | C C N N N N |
| `6XCL_V4A_B503` | N N N N N | C C C N N N N N |

Those four are exactly the four instances that were scoring `inf` for
coordination reasons, and in every case **the reference had bonds the ligand
lacked**. The cause is mechanical: `prep/ref` is built from the prepared
crystal complex and `prep/lig` from LigPrep, and the same 2.60 A rule was
applied to both. In the crystal those Pt-C contacts are inside 2.60 A; in the
LigPrep conformer they are not. The rule did not invent anything -- it applied
honestly to two different geometries and produced two different graphs.

Before stripping anything, the effect was measured on the poses already on
disk: with the references as stored, all nine V4A instance/arm pairs scored
`inf`; with the bonds stripped, all nine returned real RMSDs (1.297, 1.339,
1.603, 1.856, 2.110, 2.325, 2.336, 2.501, 3.008 among them). The three
references were restored from their `.premetal` state, with the stripped
versions kept beside them as `.sdf.prestrip`. Bonds to platinum: A101 8 to 5,
A103 6 to 4, B503 8 to 5.

**What the strip bought, and what it cost.** RxDock now scores all three at
1.206, 0.594 and 0.987 A -- three hits the benchmark had been recording as
chemical failures, and the whole of RxDock's rise from 46.6% to 48.1% on
best-of-10. But four Glide rows that had matched the *unstripped* reference now
return `inf`: `6XCL_V4A_A101` in SP+NA, and `A103` in SP, XP and XP+NA. I had
predicted the strip would not do this, having tested it only on RxDock and
Smina poses; Glide's poses keep the compressed metal contacts where the others
relax past the threshold, so they match the unstripped reference instead. The
prediction was wrong and the regression is ours.

**The structural root cause, named and left open.** A pose's metal bonds are
re-derived from its own coordinates at scoring time (`pose_bonds.py`); the
reference's are fixed once. For a ligand whose donors sit near the 2.60 A
threshold there is therefore **no single reference that matches every pose**,
and no choice of reference *topology* resolves all eleven remaining `inf` rows
-- which is why, on 25 December, the answer taken was not to choose a reference
but to remove the metal bonds from both sides. All eleven are now scored. See
"The metal-bond rule changed" in RESULTS.md, including the disclosure that the
change can only ever lower an RMSD, never raise one.
Scoring on a fixed topology instead would -- and would change the central
metric of the study, so it is a decision for the paper rather than a patch.
Net over the repair: 22 `inf` rows resolved, 4 created. `prep/ref` is not under
version control, so this change exists on disk and in commit messages only.

## Glide XP's poses needed repairing too

A separate fault, same cause. XP writes its poses with the metal bonds
stripped -- 132 bonds where SP and the reference both have 144 for
`2MCC_RUL_A101`, exactly the twelve Ru-N bonds of two octahedral centres.
`obrms` returned `inf` and the instance was recorded as a miss. It is really
a **1.70 A hit**. `pose_bonds.py` re-adds the bonds at scoring time and is
idempotent, so files that need nothing are untouched.

## The two metal faults are disjoint

20 instances had a fragmented **input** and were repaired and re-docked.
18 had a sound input and a fragmented **XP output**, and need only the
scoring-side repair. The overlap is **zero**, so neither fix is standing in
for the other and no instance was repaired twice. All 18 of the XP set have
a pose on disk, so `pose_bonds` reaches every one of them.

## What the repair recovers

Measured against the repaired references, on instances previously scored `inf`:

| instance | arm | RMSD | was |
|---|---|---:|---|
| `5LS8_KSB_A101` | SP | **0.47 A** | miss |
| `5LS8_KSB_A101` | XP | **1.42 A** | miss |
| `5CCW_51O_A103` | XP | **1.08 A** | miss |
| `2MCC_RUL_A101` | XP | **1.70 A** | miss |
| `6H5R_FTQ_A104` | SP | 2.01 A | miss (still, by 0.01) |
| `6LNZ_EL9_A101` | Vina / Vina-box | **0.628 / 0.514 A** | unscoreable |
| `6LNZ_EL9_A101` | Vinardo / Vinardo-box | **0.895 / 1.627 A** | unscoreable |
| `6XCL_V4A_A101` | RxDock | **1.206 A** | `inf` |
| `6XCL_V4A_A103` | RxDock | **0.594 A** | `inf` |
| `6XCL_V4A_B503` | RxDock | **0.987 A** | `inf` |

`5LS8_KSB_A101` is reproduced to 0.47 A -- a near-exact answer that the
benchmark was recording as a total failure. Across the whole scored set the
two repair rounds took `inf` rows from **29 to 11** (and the 25 December rule
change took them to **0**) and best-of-10 hits from
**596 to 609**, of which four are EL9 and three are V4A.

## The references had to be repaired as well

`prep/ref` is built from the prepared complex, not from LigPrep, so it never
shared the ligand's hydrogens -- obrms compares heavy atoms, and that was
always fine. But the references carried the same missing metal bonds, so a
repaired pose would have been compared against a fragmented answer key and
scored `inf` all over again. 22 references were repaired by the same rule,
which only adds bonds and never moves an atom.

**That rule reached three references too far.** Applied to `6XCL` V4A it added
platinum bonds the matching ligands do not have, because the reference carries
crystal coordinates and the ligand a LigPrep conformer, and the same 2.60 A
cutoff reads those two geometries differently. Those three were restored to
their `.premetal` state on 24 December. The section above has the measurement
and what it cost.
