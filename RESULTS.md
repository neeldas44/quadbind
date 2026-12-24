## Headline

Nine arms over a 206-instance benchmark, after the metal repair documented in
METALS.md and the two QC passes in QC.md and QC2.md.

| program | arm | n | top-1 /n | best-10 /n | top-1 /206 | best-10 /206 |
|---|---|---:|---:|---:|---:|---:|
| Glide | SP | 176 | **21.0%** | 44.3% | 18.0% | 37.9% |
| Glide | SP + nucleic-acid mode | 178 | 20.2% | 42.7% | 17.5% | 36.9% |
| Glide | XP | 183 | 15.8% | 32.8% | 14.1% | 29.1% |
| Glide | XP + nucleic-acid mode | 183 | 16.9% | 31.1% | 15.0% | 27.7% |
| RxDock | default | **206** | 15.5% | **46.6%** | 15.5% | **46.6%** |
| Smina | Vinardo | 200 | 14.0% | 30.0% | 13.6% | 29.1% |
| Smina | Vinardo, Glide's box | 200 | 9.5% | 28.5% | 9.2% | 27.7% |
| Smina | Vina | 200 | 11.0% | 28.0% | 10.7% | 27.2% |
| Smina | Vina, Glide's box | 200 | 9.5% | 27.5% | 9.2% | 26.7% |

The two "Glide's box" arms test whether the search-volume difference was
handicapping Smina. It was not: see BOX.md. Matching Glide's box exactly makes
Smina no better and Vinardo significantly worse, so the loose box reported
above is the Vina family's **best** case, not a handicap.

On the 169 instances every arm answered: Glide SP 21.9% / 45.0%, RxDock
15.4% / 45.6%, XP+NA 18.3% / 32.0%, XP 16.6% / 33.1%, Vinardo 14.8% / 31.4%,
Vina 10.7% / 27.8%.

### What the differences actually are

Percentages this close on this many instances are not a ranking, so every
headline claim was tested pairwise on the instances both arms answered, with
an exact two-sided binomial test on the discordant pairs.

| comparison | best-of-10 | discordant | p | verdict |
|---|---|---:|---:|---|
| **Glide SP vs RxDock** | **78/176 vs 78/176** | 26 : 26 | **1.000** | **tied** |
| Glide SP vs Vinardo | 44.4% vs 31.0% | 39 : 16 | 0.003 | real |
| Glide SP vs Vina | 44.4% vs 27.5% | 42 : 13 | <0.001 | real |
| Glide SP vs Glide XP | 44.8% vs 33.3% | 31 : 11 | 0.003 | real |

On top-1, Glide SP leads RxDock 21.0% to 14.8% and Vinardo 21.6% to 14.6%, but
**neither gap is significant** (p = 0.126 and p = 0.081); only the gap over
Vina is (21.6% vs 10.5%, p = 0.003), and SP over XP is not (p = 0.150).

So, stated honestly:

1. **Glide SP and RxDock are indistinguishable on best-of-10** -- not close,
   *identical*: 78 hits each out of the same 176 instances, 26 instances won
   either way. A free program matches a commercial one at recovering the
   crystal pose somewhere in ten.
2. **No arm exceeds ~22% top-1.** This is the central result and it is robust:
   four of the five pairwise top-1 comparisons cannot separate the programs
   from each other, because they are all poor.
3. **Nucleic-acid mode does nothing.** SP 21.0% vs SP+NA 20.2% (p = 0.791);
   XP 15.8% vs XP+NA 16.9% (p = 0.690). Glide's one setting named for nucleic
   acids does not measurably help on quadruplexes -- a useful negative result,
   and the comparison is clean: all 210 inputs differ only in that keyword.
4. **RxDock answers every instance.** 206 of 206, against Glide SP's 176. On
   the all-206 denominator it leads best-of-10 by nine points, which is a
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

Numbers from `score_poses.py`, which writes `pose_rmsd.tsv`. RMSD is
symmetry-corrected (`obrms`) and **in place** -- no superposition, so these
compare the pose where the program put the ligand against the pose the
depositor found. Per-entry thresholds come from `dock/instances.tsv`.

All nine arms are finished runs over all 210 instances, of which 206 form the
benchmark after the exclusions below. Both Glide arms were rebuilt with the
corrected outer box (see "The box, which is my fault"); the first run is kept
in `diag/run1`.

## Why the per-arm `n` differs, and why that matters

A program asked for a pose and returning none has failed. Dividing hits by the
poses a program managed to produce rewards whichever program refuses the most
hard cases, so the headline table gives both denominators and the 169-instance
common subset alongside them.

Counted over all 206, RxDock leads best-of-10 at 46.6% against Glide SP's
37.9% -- entirely because it answers every instance where Glide SP answers
176. A free program matching a commercial one is worth reporting; so is the
fact that the ranking depends on which denominator you choose, which is
precisely the methodological point a benchmark paper should make rather than
bury.

**XP has better coverage than SP and worse accuracy.** XP answers 183
instances to SP's 176, running Glide's legacy backend where SP runs the
optimized one, and is worse on both measures once it has: 15.8% / 32.8%
against 21.0% / 44.3%. Those are two separate facts and both belong in the
paper. Keeping the deprecated arm is what made either visible.

**Nothing reaches a quarter of entries correct on its first pose.** For
protein-ligand benchmarks Glide SP is usually quoted somewhere between 50% and
80% top-1 under 2 A. On quadruplexes it manages 21.0%, or 21.9% on the common
subset. That gap is the result this benchmark exists to measure, and it holds
for every program tested.

## Why each program declined entries

**Glide SP, 31 of 210 instances, no pose generated.** Not a receptor problem and not a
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

**RxDock produced nothing at all, silently** (the first of two RxDock faults). RxDock 0.1.0 reads V2000 MDL;
Schrodinger writes V3000, whose counts line is all zeros, so RxDock saw 210
ligands with no bonds and refused each one behind a `>/dev/null`. The run
exited 0 having written only cavity files. `prep/lig_v2000/` holds openbabel
conversions, verified against the originals for heavy-atom count and formal
charge on all 210. RxDock went from 0 to 210.

**`obrms` pairs files by index**, so one reference against ten poses scored
only the first. Every best-of-N figure above would otherwise have been the
top-1 figure under another name.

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

**The conclusions do not depend on these exclusions.** Scored over all 210,
Glide SP reads 21.2 / 44.7 and RxDock 15.7 / 46.7; over the 206 benchmark,
21.0 / 44.3 and 15.5 / 46.6. Every ranking is unchanged and no figure moves by
more than 0.4 points, which is the point of deciding the rule first and
reporting both.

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

Glide SP's final count is 179 of 210, so 31 still produce no pose -- three
more than 41 minus 13. That difference is unaccounted for and should be
resolved before publication.

## Open: Glide crashes on the gold carbene

During the rebuild, Schrodinger's python died twice, at 14:54:59 and 14:55:04.
The two jobs whose logs stop seconds later are `6H5R_FTQ_A106` and
`6H5R_FTQ_A107` -- the same Au(I) bis-carbene, both instances, nothing else.
Both were re-run afterwards, one at a time with nothing else on the machine,
and **both crashed again at the same instruction**. It is deterministic for
those two inputs, not contention and not load. They stay unanswered: Glide SP
reaches 179 of 210, not 181 -- 176 of the 206 benchmark instances.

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

## What is not settled

- 43 metal instances across 21 entries are in this run, and 20 of them were
  repaired before it. `metal_fix.py` restores the metal-donor bonds prepwizard
  broke and sets the charge for seven compounds -- three from the depositors'
  papers, four from this set agreeing with itself -- so the headline table is
  post-repair. **Two charges were not applied**: `7QVQ` I6K is docked at +0
  although its paper says gold(III), and H9C carries +2 in `8YU3` and +0 in
  `9B6Z`. Six instances. Both must be settled or declared before publication.
  See METALS.md and `ligand_charges.tsv`.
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
