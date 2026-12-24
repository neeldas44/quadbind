## Headline

Nine arms over a 206-instance benchmark, after the metal repair documented in
METALS.md and the two QC passes in QC.md and QC2.md.

| program | arm | n | top-1 /n | best-10 /n | top-1 /206 | best-10 /206 |
|---|---|---:|---:|---:|---:|---:|
| Glide | SP | 178 | **20.8%** | 44.4% | 18.0% | 38.3% |
| Glide | SP + nucleic-acid mode | 178 | 20.2% | 43.3% | 17.5% | 37.4% |
| Glide | XP | 183 | 15.8% | 32.8% | 14.1% | 29.1% |
| Glide | XP + nucleic-acid mode | 183 | 16.9% | 30.6% | 15.0% | 27.2% |
| RxDock | default | **206** | 15.5% | **46.6%** | 15.5% | **46.6%** |
| Smina | Vinardo | 200 | 14.0% | 30.0% | 13.6% | 29.1% |
| Smina | Vinardo, Glide's box | 200 | 9.5% | 28.5% | 9.2% | 27.7% |
| Smina | Vina | 200 | 11.0% | 28.0% | 10.7% | 27.2% |
| Smina | Vina, Glide's box | 200 | 9.5% | 27.5% | 9.2% | 26.7% |

The two "Glide's box" arms test whether the search-volume difference was
handicapping Smina. It was not: see BOX.md. Matching Glide's box exactly makes
Smina no better and Vinardo significantly worse, so the loose box reported
above is the Vina family's **best** case, not a handicap.

On the 171 instances every arm answered: Glide SP 21.6% / 45.0%, RxDock
15.8% / 46.2%, XP+NA 18.1% / 31.6%, XP 17.0% / 33.3%, Vinardo 15.2% / 31.6%,
Vina 11.1% / 28.1%.

### What the differences actually are

Percentages this close on this many instances are not a ranking, so every
headline claim was tested pairwise on the instances both arms answered, with
an exact two-sided binomial test on the discordant pairs.

| comparison | best-of-10 | discordant | p | verdict |
|---|---|---:|---:|---|
| **Glide SP vs RxDock** | **79/178 vs 80/178** | 27 : 28 | **1.000** | **tied** |
| Glide SP vs Vinardo | 44.5% vs 31.2% | 40 : 17 | 0.003 | real |
| Glide SP vs Vina | 44.5% vs 27.7% | 43 : 14 | <0.001 | real |
| Glide SP vs Glide XP | 44.9% vs 33.5% | 32 : 12 | 0.004 | real |

On top-1, Glide SP leads RxDock 20.8% to 15.2% and Vinardo 21.4% to 15.0%, but
**neither gap is significant** (p = 0.174 and p = 0.117); only the gap over
Vina is (21.4% vs 11.0%, p = 0.005), and SP over XP is not (p = 0.215).

So, stated honestly:

1. **Glide SP and RxDock are indistinguishable on best-of-10** -- 79 hits
   against 80 out of the same 178 instances, 27 instances won one way and 28
   the other, p = 1.000. A free program matches a commercial one at
   recovering the crystal pose somewhere in ten.
2. **No arm exceeds ~22% top-1.** This is the central result and it is robust:
   four of the five pairwise top-1 comparisons cannot separate the programs
   from each other, because they are all poor.
3. **Nucleic-acid mode does nothing.** SP 20.8% vs SP+NA 20.2% (p = 1.000);
   XP 15.8% vs XP+NA 16.9% (p = 0.845). Glide's one setting named for nucleic
   acids does not measurably help on quadruplexes -- a useful negative result,
   and the comparison is clean: all 210 inputs differ only in that keyword.
4. **RxDock answers every instance.** 206 of 206, against Glide SP's 178. On
   the all-206 denominator it leads best-of-10 by eight points, which is a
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
hard cases, so the headline table gives both denominators and the 171-instance
common subset alongside them.

Counted over all 206, RxDock leads best-of-10 at 46.6% against Glide SP's
38.3% -- entirely because it answers every instance where Glide SP answers
178. A free program matching a commercial one is worth reporting; so is the
fact that the ranking depends on which denominator you choose, which is
precisely the methodological point a benchmark paper should make rather than
bury.

**XP has better coverage than SP and worse accuracy.** XP answers 183
instances to SP's 178, running Glide's legacy backend where SP runs the
optimized one, and is worse on both measures once it has: 15.8% / 32.8%
against 20.8% / 44.4%. Those are two separate facts and both belong in the
paper. Keeping the deprecated arm is what made either visible.

**Nothing reaches a quarter of entries correct on its first pose.** For
protein-ligand benchmarks Glide SP is usually quoted somewhere between 50% and
80% top-1 under 2 A. On quadruplexes it manages 20.8%, or 21.6% on the common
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
Glide SP reads 20.4 / 44.8 and RxDock 15.7 / 46.7; over the 206 benchmark,
20.8 / 44.4 and 15.5 / 46.6. Every ranking is unchanged and no figure moves by
more than 0.4 points, which is the point of deciding the rule first and
reporting both.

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

### Why this matters more than two instances

The headline numbers are an accreted history, not one run. The grids come from
a batch on 23 December at 14:14; 161 SP poses from the run that followed it;
13 more from a metal re-dock at 20:13 that evening; 5 from the charge re-dock
on 24 December; 2 from a retry nobody intended. Every individual number has
been checked, and the re-scores reproduce to the digit -- but the inputs that
produced them were assembled over two days, and two poses exist that the
earlier state of that history says should not.

**Before the paper is written, every arm should be re-docked once, clean, from
the current inputs**, so that each number comes from a single reproducible
pass. Nothing found so far suggests the figures would move -- the three
re-scores in this document all reproduced exactly -- but "we cannot explain two
of our poses" is not a sentence a benchmark can survive in review, and a clean
pass costs one overnight run.

### Glide XP refuses ligands Glide SP accepts

The 23 XP instances with no pose are not one failure. 16 report `NO GOOD POSES
FOUND` -- the same rough-score collapse SP reports under a different name. The
other **7 are rejected outright**, `SKIP LIG ... INVALID ATOM(S), ETC.`, and
every one is a metal complex: the five `9F0` triple-platinum instances,
`6LNZ` EL9 and `7V3T` 5L1.

Two of those, EL9 and 5L1, **dock without trouble in SP and SP+NA from the
same ligand file**. That is an XP-specific intolerance, not a property of the
ligand. The five `9F0` instances fail in all four Glide arms -- SP with a ring
conformer collapse, XP with the rejection -- while RxDock and all four Smina
arms dock them.

Whether the rejection is caused by the zero-order metal bonds `metal_fix.py`
adds is **not tested**. If it is, it is our artefact to disclose rather than
XP's behaviour, and the test is one XP run on a `.premetal` ligand.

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

## What is not settled

- 43 metal instances across 21 entries are in this run. `metal_fix.py`
  restores the metal-donor bonds prepwizard broke and sets the charge for all
  nine metal compounds it covers -- four from the depositors' papers, five
  from this set agreeing with itself. The last two were applied on 24
  December and those instances re-docked, so the headline table is
  post-repair throughout. What is still unsettled is `6XCL` V4A: its three
  instances carry the same +2 but disagree with each other on the perceived
  coordination sphere, so `obrms` refuses a graph match and all three score
  as misses. QC2.md calls that a chemical failure rather than a 2 A miss,
  which is the right reading, and the paper must say so. See METALS.md and
  `ligand_charges.tsv`.
- **The headline run should be rebuilt clean before publication.** Its inputs
  were assembled across 23 and 24 December and two SP poses exist that the
  earlier state of that history says should not. Every number has been
  re-scored and reproduces exactly, so this is a provenance problem rather
  than a numerical one -- but it is the kind a reviewer is right to press.
  One overnight pass over all nine arms settles it.
- **Whether Glide XP's 7 outright ligand rejections are our artefact is not
  tested.** They are all metal complexes, and `metal_fix.py` gives those
  zero-order metal bonds. One XP run on a `.premetal` ligand decides whether
  the rejection belongs to XP or to our repair, and that has not been done.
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
