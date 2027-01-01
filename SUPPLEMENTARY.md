# Supplementary information

*QuadBind: a curated structural benchmark shows that quadruplex docking loses
more accuracy to final pose ranking than to any of eleven program
configurations*

Suhotra Das^1^ and Kushi Anand^1,*^

^1^Department of Life Sciences, School of Biological and Forensic Sciences,
Kristu Jayanti (Deemed to be University), K. Narayanapura, Kothanur Post,
Bengaluru 560077, Karnataka, India

*Corresponding author. Email: CORRESPONDING_EMAIL_TO_BE_SUPPLIED

Section and table numbers prefixed **S** are this file's own; unprefixed
references point to the main text. Sections and tables are numbered
independently of each other, so §S3 contains Table S4.

---

## S1. Silent defects in the docking toolchain

Cross-checking the DOCK 6 pipeline against its own outputs uncovered five
defects — two in DOCK 6 and three in the OpenBabel round trip that prepares
its input — every one of which corrupts a result without reporting anything.
**Not one produced an error message.** Each returned plausible output in the
expected place and was detected only by one quantity contradicting another.
We report them in full, with the evidence that bounds each one, because all
five are in widely used software and would affect any study that drives it the
same way.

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

These belong in the manuscript rather than only in a repository because three
of the five would have produced a publishable-looking number. Defects 3 and 4
would have depressed DOCK 6's rates by silently discarding its metal
complexes; defect 2 would have reported a GB/SA arm that had never run. The
general point is taken up in §4: a docking comparison is only as sound as its
weakest file-format conversion, and none of these announced itself.


---

## S2. Robustness

- **Exclusions.** Over all 210 against the 206 benchmark, no figure moves more
  than 1.2 points and the best-of-10 ordering is identical.
- **Preparation.** Two alternative preparations, each re-docked through both
  smina arms over the full set and compared on the instances both runs
  answered, leave the result where it was. Stripping the channel cations from
  the receptor moves Vina by 0.0 points at top-1 and 0.0 at best-of-10, and
  Vinardo by +0.5 and −0.5; re-protonating the ligand at pH 7.4 rather than as
  prepared moves Vina by −2.0 and −2.0 and Vinardo by −1.0 and +0.5. Every
  shift is inside the replicate noise reported above. The identical Vina
  figures under ion stripping are a coincidence of counts and not a stable
  result: three instances are gained and three lost. Charge models are not
  varied here, because Vina and Vinardo score on atom types and do not read
  partial charges, so the test would be vacuous for these two arms by
  construction. What this establishes is narrow but useful: the difficulty
  reported throughout is not an artefact of the preparation choices of §2.2.
- **Reproducibility.** Glide, RxDock and DOCK 6 are exactly reproducible: 738
  Glide pose files byte-identical across two independent runs, RxDock identical
  in all coordinates and score fields, and DOCK 6 byte-identical on 24 of 24
  instances re-docked from the same inputs with the same binary. That last test
  is deliberately not the 40-instance comparison reported in §S1: that one ran
  the pre-patch binary against the patched one and is a regression test of the
  `sphere_selector` fix, which says nothing about whether a re-run reproduces.
  The DOCK 6 GB/SA arm additionally reproduces its full-pipeline equivalent
  byte-for-byte, which is how the rescore was validated before being derived
  rather than re-docked. **Vina-family results are not**: over three
  passes with a fixed seed and one CPU, 73 of 800 rows moved and 19 of 200
  instances (9.5%) gave an unstable answer, 57 rows giving a different value
  every pass. Aggregate rates move by at most 1.0 point, so every
  rate reported here varied by at most one percentage point across the
  replicate passes, but **no single Vina-family pose comparison should be cited
  as a fact about a complex from one run** — a point that applies to much of the
  existing literature.

**The clustering unit does not carry the headline.** §2.6 clusters on the
chain sequence *and* its multiplicity, which gives 62 keys over 55 distinct
sequences: seven sequences appear at two stoichiometries and are counted once
each. Grouping instead on the sequence alone, which merges those seven and is
the more conservative choice, leaves the §3.2 headline where it was — the
ranking-minus-program difference stays at **12.0 points** and its interval
moves from **1.5–18.6 to 1.1–18.4**, still excluding zero. We report the finer
unit because a sequence folded as a dimer is not the same structure as the
same sequence folded as a monomer, and note the coarser one here because the
choice is arguable and makes no difference to the result.

**The 2.0 Å threshold, uniformly applied.** The headline rates use each
instance's own cutoff, which is 2.0 Å for 195 of 206 and that entry's NMR
ensemble spread for the other 11 (§2.4). Table S1 reports every arm again at
four uniform thresholds with those raised cuts set aside, to test whether the
headline definition is carrying the result. It is not: at a uniform 2.0 Å no arm's top-1
rate moves by more than 0.5 points and no best-of-10 rate by more than 1.0
(RxDock 15.0 / 47.1 against its headline 15.5 / 48.1). The **2.5 Å column is
the one to read against the 2021 study**, whose rates were at that threshold:
our DOCK 6 grid arm recovers **23.1%** at top-1 there, against the 37.5% they
reported on eight complexes of one quadruplex, and our best arm at 2.5 Å
recovers 25.3%. The ranking gap is present at every threshold and widens with
it — RxDock's is 13.1 points at 1.0 Å, 32.1 at 2.0, 38.8 at 2.5 and 37.8 at 3.0.

**Table S1.** Recovery at uniform thresholds, top-1 / best-of-10, with the 11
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
they are not.** Table S2 gives the same rates with 20 000 bootstrap resamples of
whole quadruplexes, which is the unit §2.6 clusters on elsewhere. The
intervals widen, but not by much — Glide SP's top-1 interval goes from
15.5–27.3 to 14.2–28.1 — so the independence assumption was not carrying the
headline. We report both: Wilson because it is the convention for a binomial
proportion, the clustered interval because the binomial model is wrong here.
Wilson is an approximate (score) interval, not an exact one; the exact
binomial interval is Clopper–Pearson, which we do not use because it is
conservative and the independence failure, not the approximation, is what
matters at this scale.

**Table S2.** Headline rates with 95% intervals from resampling whole
quadruplexes rather than instances. Compare with the Wilson intervals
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

**Recovery differs sharply by experimental method, and not in the way a
reader would guess.** The benchmark mixes 110 X-ray and 96 NMR references, and
most arms do better against NMR structures
(Table S3) — but the metric matters. At top-1, Vinardo recovers **4.8%** of
X-ray references against **24.0%** of NMR ones, Vina 6.7% against 16.7% and
DOCK 6 grid 12.5% against 24.2%, while **RxDock goes the other way** (16.4%
against 14.6%) and Glide SP is flat (21.1% against 20.5%). At best-of-10 the
direction is consistent for every arm, RxDock included (41.8% against
55.2%). The effect is not the metal chemistry:
restricted to the 164 instances with no metal and no covalent bond, Vinardo
still runs 3.7% against 20.0%. We report this as an association and nothing
more. Experimental method travels with almost everything else in this set —
fold, crystal packing, the era of deposition, how tightly the ligand is
defined, and whether a single model can represent the pose at all — and §3.9
has already shown that fold cannot be separated from those at this size. What
it does establish is that a reader should not transfer a success rate measured
on one kind of reference to the other.

**Table S3.** Recovery by experimental method, top-1 / best-of-10, on the
instances each arm answered within each group.

| arm | X-ray n | top-1 / best-10 | NMR n | top-1 / best-10 |
|---|---:|---:|---:|---:|
| Glide SP | 90 | 21.1 / 40.0 | 88 | 20.5 / 48.9 |
| RxDock | 110 | 16.4 / 41.8 | 96 | 14.6 / 55.2 |
| DOCK 6 grid | 104 | 12.5 / 25.0 | 95 | 24.2 / 45.3 |
| smina Vinardo | 104 | 4.8 / 22.1 | 96 | 24.0 / 42.7 |
| smina Vina | 104 | 6.7 / 17.3 | 96 | 16.7 / 42.7 |

**The wrongly ranked poses are not physically absurd, as far as a clash
screen can tell.** Every top-ranked pose of the 173 ranking failures was
measured against its own prepared receptor: the closest heavy-atom to
heavy-atom contact has a **median of 2.91 Å** and a **minimum of 2.43 Å**, and
**none of the 173** falls below 2.0 Å. The population here is the ranking
failures' top-ranked poses, which are by definition the poses *not* counted
as recovered; this screen therefore says nothing about the recovered poses,
and we do not claim it does. What it does say is that the pose a function
put first is a plausible one it preferred, not broken geometry that should
never have been scored. That is the narrowest useful form of a
physical-validity check and we do not present it as more: it tests
intermolecular clash only, not internal geometry, bond lengths, planarity or
stereochemistry in the manner of PoseBusters (Buttenschoen et al., 2024). The
rates in this paper should still be read as upper bounds for that reason, but
not because the poses are interpenetrating the receptor.

**No equivalence is claimed anywhere.** Where this paper says two settings
cannot be told apart it means no statistically significant difference was
detected, not that their performance is equal. With 178 to 206 instances a
difference of a few points would not be detected reliably, and the intervals
above show how wide the compatible range is. Establishing equivalence would
need a pre-stated margin and a formal equivalence test, neither of which this
design provides.

---

---

<!-- supp_tables: generated, do not edit by hand -->

## S3. Structural flags

Every flag is assigned from the deposited structure before any
docking was run. §3.5 analyses the first six, which are the
ones that describe the complex rather than the measurement;
**63 of the 65 instances carrying one of those six are in the
scored benchmark**, and they are the "flagged" column of
Table 6. The other five flag types below are recorded and
reported, but are not part of that split.

**Table S4.** The structural flags, with the number of instances
carrying each. An instance may carry more than one, so the
column sums past the number of flagged instances.

| flag | what it marks | instances |
|---|---|---:|
| `METAL` | metal complex | 43 |
| `NO_CHANNEL_ION` | no channel cation | 14 |
| `AMBIGUOUS_REF` | ambiguous reference | 8 |
| `ASSEMBLY_NEEDED` | assembly required | 7 |
| `SPECIAL` | ligand modelled in more than one position | 25 |
| `COVALENT` | covalent | 2 |
| `OVERSIZE` | ligand longer than the default search box | 21 |
| `RAISED_CUT` | reference NMR ensemble spreads past 2.0 Å | 11 |
| `WEAK_CONTACT` | deposited pose does not contact its own receptor | 4 |
| `MULTI_POSITION` | ligand deposited at more than one occupancy | 4 |
| `EXCLUDED` | excluded before scoring (§2.1) | 4 |

---

## S4. The hard set

The **64 instances** that none of the five representative configurations
recovers at best-of-10 (§3.3). An instance a program never
answered counts as unsolved, which is the denominator §3.3
quotes. This is the list the paper refers to as a reusable hard
set; **Table S5** gives it in full, so that it can be used
without rerunning anything.

**Table S5.** The hard set. Flags are those of Table S4.

| instance | entry | ligand | method | flags |
|---|---|---|---|---|
| `1O0K_DM1_C27` | 1O0K | DM1 | X-ray | none |
| `26JT_A1EOB_A101` | 26JT | A1EOB | NMR | none |
| `2HRI_POH_A27` | 2HRI | POH | X-ray | none |
| `2JT7_DMY_B7` | 2JT7 | DMY | NMR | `OVERSIZE` |
| `2JT7_DMY_E7` | 2JT7 | DMY | NMR | `OVERSIZE` |
| `2JT7_DMY_F7` | 2JT7 | DMY | NMR | `OVERSIZE` |
| `2KVY_KVY_B28` | 2KVY | KVY | NMR | `NO_CHANNEL_ION`, `SPECIAL` |
| `2KVY_KVY_C25` | 2KVY | KVY | NMR | `NO_CHANNEL_ION`, `SPECIAL` |
| `2L7V_QUL_A1` | 2L7V | QUL | NMR | none |
| `2MS6_QUE_D101` | 2MS6 | QUE | NMR | none |
| `2N6C_QUE_A101` | 2N6C | QUE | NMR | none |
| `3CCO_NII_A1` | 3CCO | NII | X-ray | `ASSEMBLY_NEEDED`, `SPECIAL` |
| `3CCO_NII_A2` | 3CCO | NII | X-ray | `ASSEMBLY_NEEDED`, `SPECIAL` |
| `3CCO_NII_A3` | 3CCO | NII | X-ray | `ASSEMBLY_NEEDED`, `SPECIAL`, `WEAK_CONTACT` |
| `3CDM_NII_A26` | 3CDM | NII | X-ray | none |
| `3CDM_NII_A27` | 3CDM | NII | X-ray | none |
| `3CDM_NII_B26` | 3CDM | NII | X-ray | none |
| `3CDM_NII_B27` | 3CDM | NII | X-ray | none |
| `3CDM_NII_B28` | 3CDM | NII | X-ray | none |
| `3CDM_NII_B29` | 3CDM | NII | X-ray | none |
| `3EUI_NC5_A57` | 3EUI | NC5 | X-ray | `OVERSIZE` |
| `3EUI_NCI_C58` | 3EUI | NCI | X-ray | `OVERSIZE` |
| `3QCR_R14_A15` | 3QCR | R14 | X-ray | `NO_CHANNEL_ION`, `SPECIAL` |
| `3QSC_CUF_X3016` | 3QSC | CUF | X-ray | `METAL` |
| `3QSF_NUF_X3016` | 3QSF | NUF | X-ray | `METAL` |
| `3R6R_BER_A25` | 3R6R | BER | X-ray | none |
| `3R6R_BER_A26` | 3R6R | BER | X-ray | none |
| `3SC8_R8G_A23` | 3SC8 | R8G | X-ray | `OVERSIZE` |
| `3TVB_DM1_A10` | 3TVB | DM1 | X-ray | `ASSEMBLY_NEEDED`, `NO_CHANNEL_ION`, `SPECIAL`, `WEAK_CONTACT` |
| `3TVB_DM1_A9` | 3TVB | DM1 | X-ray | `ASSEMBLY_NEEDED`, `NO_CHANNEL_ION`, `SPECIAL` |
| `3TVB_DM1_B11` | 3TVB | DM1 | X-ray | `ASSEMBLY_NEEDED`, `NO_CHANNEL_ION`, `SPECIAL`, `WEAK_CONTACT` |
| `3TVB_DM1_B12` | 3TVB | DM1 | X-ray | `ASSEMBLY_NEEDED`, `NO_CHANNEL_ION`, `SPECIAL`, `WEAK_CONTACT` |
| `3UYH_0DX_A104` | 3UYH | 0DX | X-ray | `OVERSIZE` |
| `4DA3_0DX_A104` | 4DA3 | 0DX | X-ray | `OVERSIZE` |
| `4DAQ_R8G_A104` | 4DAQ | R8G | X-ray | `OVERSIZE` |
| `4G0F_MMP_A104` | 4G0F | MMP | X-ray | none |
| `5CDB_50B_A102` | 5CDB | 50B | X-ray | none |
| `5HIX_61Q_A105` | 5HIX | 61Q | X-ray | none |
| `5LS8_QHL_A102` | 5LS8 | QHL | X-ray | `METAL` |
| `5W77_9WP_A103` | 5W77 | 9WP | NMR | none |
| `6H5R_FTQ_A104` | 6H5R | FTQ | X-ray | `METAL` |
| `6JWD_BER_A101` | 6JWD | BER | NMR | none |
| `6JWE_LOC_A101` | 6JWE | LOC | NMR | none |
| `6KN4_DM2_A101` | 6KN4 | DM2 | NMR | `AMBIGUOUS_REF`, `RAISED_CUT` |
| `6KN4_DM2_A102` | 6KN4 | DM2 | NMR | `AMBIGUOUS_REF`, `RAISED_CUT` |
| `6KXZ_DM6_A101` | 6KXZ | DM6 | NMR | `AMBIGUOUS_REF`, `NO_CHANNEL_ION`, `RAISED_CUT`, `SPECIAL` |
| `6P45_MMP_A104` | 6P45 | MMP | X-ray | none |
| `6P45_MMP_B103` | 6P45 | MMP | X-ray | none |
| `7CPS_DM6_A101` | 7CPS | DM6 | NMR | `AMBIGUOUS_REF`, `RAISED_CUT` |
| `7CSK_DM2_A102` | 7CSK | DM2 | NMR | `AMBIGUOUS_REF`, `NO_CHANNEL_ION`, `RAISED_CUT`, `SPECIAL` |
| `7MSV_BER_X102` | 7MSV | BER | NMR | none |
| `7PNL_7VE_A104` | 7PNL | 7VE | X-ray | none |
| `7V3T_5L1_A101` | 7V3T | 5L1 | NMR | `METAL` |
| `7W9N_97U_A101` | 7W9N | 97U | NMR | none |
| `7ZUR_K0F_A103` | 7ZUR | K0F | X-ray | none |
| `8AAD_LKO_A103` | 8AAD | LKO | X-ray | none |
| `8EBO_MMP_A101` | 8EBO | MMP | X-ray | none |
| `8EDP_MMP_A106` | 8EDP | MMP | X-ray | none |
| `8GP7_JOC_A101` | 8GP7 | JOC | NMR | `COVALENT`, `SPECIAL` |
| `8TAA_MMP_A103` | 8TAA | MMP | X-ray | none |
| `8TWH_LG1_F103` | 8TWH | LG1 | X-ray | none |
| `8TWH_LG1_J104` | 8TWH | LG1 | X-ray | none |
| `9JX5_7V8_A101` | 9JX5 | 7V8 | NMR | none |
| `9P3A_MMP_A101` | 9P3A | MMP | X-ray | none |

---

## S5. Composition of the benchmark

All **123 entries** and **206 instances** of the scored benchmark.
Resolution is given for X-ray entries only; an NMR entry has
none. Fold, tetrad count and channel cation are the
coordinate-derived annotation of §3.9, which was computed over
the entries behind the instances all five programs answered and
so covers **82 of the 123**; an entry marked *not annotated* is
one the annotation was not attempted on, which is a different
thing from a fold it could not resolve. The sequence column
gives the distinct chain sequences with the chain multiplicity
dropped; §2.6 clusters on sequence *and* multiplicity, which is
why there are 62 clustering keys over 55 distinct sequences.
An instance is one ligand copy in one chain at one
residue number (§2.1), so an entry with several symmetry-related
copies contributes several rows to the benchmark and one row
in **Table S6**.

**Table S6.** Every entry in the scored benchmark.

| entry | method | resolution (Å) | fold | tetrads | cation | instances | ligands | sequence |
|---|---|---:|---|---:|---|---:|---|---|
| 1L1H | X-ray | 1.75 | antiparallel | 4 | K | 1 | PYN | `GGGGTTTTGGGG` |
| 1NZM | NMR | — | parallel | 3 | K | 2 | LG1 | `TTAGGGT` |
| 1O0K | X-ray | 1.17 | parallel | 4 | Na | 3 | DM1 | `TGGGGT` |
| 26JT | NMR | — | not annotated | — | — | 1 | A1EOB | `AGGGAGAGGAGAGCTCTGGGTTGGGTGGG` |
| 2A5R | NMR | — | unresolved | 3 | K | 1 | POH | `TGAGGGTGGIGAGGGTGGGGAAGG` |
| 2HRI | X-ray | 2.09 | parallel | 3 | K | 2 | POH | `TAGGGTTAGGG` |
| 2JT7 | NMR | — | parallel | 4 | K | 4 | DMY | `TGGGGT` |
| 2JWQ | NMR | — | not annotated | — | — | 2 | MM0 | `TTAGGGT` |
| 2KVY | NMR | — | not annotated | — | — | 4 | KVY | `TGGGGT` |
| 2L7V | NMR | — | parallel | 3 | K | 2 | QUL | `TGAGGGTGGGTAGGGTGGGTAA` |
| 2MB3 | NMR | — | hybrid | 3 | K | 1 | L2H | `TTGGGTTAGGGTTAGGGTTAGGGA` |
| 2MCC | NMR | — | not annotated | — | — | 1 | RUL | `AGGGTTAGGGTTAGGGTTAGGG` |
| 2MCO | NMR | — | not annotated | — | — | 1 | 2FJ | `AGGGTTAGGGTTAGGGTTAGGG` |
| 2MGN | NMR | — | not annotated | — | — | 1 | PQ3 | `TGAGGGTGGTGAGGGTGGGGAAGG` |
| 2MS6 | NMR | — | not annotated | — | — | 2 | QUE | `TTAGGGT` |
| 2N6C | NMR | — | not annotated | — | — | 2 | QUE | `TGAGGGTGGTGAGGGTGGGGAAGG` |
| 3CCO | X-ray | 2.20 | not annotated | — | — | 3 | NII | `TAGGGTTAGGGT` |
| 3CDM | X-ray | 2.10 | unresolved | 6 | K | 6 | NII | `TAGGGTTAGGGTTAGGGTTAGGG` |
| 3CE5 | X-ray | 2.50 | parallel | 3 | K | 1 | BRA | `TAGGGTTAGGGT` |
| 3EM2 | X-ray | 2.30 | antiparallel | 4 | K | 1 | NCE | `GGGGTTTTGGGG` |
| 3EQW | X-ray | 2.20 | antiparallel | 4 | K | 1 | NCI | `GGGGTTTTGGGG` |
| 3ERU | X-ray | 2.00 | antiparallel | 4 | K | 1 | NCJ | `GGGGTTTTGGGG` |
| 3ES0 | X-ray | 2.20 | antiparallel | 4 | K | 1 | NCK | `GGGGTTTTGGGG` |
| 3ET8 | X-ray | 2.45 | antiparallel | 4 | K | 1 | NCL | `GGGGTTTTGGGG` |
| 3EUI | X-ray | 2.20 | unresolved | 5 | K | 2 | NC5, NCI | `GGGGTTTTGGGG` |
| 3EUM | X-ray | 1.78 | antiparallel | 4 | K | 1 | NCQ | `GGGGTTTTGGGG` |
| 3NYP | X-ray | 1.18 | antiparallel | 4 | K | 1 | RNR | `GGGGTTTTGGGG` |
| 3NZ7 | X-ray | 1.10 | antiparallel | 4 | K | 1 | SNS | `GGGGTTTTGGGG` |
| 3QCR | X-ray | 3.20 | not annotated | — | — | 1 | R14 | `TAGGGTTAGGGT` |
| 3QSC | X-ray | 2.40 | not annotated | — | — | 1 | CUF | `AGGGTUAGGGTT` |
| 3QSF | X-ray | 2.40 | not annotated | — | — | 1 | NUF | `AGGGTTAGGGTT` |
| 3R6R | X-ray | 2.40 | parallel | 3 | K | 4 | BER | `AGGGTTAGGGTTAGGGTTAGGG` |
| 3SC8 | X-ray | 2.30 | parallel | 3 | K | 1 | R8G | `AGGGTTAGGGTTAGGGTTAGGG` |
| 3T5E | X-ray | 2.10 | parallel | 3 | K | 1 | T5E | `AGGGTTAGGGTTAGGGTTAGGG` |
| 3TVB | X-ray | 1.08 | not annotated | — | — | 4 | DM1 | `GGGG` |
| 3UYH | X-ray | 1.95 | parallel | 3 | K | 1 | 0DX | `AGGGTTAGGGTTAGGGTTAGGG` |
| 4DA3 | X-ray | 2.40 | parallel | 3 | K | 1 | 0DX | `GGGTTAGGGTTAGGGTTAGGG` |
| 4DAQ | X-ray | 2.75 | parallel | 3 | K | 1 | R8G | `GGGTTAGGGTTAGGGTTAGGG` |
| 4FXM | X-ray | 1.65 | parallel | 3 | K | 1 | MMP | `AGGGTTAGGGTTAGGGTTAGGG` |
| 4G0F | X-ray | 2.15 | parallel | 3 | K | 1 | MMP | `AGGGTTAGGGTTAGGGTTAGGG` |
| 4P1D | X-ray | 1.55 | not annotated | — | — | 1 | KPT | `TAGGGTTAGGGT` |
| 5CCW | X-ray | 1.89 | parallel | 3 | K | 3 | 51O | `TAGGGTTAGGGTTAGGGTTAGGG` |
| 5CDB | X-ray | 1.70 | parallel | 3 | K | 1 | 50B | `TAGGGTTAGGGT` |
| 5HIX | X-ray | 2.48 | antiparallel | 4 | K | 1 | 61Q | `GGGGTTTTGGGG` |
| 5LIG | NMR | — | parallel | 3 | K | 2 | 6XM | `TAGGGAGGGTAGGGAGGGT` |
| 5LS8 | X-ray | 1.78 | antiparallel | 3 | K | 6 | KSB, QHL | `TAGGGTTA` |
| 5MVB | NMR | — | hybrid | 3 | K | 1 | AUZ | `TTAGGGTTAGGGTTAGGGTTAGGGTT` |
| 5W77 | NMR | — | parallel | 3 | K | 2 | 9WP | `TGAGGGTGGGTAGGGTGGGTAA` |
| 5Z80 | NMR | — | not annotated | — | — | 1 | 9F0 | `AAAGGGTTAGGGTTAGGGTTAGGGAA` |
| 5Z8F | NMR | — | not annotated | — | — | 4 | 9F0 | `AAAGGGTTAGGGTTAGGGTTAGGGAA` |
| 6CCW | NMR | — | hybrid | 3 | K | 1 | EWV | `TTAGGGTTAGGGTTAGGGTTAGGGTT` |
| 6H5R | X-ray | 2.00 | not annotated | — | — | 4 | FTQ | `TAGGGTTAGGGTTAGGGTTAGGGT` |
| 6JJ0 | NMR | — | parallel | 3 | K | 1 | BO6 | `TGAGGGTGGGTAGGGTGGGTAA` |
| 6JWD | NMR | — | parallel | 3 | K | 1 | BER | `GGGGCGGGGCGGGGCGGGGT` |
| 6JWE | NMR | — | not annotated | — | — | 1 | LOC | `GGGGCGGGGCGGGGCGGGGT` |
| 6KFI | NMR | — | not annotated | — | — | 1 | D6F | `AAAGGGTTAGGGTTAGGGTTAGGGAA` |
| 6KFJ | NMR | — | not annotated | — | — | 1 | D6F | `TTAGGGTTAGGGTTAGGGTTAGGGTT` |
| 6KFL | X-ray | 1.92 | unresolved | 4 | K | 1 | POH | `GGCTCGGCGGCGGA` |
| 6KN4 | NMR | — | parallel | 3 | K | 2 | DM2 | `TTAGGGT` |
| 6KXZ | NMR | — | unresolved | 2 | — | 2 | DM6 | `TTAGGGT` |
| 6LNZ | NMR | — | parallel | 3 | K | 1 | EL9 | `CGGGGCGGGCCTTGGGCGGGGT` |
| 6O2L | NMR | — | parallel | 3 | K | 2 | BO6 | `TGAGGGTGGGTAGGGTGGGTAA` |
| 6P45 | X-ray | 2.34 | not annotated | — | — | 2 | MMP | `TGGGTTGGGTTGGGTTGGGT` |
| 6PNK | X-ray | 2.39 | not annotated | — | — | 2 | MMP | `GGGTTGGGTTGGGTTGGG` |
| 6RNL | X-ray | 1.88 | parallel | 3 | K | 4 | RKL | `TAGGGTT` |
| 6S15 | X-ray | 1.70 | not annotated | — | — | 1 | KQT | `TAGGGTTAGGGT` |
| 6SX3 | NMR | — | not annotated | — | — | 1 | LWQ | `GGGAGCGAGGGAGCGAGGGAGCGAGGGAGCG` |
| 6XCL | X-ray | 2.70 | unresolved | 6 | K | 3 | V4A | `AGGGTTAGGGTTAGGGTTAGGG` |
| 7CPS | NMR | — | parallel | 4 | K | 2 | DM6 | `TTGGGGT` |
| 7CSK | NMR | — | not annotated | — | — | 2 | DM2 | `TTGGGGT` |
| 7EL7 | NMR | — | hybrid | 3 | K | 1 | J70 | `AGGGAGAGGAGAGCTCTGGGTTGGGTGGG` |
| 7KBW | NMR | — | parallel | 3 | K | 2 | WAM | `TGAGGGTGGGTAGGGTGGGGAA` |
| 7KBX | NMR | — | parallel | 3 | K | 2 | WAM | `TGAGGGTGGGTAGGGTGGGTAA` |
| 7MSV | NMR | — | not annotated | — | — | 2 | BER | `AAGGGAGGGCGGCGGGACA` |
| 7N7D | NMR | — | parallel | 3 | K | 2 | BER | `TGAGGGTGGGTAGGGTGGGGAA` |
| 7N7E | NMR | — | parallel | 3 | K | 2 | BER | `TGAGGGTGGGTAGGGTGGGGAA` |
| 7PNG | NMR | — | unresolved | 3 | K | 1 | 7V5 | `XTAGGTGGGTAGGGTGGGCTAGTCATTTTGACTAGG` |
| 7PNL | X-ray | 1.83 | parallel | 3 | K | 2 | 7VE | `AGGGTTAGGGTTAGGGTTAGGGT` |
| 7QVQ | X-ray | 2.40 | parallel | 3 | K | 3 | I6K | `TAGGGTTAGGGTTAGGGTTAGGGT` |
| 7V3T | NMR | — | not annotated | — | — | 1 | 5L1 | `GGTTGGTGTGGTTGG` |
| 7W9N | NMR | — | not annotated | — | — | 1 | 97U | `CGATCGGGTGTGGGTGGCGTAAAGGGAGCATCG` |
| 7X2Z | NMR | — | hybrid | 3 | K | 1 | 7U0 | `AGGGAGAGGAGAGCTCTGGGTTGGGTGGG` |
| 7X3A | NMR | — | hybrid | 3 | K | 1 | 7V8 | `AGGGAGAGGAGAGCTCTGGGTTGGGTGGG` |
| 7X8M | NMR | — | unresolved | 3 | K | 2 | BER | `XGAGGGCGGTGTGGGAATAGGGAA` |
| 7X8O | NMR | — | unresolved | 3 | K | 2 | KPT | `XGAGGGCGGTGTGGGAATAGGGAA` |
| 7Z9L | NMR | — | unresolved | 2 | K | 1 | PQ3 | `TAGGGTTAGGGTTAGGGTTAGGG` |
| 7ZUR | X-ray | 1.60 | not annotated | — | — | 1 | K0F | `TAGGGTTAGGGT` |
| 8AAD | X-ray | 2.04 | not annotated | — | — | 1 | LKO | `TAGGGTTAGGGT` |
| 8ABD | NMR | — | unresolved | 3 | K | 1 | PQ3 | `XTAGGTGGGTAGGGTGGGCTAGTCATTTTGACTAGG` |
| 8ABN | NMR | — | not annotated | — | — | 1 | LNF | `GGTTGGCGCGAAGCATTCGCGGGTTGG` |
| 8D78 | X-ray | 2.12 | not annotated | — | — | 1 | MMP | `GGGGTTGGGGTTGGGGTTGGGG` |
| 8D79 | X-ray | 1.99 | not annotated | — | — | 1 | MMP | `TGGGGTTGGGGTTGGGGTTGGGGT` |
| 8EBO | X-ray | 1.98 | not annotated | — | — | 1 | MMP | `GAGGGAGGGAGGGAAAAGGGGA` |
| 8EDP | X-ray | 2.01 | not annotated | — | — | 1 | MMP | `AGGGAAAAGGGGAGGGAAAAGGGGA` |
| 8FHV | X-ray | 2.50 | not annotated | — | — | 1 | 2ZY | `CTTAGTAGGGATGATGCGGCAGTGGGCTTCGCAGTTCCTGCGAGGGGACTAAG` |
| 8FHX | X-ray | 2.50 | antiparallel | 2 | K | 1 | 2ZY | `CTTAGTAGGGATGATGCGGCAGTGGGCTTCGCAGTTCCTGCGAGGGGACTAAG` |
| 8FHZ | X-ray | 2.60 | antiparallel | 2 | K | 1 | 747 | `CTTAGTAGGGATGATGCGGCAGTGGGCTTCGCAGTTCCTGCGAGGGGACTAAG` |
| 8FI0 | X-ray | 3.00 | antiparallel | 2 | K | 1 | X5R | `CTTAGTAGGGATGATGCGGCAGTGGGCTTCGCAGTTCCTGCGAGGGGACTAAG` |
| 8FI1 | X-ray | 2.60 | antiparallel | 2 | K | 1 | 747 | `CTTAGTAGGGATGATGCGGGAGTGGGCTTCGCAGTTCCTGCGAGGGGACTAAG` |
| 8FI2 | X-ray | 3.00 | antiparallel | 2 | K | 1 | 2ZY | `CTTAGTAGGGATGATGCGGTAGTGGGCTTCGCAGTTCCTGCGAGGGGACTAAG` |
| 8FI7 | X-ray | 2.90 | antiparallel | 2 | K | 1 | 747 | `CTTAGTAGGGATGATGCGGTAGTGGGCTTCGCAGTTCCTGCGAGGGGACTAAG` |
| 8FI8 | X-ray | 2.80 | antiparallel | 2 | K | 1 | X5R | `CTTAGTAGGGATGATGCGGTAGTGGGCTTCGCAGTTCCTGCGAGGGGACTAAG` |
| 8GP7 | NMR | — | parallel | 3 | K | 1 | JOC | `GGGGCGGGGCGGGGCGGGGT` |
| 8IJC | NMR | — | unresolved | 2 | K | 1 | Q3Z | `AGGGAGAGGAGAGCTCTGGGTTGGGTGGG` |
| 8P6B | X-ray | 2.50 | not annotated | — | — | 1 | 0K8 | `GGGTTTGGGTTAGGGTTAGGG` |
| 8R6H | NMR | — | hybrid | 3 | K | 1 | PQ3 | `GGGCGCGAAGCATTCGCGGGGTTAGGGTTAGGG` |
| 8T8T | X-ray | 1.62 | unresolved | 3 | K | 2 | YSQ | `GTTGGGGTTGGGGTTGGGGTTGGGG` |
| 8TAA | X-ray | 1.45 | not annotated | — | — | 1 | MMP | `GTGGTGGTGGTGATGGTGGTGGTGG` |
| 8TWH | X-ray | 2.47 | unresolved | 6 | K | 10 | LG1 | `GGGTTGGGTTGGGTTGGG` |
| 8Y2R | NMR | — | parallel | 3 | K | 2 | KPT | `TAAGGGAGGGAGGGAAGGGAGC` |
| 8YU3 | NMR | — | hybrid | 3 | K | 2 | H9C | `TAGGGAGGGTAGGGAGGGT` |
| 8ZW3 | NMR | — | parallel | 3 | K | 2 | BER | `TCTGGGCGGGCGAGGGCGGGAGC` |
| 9B6Z | NMR | — | hybrid | 3 | K | 1 | H9C | `TAGGGAGGGTAGGGAGGGT` |
| 9C73 | X-ray | 1.66 | hybrid | 4 | K | 1 | A1AVT | `GTTGGGGTTGGGGTTGGGGTTGGGG` |
| 9DQE | NMR | — | parallel | 3 | K | 2 | KPT | `TGAGGGAGGGCGGGAGGGAAT` |
| 9E8E | X-ray | 1.65 | hybrid | 4 | K | 1 | A1AVT | `GTTGGGGTTGGGGTTGGGGTTGGGG` |
| 9GVI | NMR | — | not annotated | — | — | 1 | PQ3 | `GCGGGAGGGCGCGCCAGCGGGGTCGGG` |
| 9GVV | NMR | — | not annotated | — | — | 1 | LWQ | `GCGGGAGGGCGCGCCAGCGGGGTCGGG` |
| 9JO1 | NMR | — | parallel | 3 | K | 2 | BER | `TGAGGGAGGGCGGGAGGGAAT` |
| 9JX5 | NMR | — | not annotated | — | — | 1 | 7V8 | `GGGCCTGGGCCTGGGCCTGGG` |
| 9KG8 | NMR | — | parallel | 3 | K | 2 | BER | `AAAGGGTCGGGACTGGGCGGGGTT` |
| 9L4E | NMR | — | parallel | 3 | K | 2 | A1EIH | `TGAGGGTGGGTAGGGTGGGTAA` |
| 9P3A | X-ray | 2.34 | unresolved | 4 | K | 2 | MMP | `TGTGGTGGTGGTGTTGGTGGTGGTGTG` |

---

## S6. Every clustered result under both clustering units

§2.6 clusters on the chain sequence *and* its
multiplicity. The coarser alternative, the sequence alone,
merges the seven pairs that differ only in how many chains
carry the sequence and is the more conservative unit: fewer
clusters acknowledge more correlation and give wider
intervals. Table S7 runs every clustered result in the paper
under both.

**One quantity moves.** The §3.6 receptor-to-ligand
variance ratio falls from **1.77 to 1.38**, the receptor
component from 22.4% to 20.8% of the total and the ligand
component rising from 12.6% to 15.0%. The direction survives
and the GEE view stays the wrong way round under both, so
the conclusion §3.6 draws is unchanged — an
association, not a share of variance, and no priority
between receptor and ligand. But the ratio itself is
sensitive to a defensible change of unit, which is a further
reason not to read a spending priority into it, and
§3.6 now says so.

**Nothing else in Table S7 does.** The §3.2 headline
difference
stays at 12.0 points with an interval that still excludes
zero, both pose-count gains keep intervals clear of zero,
and §3.9's fold permutation is identical to three
decimal places. The separability verdicts of §§3.1,
3.5 and 3.7 are unchanged arm for arm.

**The one count that should move, does.** Sequences
with inconsistent topology across depositions go from 4 to 7, because
collapsing the stoichiometry puts depositions of different
folds into one cluster. That is the caveat §3.9 already
states — sequence is a proxy for fold and not the same
thing — arriving from the other direction, and it is why
the finer unit is the one reported.

**The per-arm intervals.** The eleven of them are
the one clustered result not in Table S7, because
they are a table of their own rather than a single
figure; Table S8 gives them under both units. No
interval changes width by more than **2.6 points**
(Glide SP + NA at best-of-10). The coarser unit widens 7 of the 11 at top-1
and 5 of the 11 at best-of-10, which is the
direction fewer clusters predict, but not uniformly:
the intervals shift as well as widen.

One pair moves. RxDock and smina Vinardo, Glide's box, compared at best-of-10, go
from intervals that overlap by 0.2 points to
intervals that clear each other by 0.5 — a
change of side for two intervals that essentially
touch under either unit. We name it because a
reader will read Table S8 for overlap, and note
that overlap between two marginal intervals is
not a test of the difference between them: the
paired tests of §3.1 are, and those are
identical under both units, arm for arm.

**Table S7.** Every clustered figure under both units.
Generated by `cluster_sensitivity.py`, which runs the whole
analysis twice and restores the paper's own tables
afterwards.

| quantity | sequence and stoichiometry (published) | sequence alone |
|---|---:|---:|
| clusters resampled | 62 | 55 |
| §3.2 ranking − program difference (points) | 12.0 | 12.0 |
| §3.2 that difference, interval low | 1.5 | 1.1 |
| §3.2 that difference, interval high | 18.6 | 18.4 |
| §3.2 Vina pose-count gain, interval low | 14.3 | 13.9 |
| §3.2 Vina pose-count gain, interval high | 28.7 | 29.6 |
| §3.2 Vinardo pose-count gain, interval low | 8.3 | 8.0 |
| §3.2 Vinardo pose-count gain, interval high | 17.5 | 18.0 |
| §3.6 receptor : ligand variance ratio | **1.77** | **1.38** |
| §3.6 receptor component (% of total) | 22.4 | 20.8 |
| §3.6 ligand component (% of total) | 12.6 | 15.0 |
| §3.6 residual (% of total) | 65.0 | 64.1 |
| §3.6 GEE within-receptor correlation | 0.201 | 0.193 |
| §3.6 GEE within-ligand correlation | 0.219 | 0.219 |
| §3.9 spread between fold-class means (programs) | 1.37 | 1.37 |
| §3.9 that spread's permutation p | 0.134 | 0.134 |
| §3.9 sequences with inconsistent topology across depositions | **4** | **7** |

**Table S8.** Table S2's per-arm clustered intervals
under both units, as 95% intervals in percentage
points.

| arm | top-1, published | top-1, sequence alone | best-of-10, published | best-of-10, sequence alone |
|---|---|---|---|---|
| Glide SP | 14.2–28.1 | 14.1–28.2 | 33.7–55.6 | 33.1–56.4 |
| Glide SP + NA | 12.8–29.1 | 12.5–29.7 | 32.2–54.9 | 31.1–56.4 |
| Glide XP | 10.9–23.7 | 10.7–23.7 | 24.9–43.8 | 25.1–43.5 |
| Glide XP + NA | 12.7–26.9 | 12.6–26.7 | 24.1–42.3 | 23.8–42.4 |
| RxDock | 10.0–21.3 | 9.8–21.6 | 39.1–57.3 | 39.6–56.7 |
| DOCK 6 grid | 12.1–24.9 | 12.1–25.0 | 25.0–44.8 | 24.6–45.5 |
| DOCK 6 GB/SA | 11.3–23.1 | 11.2–23.4 | 24.5–44.4 | 24.0–45.1 |
| smina Vinardo | 8.6–20.6 | 8.7–20.7 | 23.8–40.8 | 24.2–40.5 |
| smina Vinardo, Glide's box | 5.7–14.9 | 5.6–15.0 | 23.1–39.3 | 23.2–39.1 |
| smina Vina | 7.0–16.9 | 7.0–16.8 | 21.5–38.3 | 21.7–38.3 |
| smina Vina, Glide's box | 5.6–12.9 | 5.8–12.6 | 19.3–36.6 | 19.5–36.8 |

<!-- end supp_tables -->

## S7. Pose re-ranking: every arm, every term, and what failed

Supporting §3.11. Everything in this section is exploratory. The one claim
that does not need that qualification is the first row of Table S8 — Glide
XP's own docking score, the only term specified before any data were seen.

### S7.1 Why the AUC is computed within pools

A pool is the set of poses one arm produced for one instance. A term's AUC is
the chance it ranks a correct pose of that instance ahead of an incorrect
pose of the same instance, ties a half, averaged over the 49 Glide XP pools
holding both. Ranking every pose of every instance together instead answers a
different question, because complexes differ in how favourably they score at
all, and the difference is not small:

| Term | AUC within pools | AUC pooled across instances |
|---|---|---|
| `r_i_docking_score` | 0.496 | 0.630 |
| `r_i_glide_energy` | 0.656 | 0.600 |
| `r_i_glide_evdw` | 0.625 | 0.661 |
| `r_i_glide_ecoul` | 0.557 | 0.404 |
| `r_i_glide_emodel` | 0.602 | 0.612 |

Pooled, XP's docking score looks informative at 0.630; within pools it is at
chance. The pooled figure is picking up that tightly scoring complexes are
also the ones whose poses are more often correct, which is a statement about
the benchmark's composition and not about ranking. The Coulomb term inverts
between the two. Only the first column is used anywhere in this paper.

### S7.2 Every term, with cluster bootstrap intervals

Table S8. Glide XP, the 49 pools holding both a correct and an incorrect
pose; intervals resample whole clusters 5 000 times.

| Term | What it is | AUC | 95% CI | Excludes 0.5 |
|---|---|---|---|---|
| `r_i_docking_score` | the score XP ranks by | 0.496 | 0.405–0.594 | no |
| `r_i_glide_energy` | Coulomb plus van der Waals | 0.656 | 0.568–0.756 | yes |
| `r_i_glide_evdw` | van der Waals alone | 0.625 | 0.544–0.720 | yes |
| `r_i_glide_ecoul` | Coulomb alone | 0.557 | 0.446–0.670 | no |
| `r_i_glide_emodel` | the model energy used to pick between conformers | 0.602 | 0.515–0.704 | yes |

`r_i_glide_energy` is exactly `ecoul` plus `evdw`. The discrimination sits in
the van der Waals part; the Coulomb part alone does not clear chance, and a
ligand-efficiency field returns the docking score's value exactly, because it
is that score divided by a quantity that is constant within a pool and so
ranks the poses identically — a consistency check on the machinery rather than a result.

### S7.3 The two p-values, and why only one is reported

An earlier version of this analysis doubled the lower tail of the cluster
bootstrap and reported that as a p-value. It is not one. A bootstrap
describes where the estimate would fall were the data resampled; a p-value is
how often a null hypothesis would produce something at least this extreme.
Substituting one for the other is anti-conservative here, and for one arm it
is nonsensical:

| Arm | Gain | Doubled bootstrap tail | Cluster sign-flip permutation |
|---|---|---|---|
| Glide SP | −1.7 | 0.000 | 1.000 |
| Glide SP + NA | −1.1 | 0.465 | 0.771 |
| Glide XP | +4.9 | 0.032 | 0.066 |
| Glide XP + NA | −1.6 | 0.351 | 0.613 |
| RxDock | +1.9 | 0.545 | 0.603 |

The Glide SP row is the warning: a loss of 1.7 points is assigned a p-value of
zero, because every resampled replicate fell on one side of zero and doubling
an empty tail gives nothing. The permutation test flips the sign of each
cluster's paired difference under the null that re-ranking changes nothing,
which is a test of that null; it costs the assumption that the difference is
symmetric about zero under the null, which is weaker than assuming its shape.
Only the permutation column is reported in the body. Both are kept in
`rerank_summary.tsv` as `*_p` and `*_p_doubled_boot`.

### S7.4 A withdrawn result

Contacts were first counted against `prep_work/<PDB>/<PDB>_in.mae`, which the
file name suggests is the docking input. It is the prepared **complex**: the
deposited ligand is still present in it for 179 of the 184 Glide XP
instances. A pose lying where the real ligand lies therefore collected
contacts with the answer, and the counting gave an AUC of 0.818 and a gain of
10.9 points — both circular, and both withdrawn. Recounted against
`prep/rec/<PDB>.pdb`, which holds no ligand, the same quantity gives an AUC
of **0.589** and a gain of **+2.7** points (**−1.1 to +6.2**, p = 0.277); a
count restricted by residue name to chain nucleotides in the contaminated
file, an independent way of removing the ligand, gives 0.601 and the same
+2.7. The withdrawn figures are recorded here because the contamination is
invisible from the file name and the next person to reach for that file will
reach for the same one.

The corrected result is also the answer to whether the interaction energy is
merely counting buried atoms. It is not: a contact count discriminates less
well than the energy term it would be standing in for, and worse than the van
der Waals component alone.

### S7.5 Two mechanisms that did not hold

**Reversals.** Three of the four clusters that lose ground under re-ranking
lose it to a reversal of the kind §3.8 describes, and the individual cases are
striking. In all three — `8FI7_747_A106`, `8TWH_LG1_H103` and
`9DQE_KPT_X102` — the pose Glide ranked first lay within **1.27** Å of the
deposited one, and the pose that replaced it lay **5.66 to 7.98** Å away at a
projection correlation no higher than **−0.87**. They do not amount to an
enrichment. Only the *wrong* pose of each pair is
free to be a reversal: a rescued instance's new pose and a broken instance's
displaced pose are correct by definition, and a correct pose is not a
reversal, so a comparison between those cells and the free ones would
manufacture an effect from nothing. Tested against each instance's own pool
reversal rate and resampling clusters, 5 of 16 rescued instances had a
reversal displaced (p = 0.648) and 3 of 7 broken instances gained one
(p = 0.444), against a pool-wide reversal rate of 33.7%.

**Ligand symmetry.** If a ligand's reversal is hard to distinguish because
the ligand is nearly symmetric end to end, the term's discrimination should
degrade with symmetry. A pseudo-two-fold measure — the smallest RMSD between
a ligand and its own 180° image about an axis across its long axis, atoms
paired by a linear assignment that forbids pairing unlike elements — gives a
median of 1.60 Å over 184 ligands, 0.41 after dividing by the radius of
gyration. Its association with the term's ability to reject a reversal is
ρ = **−0.055** (**−0.526 to +0.405**, 25 pools) and with the energy margin
between the correct pose and its best reversed rival ρ = **+0.033**
(**−0.409 to +0.435**). Both intervals are wide enough to contain
associations of either sign and moderate size, so these are not demonstrations
that symmetry is irrelevant — they are a failure to resolve any effect at this
size, which is a different and weaker statement. The least symmetric ligand in
the broken set is the one with the largest displacement.

What the data do show is that the degeneracy is general rather than
reversal-specific. In the 14 pools holding a correct pose, a reversed
incorrect pose and a non-reversed incorrect one, the correct pose leads its
best reversed rival by a median of **0.75** kcal/mol and its best non-reversed
rival by **0.30**, where the pool's energies span a median of **5.4**
(p = 0.542 between the two). XP's energy surface is close to flat with respect
to which pose is right, for reversals and for everything else.

### S7.6 Reproducing this section

`rerank.py` writes every figure above to `rerank_summary.tsv`, including the
withdrawn and negative ones, and `python3 rerank.py --self-test` checks the
parts that are not a direct read of the pose files: the AUC tie convention,
the Holm sequence, the fact that a pooled AUC can invert a within-pool one,
that a leave-one-cluster-out fold cannot see the cluster it is scoring, that
the sign-flip test is the more conservative of the two, and that the symmetry
measure returns zero for an exactly flippable shape and scales with its
coordinates.
