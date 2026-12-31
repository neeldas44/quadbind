# Supplementary information

*QuadBind: a curated structural benchmark shows that quadruplex docking loses
more accuracy to final pose ranking than to any of eleven program
configurations*

Section and table numbers prefixed **S** are this file's own; unprefixed
references point to the main text.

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
  every pass. Aggregate rates move by at most 1.0 point, so published rates are
  safe to ±1 point, but **no single Vina-family pose comparison should be cited
  as a fact about a complex from one run** — a point that applies to much of the
  existing literature.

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
whole quadruplex sequences, which is the unit §2.6 clusters on elsewhere. The
intervals widen, but not by much — Glide SP's top-1 interval goes from
15.5–27.3 to 14.2–28.1 — so the independence assumption was not carrying the
headline. We report both: Wilson because it is the convention and is exact for
the stated model, the clustered interval because the stated model is wrong.

**Table S2.** Headline rates with 95% intervals from resampling whole
quadruplex sequences rather than instances. Compare with the Wilson intervals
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
every arm but Glide does substantially better against NMR structures
(Table S3). Vinardo recovers **4.8%** of X-ray references at top-1 against
**24.0%** of NMR ones; Vina 6.7% against 16.7%; DOCK 6 grid 12.5% against
24.2%; RxDock's best-of-10 runs 41.8% against 55.2%. Glide SP is the exception
and is flat (21.1% against 20.5%). The effect is not the metal chemistry:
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

**No pose counted as recovered is physically impossible, as far as a clash
screen can tell.** Every top-ranked pose of the 173 ranking failures was
measured against its own prepared receptor: the closest heavy-atom to
heavy-atom contact has a **median of 2.91 Å** and a **minimum of 2.43 Å**, and
**none of the 173** falls below 2.0 Å. That is the narrowest useful form of a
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
Table 6. The remaining five are recorded and reported but are
not part of that split.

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
| `EXCLUDED` | excluded before scoring (2.1) | 4 |

---

## S4. The hard set

The **64 instances** that none of the five independent programs
recovers at best-of-10 (§3.3). An instance a program never
answered counts as unsolved, which is the denominator §3.3
quotes. This is the list the paper refers to as a reusable hard
set; it is given here so that it can be used without rerunning
anything.

**Table S5.** The hard set. Flags are those of Table S4.

| instance | entry | ligand | method | flags |
|---|---|---|---|---|
| `1O0K_DM1_C27` | 1O0K | DM1 | X-RAY | none |
| `26JT_A1EOB_A101` | 26JT | A1EOB | SOLUTION | none |
| `2HRI_POH_A27` | 2HRI | POH | X-RAY | none |
| `2JT7_DMY_B7` | 2JT7 | DMY | SOLUTION | `OVERSIZE` |
| `2JT7_DMY_E7` | 2JT7 | DMY | SOLUTION | `OVERSIZE` |
| `2JT7_DMY_F7` | 2JT7 | DMY | SOLUTION | `OVERSIZE` |
| `2KVY_KVY_B28` | 2KVY | KVY | SOLUTION | `NO_CHANNEL_ION`, `SPECIAL` |
| `2KVY_KVY_C25` | 2KVY | KVY | SOLUTION | `NO_CHANNEL_ION`, `SPECIAL` |
| `2L7V_QUL_A1` | 2L7V | QUL | SOLUTION | none |
| `2MS6_QUE_D101` | 2MS6 | QUE | SOLUTION | none |
| `2N6C_QUE_A101` | 2N6C | QUE | SOLUTION | none |
| `3CCO_NII_A1` | 3CCO | NII | X-RAY | `ASSEMBLY_NEEDED`, `SPECIAL` |
| `3CCO_NII_A2` | 3CCO | NII | X-RAY | `ASSEMBLY_NEEDED`, `SPECIAL` |
| `3CCO_NII_A3` | 3CCO | NII | X-RAY | `ASSEMBLY_NEEDED`, `SPECIAL`, `WEAK_CONTACT` |
| `3CDM_NII_A26` | 3CDM | NII | X-RAY | none |
| `3CDM_NII_A27` | 3CDM | NII | X-RAY | none |
| `3CDM_NII_B26` | 3CDM | NII | X-RAY | none |
| `3CDM_NII_B27` | 3CDM | NII | X-RAY | none |
| `3CDM_NII_B28` | 3CDM | NII | X-RAY | none |
| `3CDM_NII_B29` | 3CDM | NII | X-RAY | none |
| `3EUI_NC5_A57` | 3EUI | NC5 | X-RAY | `OVERSIZE` |
| `3EUI_NCI_C58` | 3EUI | NCI | X-RAY | `OVERSIZE` |
| `3QCR_R14_A15` | 3QCR | R14 | X-RAY | `NO_CHANNEL_ION`, `SPECIAL` |
| `3QSC_CUF_X3016` | 3QSC | CUF | X-RAY | `METAL` |
| `3QSF_NUF_X3016` | 3QSF | NUF | X-RAY | `METAL` |
| `3R6R_BER_A25` | 3R6R | BER | X-RAY | none |
| `3R6R_BER_A26` | 3R6R | BER | X-RAY | none |
| `3SC8_R8G_A23` | 3SC8 | R8G | X-RAY | `OVERSIZE` |
| `3TVB_DM1_A10` | 3TVB | DM1 | X-RAY | `ASSEMBLY_NEEDED`, `NO_CHANNEL_ION`, `SPECIAL`, `WEAK_CONTACT` |
| `3TVB_DM1_A9` | 3TVB | DM1 | X-RAY | `ASSEMBLY_NEEDED`, `NO_CHANNEL_ION`, `SPECIAL` |
| `3TVB_DM1_B11` | 3TVB | DM1 | X-RAY | `ASSEMBLY_NEEDED`, `NO_CHANNEL_ION`, `SPECIAL`, `WEAK_CONTACT` |
| `3TVB_DM1_B12` | 3TVB | DM1 | X-RAY | `ASSEMBLY_NEEDED`, `NO_CHANNEL_ION`, `SPECIAL`, `WEAK_CONTACT` |
| `3UYH_0DX_A104` | 3UYH | 0DX | X-RAY | `OVERSIZE` |
| `4DA3_0DX_A104` | 4DA3 | 0DX | X-RAY | `OVERSIZE` |
| `4DAQ_R8G_A104` | 4DAQ | R8G | X-RAY | `OVERSIZE` |
| `4G0F_MMP_A104` | 4G0F | MMP | X-RAY | none |
| `5CDB_50B_A102` | 5CDB | 50B | X-RAY | none |
| `5HIX_61Q_A105` | 5HIX | 61Q | X-RAY | none |
| `5LS8_QHL_A102` | 5LS8 | QHL | X-RAY | `METAL` |
| `5W77_9WP_A103` | 5W77 | 9WP | SOLUTION | none |
| `6H5R_FTQ_A104` | 6H5R | FTQ | X-RAY | `METAL` |
| `6JWD_BER_A101` | 6JWD | BER | SOLUTION | none |
| `6JWE_LOC_A101` | 6JWE | LOC | SOLUTION | none |
| `6KN4_DM2_A101` | 6KN4 | DM2 | SOLUTION | `AMBIGUOUS_REF`, `RAISED_CUT` |
| `6KN4_DM2_A102` | 6KN4 | DM2 | SOLUTION | `AMBIGUOUS_REF`, `RAISED_CUT` |
| `6KXZ_DM6_A101` | 6KXZ | DM6 | SOLUTION | `AMBIGUOUS_REF`, `NO_CHANNEL_ION`, `RAISED_CUT`, `SPECIAL` |
| `6P45_MMP_A104` | 6P45 | MMP | X-RAY | none |
| `6P45_MMP_B103` | 6P45 | MMP | X-RAY | none |
| `7CPS_DM6_A101` | 7CPS | DM6 | SOLUTION | `AMBIGUOUS_REF`, `RAISED_CUT` |
| `7CSK_DM2_A102` | 7CSK | DM2 | SOLUTION | `AMBIGUOUS_REF`, `NO_CHANNEL_ION`, `RAISED_CUT`, `SPECIAL` |
| `7MSV_BER_X102` | 7MSV | BER | SOLUTION | none |
| `7PNL_7VE_A104` | 7PNL | 7VE | X-RAY | none |
| `7V3T_5L1_A101` | 7V3T | 5L1 | SOLUTION | `METAL` |
| `7W9N_97U_A101` | 7W9N | 97U | SOLUTION | none |
| `7ZUR_K0F_A103` | 7ZUR | K0F | X-RAY | none |
| `8AAD_LKO_A103` | 8AAD | LKO | X-RAY | none |
| `8EBO_MMP_A101` | 8EBO | MMP | X-RAY | none |
| `8EDP_MMP_A106` | 8EDP | MMP | X-RAY | none |
| `8GP7_JOC_A101` | 8GP7 | JOC | SOLUTION | `COVALENT`, `SPECIAL` |
| `8TAA_MMP_A103` | 8TAA | MMP | X-RAY | none |
| `8TWH_LG1_F103` | 8TWH | LG1 | X-RAY | none |
| `8TWH_LG1_J104` | 8TWH | LG1 | X-RAY | none |
| `9JX5_7V8_A101` | 9JX5 | 7V8 | SOLUTION | none |
| `9P3A_MMP_A101` | 9P3A | MMP | X-RAY | none |

---

## S5. Composition of the benchmark

All **123 entries** and **206 instances** of the scored benchmark.
Resolution is given for X-ray entries only; an NMR entry has
none. An instance is one ligand copy in one chain at one
residue number (§2.1), so an entry with several symmetry-related
copies contributes several rows to the benchmark and one row
here.

**Table S6.** Every entry in the scored benchmark.

| entry | method | resolution (Å) | instances | ligands |
|---|---|---:|---:|---|
| 1L1H | X-RAY | 1.75 | 1 | PYN |
| 1NZM | SOLUTION | — | 2 | LG1 |
| 1O0K | X-RAY | 1.17 | 3 | DM1 |
| 26JT | SOLUTION | — | 1 | A1EOB |
| 2A5R | SOLUTION | — | 1 | POH |
| 2HRI | X-RAY | 2.09 | 2 | POH |
| 2JT7 | SOLUTION | — | 4 | DMY |
| 2JWQ | SOLUTION | — | 2 | MM0 |
| 2KVY | SOLUTION | — | 4 | KVY |
| 2L7V | SOLUTION | — | 2 | QUL |
| 2MB3 | SOLUTION | — | 1 | L2H |
| 2MCC | SOLUTION | — | 1 | RUL |
| 2MCO | SOLUTION | — | 1 | 2FJ |
| 2MGN | SOLUTION | — | 1 | PQ3 |
| 2MS6 | SOLUTION | — | 2 | QUE |
| 2N6C | SOLUTION | — | 2 | QUE |
| 3CCO | X-RAY | 2.20 | 3 | NII |
| 3CDM | X-RAY | 2.10 | 6 | NII |
| 3CE5 | X-RAY | 2.50 | 1 | BRA |
| 3EM2 | X-RAY | 2.30 | 1 | NCE |
| 3EQW | X-RAY | 2.20 | 1 | NCI |
| 3ERU | X-RAY | 2.00 | 1 | NCJ |
| 3ES0 | X-RAY | 2.20 | 1 | NCK |
| 3ET8 | X-RAY | 2.45 | 1 | NCL |
| 3EUI | X-RAY | 2.20 | 2 | NC5, NCI |
| 3EUM | X-RAY | 1.78 | 1 | NCQ |
| 3NYP | X-RAY | 1.18 | 1 | RNR |
| 3NZ7 | X-RAY | 1.10 | 1 | SNS |
| 3QCR | X-RAY | 3.20 | 1 | R14 |
| 3QSC | X-RAY | 2.40 | 1 | CUF |
| 3QSF | X-RAY | 2.40 | 1 | NUF |
| 3R6R | X-RAY | 2.40 | 4 | BER |
| 3SC8 | X-RAY | 2.30 | 1 | R8G |
| 3T5E | X-RAY | 2.10 | 1 | T5E |
| 3TVB | X-RAY | 1.08 | 4 | DM1 |
| 3UYH | X-RAY | 1.95 | 1 | 0DX |
| 4DA3 | X-RAY | 2.40 | 1 | 0DX |
| 4DAQ | X-RAY | 2.75 | 1 | R8G |
| 4FXM | X-RAY | 1.65 | 1 | MMP |
| 4G0F | X-RAY | 2.15 | 1 | MMP |
| 4P1D | X-RAY | 1.55 | 1 | KPT |
| 5CCW | X-RAY | 1.89 | 3 | 51O |
| 5CDB | X-RAY | 1.70 | 1 | 50B |
| 5HIX | X-RAY | 2.48 | 1 | 61Q |
| 5LIG | SOLUTION | — | 2 | 6XM |
| 5LS8 | X-RAY | 1.78 | 6 | KSB, QHL |
| 5MVB | SOLUTION | — | 1 | AUZ |
| 5W77 | SOLUTION | — | 2 | 9WP |
| 5Z80 | SOLUTION | — | 1 | 9F0 |
| 5Z8F | SOLUTION | — | 4 | 9F0 |
| 6CCW | SOLUTION | — | 1 | EWV |
| 6H5R | X-RAY | 2.00 | 4 | FTQ |
| 6JJ0 | SOLUTION | — | 1 | BO6 |
| 6JWD | SOLUTION | — | 1 | BER |
| 6JWE | SOLUTION | — | 1 | LOC |
| 6KFI | SOLUTION | — | 1 | D6F |
| 6KFJ | SOLUTION | — | 1 | D6F |
| 6KFL | X-RAY | 1.92 | 1 | POH |
| 6KN4 | SOLUTION | — | 2 | DM2 |
| 6KXZ | SOLUTION | — | 2 | DM6 |
| 6LNZ | SOLUTION | — | 1 | EL9 |
| 6O2L | SOLUTION | — | 2 | BO6 |
| 6P45 | X-RAY | 2.34 | 2 | MMP |
| 6PNK | X-RAY | 2.39 | 2 | MMP |
| 6RNL | X-RAY | 1.88 | 4 | RKL |
| 6S15 | X-RAY | 1.70 | 1 | KQT |
| 6SX3 | SOLUTION | — | 1 | LWQ |
| 6XCL | X-RAY | 2.70 | 3 | V4A |
| 7CPS | SOLUTION | — | 2 | DM6 |
| 7CSK | SOLUTION | — | 2 | DM2 |
| 7EL7 | SOLUTION | — | 1 | J70 |
| 7KBW | SOLUTION | — | 2 | WAM |
| 7KBX | SOLUTION | — | 2 | WAM |
| 7MSV | SOLUTION | — | 2 | BER |
| 7N7D | SOLUTION | — | 2 | BER |
| 7N7E | SOLUTION | — | 2 | BER |
| 7PNG | SOLUTION | — | 1 | 7V5 |
| 7PNL | X-RAY | 1.83 | 2 | 7VE |
| 7QVQ | X-RAY | 2.40 | 3 | I6K |
| 7V3T | SOLUTION | — | 1 | 5L1 |
| 7W9N | SOLUTION | — | 1 | 97U |
| 7X2Z | SOLUTION | — | 1 | 7U0 |
| 7X3A | SOLUTION | — | 1 | 7V8 |
| 7X8M | SOLUTION | — | 2 | BER |
| 7X8O | SOLUTION | — | 2 | KPT |
| 7Z9L | SOLUTION | — | 1 | PQ3 |
| 7ZUR | X-RAY | 1.60 | 1 | K0F |
| 8AAD | X-RAY | 2.04 | 1 | LKO |
| 8ABD | SOLUTION | — | 1 | PQ3 |
| 8ABN | SOLUTION | — | 1 | LNF |
| 8D78 | X-RAY | 2.12 | 1 | MMP |
| 8D79 | X-RAY | 1.99 | 1 | MMP |
| 8EBO | X-RAY | 1.98 | 1 | MMP |
| 8EDP | X-RAY | 2.01 | 1 | MMP |
| 8FHV | X-RAY | 2.50 | 1 | 2ZY |
| 8FHX | X-RAY | 2.50 | 1 | 2ZY |
| 8FHZ | X-RAY | 2.60 | 1 | 747 |
| 8FI0 | X-RAY | 3.00 | 1 | X5R |
| 8FI1 | X-RAY | 2.60 | 1 | 747 |
| 8FI2 | X-RAY | 3.00 | 1 | 2ZY |
| 8FI7 | X-RAY | 2.90 | 1 | 747 |
| 8FI8 | X-RAY | 2.80 | 1 | X5R |
| 8GP7 | SOLUTION | — | 1 | JOC |
| 8IJC | SOLUTION | — | 1 | Q3Z |
| 8P6B | X-RAY | 2.50 | 1 | 0K8 |
| 8R6H | SOLUTION | — | 1 | PQ3 |
| 8T8T | X-RAY | 1.62 | 2 | YSQ |
| 8TAA | X-RAY | 1.45 | 1 | MMP |
| 8TWH | X-RAY | 2.47 | 10 | LG1 |
| 8Y2R | SOLUTION | — | 2 | KPT |
| 8YU3 | SOLUTION | — | 2 | H9C |
| 8ZW3 | SOLUTION | — | 2 | BER |
| 9B6Z | SOLUTION | — | 1 | H9C |
| 9C73 | X-RAY | 1.66 | 1 | A1AVT |
| 9DQE | SOLUTION | — | 2 | KPT |
| 9E8E | X-RAY | 1.65 | 1 | A1AVT |
| 9GVI | SOLUTION | — | 1 | PQ3 |
| 9GVV | SOLUTION | — | 1 | LWQ |
| 9JO1 | SOLUTION | — | 2 | BER |
| 9JX5 | SOLUTION | — | 1 | 7V8 |
| 9KG8 | SOLUTION | — | 2 | BER |
| 9L4E | SOLUTION | — | 2 | A1EIH |
| 9P3A | X-RAY | 2.34 | 2 | MMP |

<!-- end supp_tables -->
