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
four uniform thresholds with those raised cuts set aside, so the headline
definition carries the result. It does not: at a uniform 2.0 Å no arm's top-1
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

