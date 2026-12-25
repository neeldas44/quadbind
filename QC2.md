# Second QC pass: trying to break my own repair

> **Re-read end to end on 25 December, against the clean nine-arm pass.** Unlike
> QC.md, which had two claims that were wrong rather than stale, nothing in this
> file is false. Its weak points were already declared in it, and they are still
> open:
>
> - ~~**"1102 RMSDs checked, 0 below their centroid distance"**~~ **Closed
>   25 December, and it found a bug.** Re-run against the clean pass it checked
>   1112 rows, not the 1718 available, because `qc_bound.py` keyed its arm map
>   on program names while `pose_rmsd.tsv` calls the RxDock arm `default`. All
>   206 RxDock rows were skipped in silence -- the only visible symptom was a
>   comparison line reading "sp vs rxdock on 0 shared", which is exactly the
>   kind of zero that looks like a formatting quirk. The two tight-box arms
>   were never in the map at all. Fixed, and **1718 of 1730 rows checked
>   (the other 12 are `inf`), 0 below their centroid distance.**
> - ~~**"Composition, seven arms: 1352 pairs, 0 mismatches"**~~ **Closed
>   25 December.** `qc_composition.py` listed five arm directories; it now
>   lists all nine, in step with `score_poses.py`. **1764 reference/pose pairs,
>   0 mismatches.**
> - ~~**The eleven unscoreable rows and the four-row regression stand**~~
>   **Closed 25 December.** The metal-bond rule now strips every metal bond
>   from the reference and from every pose, so all eleven are scored and the
>   four-row regression is gone with them. The diagnosis below is what led
>   there and is kept; the counts in it are history. The change can only lower
>   an RMSD, never raise one, which is disclosed in RESULTS.md.
>
> The one thing re-reading did change is elsewhere: MAESTRO.md called a
> symmetry-aware RMSD check on POH "non-negotiable" and it had never been run.
> It has now -- `obrms` returns 0 for a reversed atom order where an order-blind
> RMSD gives 7.667 Å, and 1.716 Å against a 90° rotation where blind gives
> 7.859 Å. The central metric is symmetry-aware, as required, and this is the
> first time that was demonstrated rather than assumed.

The first pass audited the pipeline. This one assumes the repair itself is
wrong and tries to prove it, because a repair that quietly corrupts the
comparison raises every score while looking like a success. Every check below
is written to fail loudly.

## Could the repair have moved an atom?

If a heavy atom moved, the pose and the answer key are no longer the same
object and every RMSD from them is meaningless.

Heavy atoms compared one by one across all 20 repaired ligands against their
pre-repair backups: **largest movement 0.000000 A**, no element changed, no
count changed. The repair adds bonds, removes spurious protons and re-places
formal charge. It does not touch geometry.

## Could the repair have INFLATED a score?

This is the dangerous one. `pose_bonds` adds a bond wherever a metal and a
donor are within 2.6 A, independently in each file. If a docked pose sits with
a donor at 2.7 A, the pose graph and the reference graph differ -- and a tool
that matched a substructure would then report an RMSD that is too **low**.

It happens: **8 top poses disagree with their reference on coordination
number**, `6LNZ_EL9_A101` (4 vs 3) and `6XCL_V4A` (8 vs 5-7), because the
docking distorted the metal geometry.

**obrms returns `inf` for every one of them, before and after repair.** It
refuses a mismatched graph rather than matching part of it. So the repair
cannot flatter a result: a disagreement becomes a miss, never a low RMSD.

## Does obrms ignore hydrogens?

It had to, because `prep/ref` is built from the prepared complex while the
ligands went through LigPrep, so the two never shared a hydrogen count, and
the repair removed six more. Tested rather than assumed: a reference with 27
hydrogens against the same molecule with **0** gives **RMSD 0**. Heavy-atom
composition of reference and pose is identical (53 vs 53).

## Is any RMSD arithmetically impossible?

RMSD between two point sets can never be smaller than the distance between
their centroids. That is arithmetic, so it tests the numbers without trusting
the tool that made them.

**1718 RMSDs checked, 0 below their centroid distance** (25 December,
all nine arms; the remaining 12 rows of 1730 are `inf` and have no value
to bound). The earlier figure, 1102, was measured on the pre-clean table
and with a broken arm map -- see the banner.

## Does the record agree with itself?

Two rows showed an RMSD of `2.00` beside a miss flag at a 2.00 A cut. Not a
scoring error: the test uses the full value and those were 2.0012-style, but
the file rounded to two decimals and so contradicted itself in print. Now
written to three decimals. **Disagreements: 0.**

## What is still unscoreable, and why

**This section said the wrong thing until 24 December, and the correction
matters more than the count.** It read: five instances "where the pose's
coordination sphere is distorted past 2.6 A so no graph match exists",
counted as misses because "a pose that does not reproduce the coordination
of a metal complex has not reproduced the structure". That blamed the search
for something our own preparation had done.

For four of the five, the docked ligand and its reference disagreed about
what the metal was bonded to *before any docking happened*. The references
were repaired by a distance rule that bonds any donor inside 2.60 A; the
ligands were repaired only for compounds listed in metal_fix's TARGET. EL9
and V4A were in neither list, so their references gained bonds their ligands
never had, and obrms refused the match. Comparing the two sides across every
metal instance, the only four that disagreed were exactly the four that
scored inf for coordination reasons.

Both have since been repaired at the source: EL9's carbene carbon is bonded
and de-protonated (see METALS.md), and the three V4A references are reverted
to their pre-repair state, since a bis(N^N) platinum(II) has no Pt-C bond and
6XCL is a 2.70 A structure where that geometry is not determined finely
enough to bond on a distance rule.

**Eleven rows remain, all of them Glide:**

| instance | arms |
|---|---|
| `5MVB_AUZ_A103` | xp, xp_na |
| `6XCL_V4A_A101` | sp, sp_na, xp, xp_na |
| `6XCL_V4A_A103` | sp, xp, xp_na |
| `6XCL_V4A_B503` | xp, xp_na |

`6LNZ_EL9_A101` is gone from the list: it now scores in all nine arms, and in
the four Smina arms at 0.628, 0.514, 0.895 and 1.627 A. The three V4A score
in RxDock (1.206, 0.594, 0.987 -- all hits) and in every Smina arm.

(Superseded 25 December: all eleven are now scored. Kept as the diagnosis.)
Of the eleven, **four are a regression this repair introduced**: V4A in
sp_na A101 and in sp, xp and xp_na A103 were scoreable before the references
were stripped. The strip was measured against RxDock and Smina poses, where
it resolved every mismatch; Glide's poses keep the crystal's compressed metal
contacts, so for Glide the stripped reference disagrees in the opposite
direction. The mismatch was relocated, not removed, and the paper must not
claim otherwise: 22 rows resolved, 4 created.

The root cause is structural and still open. A pose's metal bonds are
re-derived from its own coordinates at scoring time, while the reference's
are frozen as stored, so no single reference can match every pose of a
ligand whose donors sit near the 2.60 A threshold. Comparing on a fixed
topology instead of a geometry-derived one would settle it for all of them;
that is a change to the central metric and has not been made.

`5MVB_AUZ_A103` is the only instance where the original explanation stands.
Its ligand and reference have always agreed, so its two XP rows really are a
pose that distorted the coordination sphere.

## Other checks

- **Composition, all nine arms: 1764 reference/pose pairs, 0 mismatches**
  (25 December). Before the repair there were 46. The earlier figure, 1352
  pairs over seven arms, is superseded.
- **Fragmented inputs: 0 of 210.** Was 18.
- **Preparation unchanged:** 126 of 126 receptors (the same 3 known failures),
  210 of 210 ligands, 0 failures.
- **The NUCLEIC_ACID_MODE arms are a clean single-variable change:** all 210
  inputs identical to their plain counterparts apart from that one keyword.
