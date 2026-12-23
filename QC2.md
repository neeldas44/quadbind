# Second QC pass: trying to break my own repair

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

**1102 RMSDs checked, 0 below their centroid distance.**

## Does the record agree with itself?

Two rows showed an RMSD of `2.00` beside a miss flag at a 2.00 A cut. Not a
scoring error: the test uses the full value and those were 2.0012-style, but
the file rounded to two decimals and so contradicted itself in print. Now
written to three decimals. **Disagreements: 0.**

## What is still unscoreable, and why

Five instances, all metal complexes, where the pose's coordination sphere is
distorted past 2.6 A so no graph match exists: `5MVB_AUZ_A103` (XP),
`6LNZ_EL9_A101`, `6XCL_V4A_A101`, `6XCL_V4A_A103`, `6XCL_V4A_B503`. They are
counted as misses, which is right -- a pose that does not reproduce the
coordination of a metal complex has not reproduced the structure -- but the
reason is chemical, not a 2 A threshold, and the paper should say so.

Down from 18 (RxDock), 14 (Smina, Vinardo) and 18 (XP) before the repair.

## Other checks

- **Composition, all seven arms: 1352 reference/pose pairs, 0 mismatches.**
  Before the repair there were 46.
- **Fragmented inputs: 0 of 210.** Was 18.
- **Preparation unchanged:** 126 of 126 receptors (the same 3 known failures),
  210 of 210 ligands, 0 failures.
- **The NUCLEIC_ACID_MODE arms are a clean single-variable change:** all 210
  inputs identical to their plain counterparts apart from that one keyword.
