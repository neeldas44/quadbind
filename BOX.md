# Does matching the search box make the comparison fair? No.

QC.md called the search-volume difference "fault 3" and argued that part of
Smina's deficit was a harder question rather than a worse scoring function.
**That was wrong.** Testing it reversed it.

## What was done

Smina and Vinardo were re-run with Glide's box, read verbatim out of
`glide/grid/<id>.in` -- the same `GRID_CENTER` and the same `OUTERBOX`, passed
as `--center_x/y/z` and `--size_x/y/z`. Not a reimplementation of Glide's rule.
All 210 Glide outer boxes are cubic, so there is no orientation bias, and 79
tight poses were checked to lie inside that cube (furthest atom 0.029 A past a
face, none outside). Both arms cover exactly the same 204 instances as the
loose arms -- 200 after the benchmark exclusions -- so every comparison below
is paired.

An earlier attempt used `--autobox_ligand` plus half the inner box. It was
discarded unscored: an autobox is the reference ligand's own bounding box, so
it is anisotropic (median 1.47, max 2.40) along the crystal ligand's long
axis, and 52 of 210 ligands could not rotate inside it. That box encodes the
answer's orientation, which would have flattered Smina.

## The result

Recomputed on the clean nine-arm pass, 25 December. The conclusion is
unchanged; three of the four p values and one of the counts are not.

| arm | top-1 | best-of-10 |
|---|---:|---:|
| Vina, loose box | 11.5% | 29.5% |
| Vina, Glide's box | 9.0% | 27.5% |
| Vinardo, loose box | **14.0%** | 31.5% |
| Vinardo, Glide's box | **10.0%** | 30.5% |

Paired, on the 200 benchmark instances both settings answered:

| comparison | discordant | p | verdict |
|---|---:|---:|---|
| Vina top-1, loose -> tight | 7 : 2 | 0.180 | not distinguishable |
| **Vinardo top-1, loose -> tight** | **9 : 1** | **0.022** | **significantly worse** |
| Vina best-10 | 10 : 6 | 0.455 | not distinguishable |
| Vinardo best-10 | 11 : 9 | 0.824 | not distinguishable |

Giving Smina exactly Glide's box makes it no better, and makes Vinardo
**significantly worse** at top-1 -- nine hits lost against one gained. The
earlier draft of this table read 9 : 0 at p = 0.0039 and called it "nine hits
lost, none gained, which is a one-directional loss that chance does not
produce". On the clean pass one hit comes back, so it is not strictly
one-directional; the loss is still significant and still nine to one, and the
sentence is corrected rather than kept because it read better.

## Why: equal geometry is not an equal question

Glide generates conformers first and then places them, so only the finished
pose has to fit the box. Vina samples torsions inside the box, so it needs
room to explore on the way to a pose. The same cube is therefore a tighter
constraint on Vina's search than on Glide's.

The evidence is direct, and holds on the clean pass: **Vina returns fewer
poses in the tight box for 10 instances and more for 1; Vinardo fewer for 9 and
more for 4.** Several halve -- `1NZM_LG1_A32` 10 to 5, `5LS8_KSB_B101` 10 to 5,
`5LS8_KSB_C101` 5 to 2. The elongated ligands and the metal complexes are hit
hardest. A box that forbids poses outright cannot be seen in a centroid
distance, only in pose counts and hit flips.

## Site occupancy: the tail improves, the typical pose does not

Measured on all 204 paired instances, not the 57 of an interim read:

| arm | box | median | 90th | max | >15 A |
|---|---|---:|---:|---:|---:|
| Vina | loose | 3.1 | 13.6 | 19.4 | 10 |
| Vina | Glide's | 3.2 | 13.4 | 15.7 | **3** |
| Vinardo | loose | 3.0 | 13.4 | 21.4 | 11 |
| Vinardo | Glide's | 3.2 | 13.8 | 16.1 | **6** |

**Measured on the pre-clean-run poses and not recomputed since.** The clean
pass moved about 10% of Smina rows, so these distances are the right order and
the wrong decimal; the conclusion drawn from them is about the shape of the
tail, which a few tenths does not change.

The extreme tail is trimmed -- the worst pose comes in from 21.4 A to 16.1 A
and the count beyond 15 A falls -- but the **median does not improve at all**,
and 2 poses (Vina) and 4 (Vinardo) became distant that were not. An interim
check on a quarter of the set had shown 9 rescued and **0** broken, and that
was simply not representative; it is corrected here.

So the wandering poses were real but were not what was costing Smina its hits.
Fixing them gained less than the clipping lost.

## What this means for the paper

1. **The fairness objection dissolves, in reverse.** The loose box is the
   setting in which Smina and Vinardo do best, so reporting the loose numbers
   is generous to them, not harsh. No reviewer can argue the Vina family was
   handicapped by box choice -- the tighter, Glide-matched box is worse.
2. **There is no box setting at which this comparison is clean**, because the
   two families search differently. That is worth stating in the methods
   rather than hiding behind a claim of equivalence.
3. Both arms are kept and reported. The loose box is the standard protocol for
   cognate redocking and is Smina's best case; Glide's box is the geometric
   match and is Smina's worse case. Quoting either alone would be a choice,
   and the honest thing is to show both.
