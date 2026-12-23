# Exactly what was done to the structures, and what is not verified

Written because the parameters below were chosen without discussion. They are
defensible, every one is recorded here, and any of them can be changed and the
whole set rebuilt in about an hour — `prep_all.py` resumes, so only what you
change gets redone.

## The commands, verbatim

**Receptor and complex**, once per entry, on model 1 of the deposition with
`ions_placed/<id>.pdb` merged in:

    prepwizard <entry>_in.mae <entry>_cx.mae -noepik -noimpref -NOJOBID

**Ligand**, per instance, non-metal only:

    ligprep -imae <lig>_raw.mae -osd <lig>_lp.sdf \
            -epik -ph 7.4 -pht 0.0 -s 1 -g -bff 16 -WAIT -NOJOBID

Metal complexes skip LigPrep entirely and are written straight from the
prepared complex.

## Every choice, and who made it

| setting | value | whose decision |
|---|---|---|
| Epik pH | 7.4 ± 0.0 | **yours** — MAESTRO.md §4, agreed earlier |
| states per ligand | 1 (`-s 1`) | **yours** — §4, "one state per ligand" |
| chirality | respected from input (`-g`) | **yours** — §4, for the 2MCC/2MCO pair |
| metals bypass LigPrep | yes | **yours** — §4 |
| force field | `-bff 16` | mine |
| restrained minimisation | **off** (`-noimpref`) | mine |
| Epik on the complex | **off** (`-noepik`) | mine |
| waters | deleted (prepwizard default) | mine, by default rather than by choice |
| model used | model 1 only | mine |

The three worth arguing about:

- **`-noimpref`.** No minimisation. A pose benchmark compares docked coordinates
  to deposited ones, and relaxing the structure first moves the answer key.
  Verified: all references sit within 0.1 Å of their deposited position.
  The counter-argument is that an unminimised structure keeps deposition
  strain, which a scoring function may read as a clash.
- **Waters deleted.** This is prepwizard's default and I did not override it.
  Every receptor is dry, so water-mediated ligand contacts cannot be
  reproduced by any program. Common practice, but it is a modelling decision
  and belongs in the methods section.
- **Model 1 only.** Consistent with how the benchmark already scores NMR
  entries, and ensemble spread is measured separately.

## What is actually verified

- **210 of 210 ligands and 123 of 126 receptors pass `check_prep.py`**, which
  compares every prepared file against the deposited one: heavy-atom count,
  channel ions still present, no ligand left inside the receptor, hydrogens
  added, one state per ligand.
- **Every reference ligand sits on the deposited pose** within 0.1 Å, so
  `-noimpref` did what it claims.
- Spot checks against known chemistry: `6H5R` gold complex back at its full 21
  atoms with the metal; `6LNZ` platinum neutral; `6RNL` ruthenium +2; `1L1H`
  protonated to +2, which is what the run sheet predicted for it.
- Three receptors fail and are not yet fixed: `26JR` (lost its one channel
  ion), `6PNK` and `7QVQ` (5 heavy atoms missing each).

## What is NOT verified, and needs your eye

`ligand_charges.tsv` has one row per instance. The verdict column:

| verdict | n | meaning |
|---|---:|---|
| `match` | 75 | prepared charge equals the run sheet's stated charge |
| `epik_decided` | 51 | run sheet said `0?`; Epik chose. Probably right, unchecked |
| `differs` | 41 | run sheet gave a definite charge and preparation disagrees |
| `needs_review` | 34 | metal, run sheet says `CHECK` |
| `IMPLAUSIBLE` | 9 | **metal complexes with charges like +6, +11, +12** |

The nine implausible ones are the failure MAESTRO.md §1b predicted in advance:
the chemical component dictionary writes dative metal–nitrogen bonds as
charge-separated, so a Ru(II) polypyridyl that should be +2 is perceived with
six `[n+]` centres. Nothing automatic can fix this. The charge has to be set
from the compound name, by a chemist, which is what §4 said in the first place.

**So: the non-metal set is in good shape and the metal set is not.** Any result
from the 23 metal entries is provisional until those charges are set by hand.
The docking is running on everything regardless, because a wrong-charge run is
still worth having as the "what happens if you trust the defaults" arm — but it
must not be reported as the metal result.

Of the 41 `differs`, most look like Epik protonating an aliphatic amine the
depositor modelled neutral — `3TVB` daunomycin 0 → +1, for instance, which is
physically right at pH 7.4 and is exactly the `0?` situation §4 anticipated.
They still need reading once, as a list, not one at a time.
