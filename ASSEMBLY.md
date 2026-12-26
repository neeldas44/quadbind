# QuadBind — how the set was assembled

The dated working record of set assembly, from the first triage to the final
audit: what was tried, what it found, what was wrong and how it was corrected.
This was the project README until 26 December 2026, when `README.md` became the
front page; nothing has been removed from it. For the record of the docking and
scoring phase see `MASTERLOG.md`, and for the results `RESULTS.md`.

Sections are in date order and each is as it was written. Where a later section
corrects an earlier one, both are kept — the correction is the useful part.

*(The original header pointed at `../NAR_leads_non_G4.md`, a journal-choice note
that was never part of this repository and is not needed to read what follows.)*

## Re-run

```
python triage.py        # needs network; ~1 min; writes triage.tsv
```

Stdlib only. Self-tests run first and abort on failure.

## What it does

Queries RCSB for entries matching full-text "quadruplex" **and** containing DNA **and**
at least one non-polymer component (320 hits), then pulls title, method, resolution,
sequences, chain counts and ligand identities, and pre-classifies each entry.

A ligand counts as drug-like at MW ≥ 250 Da excluding a named additive list (glycerol,
PEGs, MPD, sulfate, spermine, buffers — see `ADDITIVES`). Molecular weight alone is not
enough: spermine and PEGs pass it.

## Result (17 Dec 2026)

| verdict | n | meaning |
|---|---:|---|
| `include_candidate` | 85 | intramolecular G4 pattern, drug-like ligand, no protein |
| `review_multimolecular` | 39 | ≥4 G-tracts across chains — bi/tetramolecular G4 |
| `review_possible_symmetry` | 7 | few G-tracts deposited; quadruplex likely completed by symmetry |
| `review_has_protein` | 33 | G4 + protein + ligand — a distinct class, decide in/out explicitly |
| `exclude_no_g_tracts` | 20 | no G-run anywhere: duplex-intercalator false positives |
| `exclude_no_druglike_ligand` | 136 | ions/additives only |

**164 entries carry forward, 89 unique ligand chemotypes.** For scale: PDBbind core = 285,
Astex Diverse = 85.

The 136 ligand-free entries are not waste — they are apo G4 structures, useful later as
cross-docking receptors.

## The one non-obvious thing

G-tract counting from deposited chains **undercounts** quadruplexes completed by
crystallographic symmetry. 3TVB deposits `GGGG x2` and 3CCO `TAGGGTTAGGGT x1`; both are
real G4–ligand complexes but score only 2 tracts. An earlier threshold of ≥4 tracts
silently dropped them. The rule now excludes an entry only when it has *no* G-tract at
all, and routes everything else to review — losing a real complex costs more than
eyeballing a few extras. The self-tests pin this behaviour (`3TVB-style`, `3CCO-style`,
`1K2L-style duplex`).

## Affinity matching (17 Dec 2026)

**G4LDB 3.0 is not usable.** `g4ldb.com` returns HTTP 200 for every path, including its
JavaScript bundles, which are served as `Content-Type: text/html`. The Vue app therefore
cannot boot (`Uncaught SyntaxError: Unexpected token '<'`) and the site has no working
search, download or API. A 200 status alone proves nothing here — this was checked
earlier and wrongly recorded as "live".

Fallback used: **ChEMBL**, which has eight `NUCLEIC-ACID` G-quadruplex targets
(`CHEMBL3832742` "Quadruplex DNA" alone holds 3,760 activities). `affinity_match.py`
pulls them, resolves InChIKeys on both sides, and matches on the **InChIKey skeleton**
(first block) so that stereochemistry, protonation and salt form don't block a match.

Searching by target alone was not enough: most G4 assays are filed under generic targets
such as `CHEMBL345` ("Nucleic Acid"), so the script also pulls every assay whose
*description* mentions a quadruplex (2,366 after a literal re-check of the fuzzy server
search). That widening nearly doubled the data — 4,297 → **8,377 activities** — and lifted
coverage from 14 to 21 chemotypes.

Result: **8,377 activities over 1,868 molecules**.

### Correction: skeleton matching was too loose (17 Dec 2026)

Spot-checking the 21 matches found a real false positive. Doxorubicin (`DM2`) and
4'-epidoxorubicin (`DM6`) are epimers: same InChIKey skeleton, different stereo block.
Both PDB ligands therefore matched **both** ChEMBL records and were each given the same
57 pooled activities, half of them the wrong drug. `affinity_match.py` now matches on the
first *two* InChIKey blocks and only falls back to the skeleton when nothing matches with
stereochemistry; a `match_level` column records which was used. After the fix DM2 →
doxorubicin (1 activity) and DM6 → epirubicin (56), and **all 21 match at `stereo` level,
so no chemotype now rests on a skeleton-only match.**

### Non-cognate ligands removed

Passing the MW filter is not the same as binding the quadruplex. Eleven components were
heavy enough to survive it but are helicase cofactors (`ADP`, `ATP`, `AGS`, `SF4`), the
thrombin active-site inhibitor PPACK (`0G6`, in 15 entries), free mononucleotides
(`DGP`, `DCM`, `PCG`, `4BW`), `IHP`, or a long PEG (`P5R`). They are now excluded, and an
entry whose only ligands were non-cognate leaves the affinity set (it stays in the triage
table for pose work).

| | before | after |
|---|---:|---:|
| entries in affinity set | 164 | **126** |
| unique chemotypes | 89 | **78** |
| chemotypes with ChEMBL data | 21 | **21** |
| entries thereby covered | 46 | **46** |

Assay types across those 46 entries: Delta Tm 13, "Activity" 13, deltaTm 5, Kd 5, Ka 5,
Tm 3, Kb 3. **The largest internally comparable subset is ~18 entries of ΔTm** — still too
thin for scoring power.

### What this means for the paper

- **Pose prediction: fully supported.** All 164 triaged entries, no affinity needed.
- **Scoring power: not supported by ChEMBL alone.** Manual extraction stays on the
  critical path.

## Extraction worklist (`citations.py`)

| | |
|---|---:|
| unique primary papers | 88 |
| papers needing manual extraction | **52** |
| chemotypes still unmeasured | 57 / 78 |
| entries with no primary citation | 15 |

Dropping the non-cognate ligands removed 24 papers from the reading pile before a single
one was opened — the thrombin-aptamer and helicase papers were being queued only because
PPACK and ADP looked like ligands.

## Reading the papers (`fulltext.py`, `scan.py`, `affinities.tsv`)

`fulltext.py` resolves every worklist PMID through NCBI's ID converter and caches the PMC
full text under `fulltext/`. Europe PMC would be the better source but is returning 503.

**Only 19 of the 52 papers are readable without a subscription.** The other 33 need
institutional access — that is the hard limit on how much of this can be done from here.

`scan.py <pmid>` prints the measurement-bearing sentences; `scan.py --tables <pmid>` dumps
whole tables with their captions, which is where most values actually live (a table cell
carries no unit of its own, so a keyword scan over sentences misses them).

`affinities.tsv` is the extraction table. Columns record **assay, value, unit, error,
cation, buffer, pH and temperature separately**, because pooling across conditions is what
would quietly destroy the scoring analysis. **26 value rows over 17 PDB entries.**

### What the first pass found

- **Two buffers in one paper.** PMID 36508994 reports ΔTm in 100 mM KCl and Ka in 5 mM
  KCl + 95 mM LiCl. Same ligand, same structures, incomparable conditions.
- **Methods disagree.** NMM–T1 (6PNK) gives Ka = 30 ± 20 μM⁻¹ by UV-vis and 50 ± 20 by
  fluorescence. These are not independent measurements and must not be averaged.
- **Crystallisation buffer ≠ assay buffer.** PMID 33206666 measures in 5 mM KCl but grows
  crystals in 20 mM KCl.
- **A wrong primary citation — found and fixed.** PDB gave PMID 36430540 (a berberine
  paper) as the primary citation for `7QVQ`, whose ligand `I6K` is a gold(III)–triazine
  complex. The real source is **PMID 35561865**, *Int J Biol Macromol* 211:506–513 (2022),
  "Computationally enhanced X-ray diffraction analysis of a gold(III) complex interacting
  with the human telomeric DNA G-quadruplex". Its abstract names this exact sequence
  (Tel24 = TAG3(T2AG3)3T) and this exact ligand (TPymT-α), and all four of 7QVQ's
  depositors — Bazzicalupi, Ryde, Bergmann, Gratteri — are authors. `citations.py` carries
  the override in `CITATION_FIX`.
- **An entry that is not a G-quadruplex.** `6SX3` (PMID 31750579) is an **AGCGA**-quadruplex;
  the paper states it is distinct from a G-quadruplex. Exclude, or keep as a negative control.
- **Values hidden in the SI — now recovered.** All five are extracted. The CX-5461 range
  split into CX-5461 3.37/6.02 °C and MTR-106 5.17/7.84 °C at 1 and 2 eq; BMVC against
  MycG4 is 35.9 ± 1.85 nM with five more sequences alongside it; BTO-28 is 6.847 ± 0.6583 nM
  at the 5′-MYC site; S-3,2 gives ΔT½ = 8.0 °C on Tel23; Phen-DC3 and 360A give 13.5 ± 1.9
  and 8.6 ± 1.7 °C on the PIM1 QDH.
- **Stoichiometry mismatch.** `9L4E` is deposited as the **2:1** BTO-28–MYC complex, but
  its KD comes from a **single-site** fit. The number and the structure describe different
  species.
- **ΔTm falls as ligand excess rises.** For `9GVV` (360A on PIM1 SO7) the values are
  8.6 °C at 1:1, 11.8 at 1:2 and 6.5 at 1:3. The molar ratio has to be recorded with every
  ΔTm or the benchmark will mix non-comparable numbers.
- **Functional ≠ binding.** Telomerase TRAP IC50 (PMID 30158518: 1.22 ± 0.10 μM) and cell
  viability IC50 (PMID 40966493: 273 nM; PMID 39077944: 17.33 μM) are not affinities and
  are kept out of the binding table.
- **Stereochemistry unresolved.** PMID 24088028 reports Kb(HTS) = 1.16 × 10⁷ M⁻¹ for ΛΛ-2
  and 2.95 × 10⁵ M⁻¹ for ΔΔ-2 — a 40-fold difference — but neither the paper body nor the
  PDB titles say which of `2MCC`/`2MCO` is which diastereomer. Not extractable until that
  is settled. Its NMR structures are also in 50 mM NaCl while the Kb is in 200 mM KCl.

## Supplementary files (`si.py`, `si_read.py`)

The five papers that report their binding constants only in supplementary tables
**cannot be fetched by script.** NCBI now gates `/articles/instance/.../bin/...`
behind a JavaScript proof-of-work challenge (`cloudpmc-viewer-pow`), OUP sits behind
a Cloudflare bot check that returns 403, and Europe PMC — the one clean programmatic
route, which has a `supplementaryFiles` endpoint — is down (503/500 all day).

The built-in browser does load the PMC PDF, but it renders in an embedded viewer frame
that will not accept scrolling or clicks, so the pages cannot be read that way either.

`si/SI_URLS.txt` lists the five direct links. All five were saved by hand on 21 Dec 2026 and
**all five yielded their values.** `si_read.py` prints the measurement-bearing lines
(`pdftotext`, unpacking the one `.zip`).

Two of the five keep their numbers inside bitmap figures, which `pdftotext` cannot see and
which no renderer on this machine could open — there is no `pdftoppm`, so the Read tool's
PDF support is unavailable too. `pdfimg.py` solves that with the standard library alone:
it finds the page's image XObjects, inflates them and writes a PNG. That is how the BMVC
and BTO-28 tables were read.

One warning about layout. `pdftotext -layout` mangled Table S2 of PMID 42406628 — it
pushed the fourth column down by one row, which would have assigned every MTR-106 value
to the wrong sequence. `pdftotext -raw` returns the rows intact. The error was caught
because the body quotes "ΔTm = 6.02–7.84 °C for MYT1L" and "∼14.5 °C for QDH1", and only
the raw ordering reproduces both. **Cross-check any table read with `-layout` against a
number quoted in the body.**

| PMID | file | what is in it |
|---|---|---|
| 42406628 | `gkag667_supplemental_file.pdf` | Table S2: per-ligand ΔTm for CX-5461 and MTR-106 |
| 40966493 | `gkaf888_supplemental_file.pdf` | Fig S5: K_D of BTO-28, and the buffer |
| 31740959 | `gkz1015_supplemental_file.pdf` | Fig S1: K_d of BMVC against several G4s |
| 38905127 | `IENZ_A_2366236_SM1097.pdf` | Table S2: GQ stabilisation for compound S-3,2 |
| 40966494 | `gkaf894_supplemental_files.zip` | binding data for PQ3 and LWQ with PIM1 |

## Structural check against ONQUADRO (`review_check.py`, 21 Dec 2026)

The sequence heuristic has been replaced by a structural one. [ONQUADRO](https://onquadro.cs.put.poznan.pl/)
annotates tetrads in the **biological assembly**, so it answers both open questions at
once: whether tetrads really form, and whether a quadruplex is completed by
crystallographic symmetry. Its API is undocumented; `/api/Quadruplex/GetStructures?query=null`
returns the whole list (1,365 PDB entries), which is what the site's own Structures page calls.

| triage verdict | ONQUADRO says quadruplex | says no |
|---|---:|---:|
| `include_candidate` | **85** | 0 |
| `review_multimolecular` | 38 (+1 by hand) | 0 |
| `review_possible_symmetry` | **7** | 0 |
| `review_has_protein` | 23 | **10** |
| `exclude_no_g_tracts` | 0 | **20** |

**The heuristic holds up.** Not one `include_candidate` is a false positive, not one
`exclude_no_g_tracts` is a false negative, and all 7 `review_possible_symmetry` entries are
real — the 3TVB/3CCO argument for routing low-tract entries to review rather than excluding
them was correct.

Eleven entries needed reading by hand. Ten are genuinely not quadruplexes and are now out:
helicases on ordinary duplex or fork DNA (`4O3M`, `9EJA`, `9EJB`, `9I16`, `9HZG`), Pif1 on
unfolded G-rich ssDNA (`5O6B`, `5O6E`), CMG stalled at a G4 that is not resolved as tetrads
(`9E2Y`), thrombin with the HD22 aptamer (`4I7Y`), and `5DAC` — Rad50 with a
**poly(G):poly(C) duplex**, which has G-tracts in abundance and no tetrad at all, the one
case where the sequence rule was genuinely fooled. The eleventh, `6KXZ`, is a parallel
tetramolecular G4 (`TTAGGGT` ×4 with epirubicin) that ONQUADRO simply does not list; it stays.

### The protein question answers itself

All 33 protein-containing entries leave the ligand benchmark. Ten are not quadruplexes, and
**all 23 that are have only cofactors bound** — ADP, ATP, AGS, SF4, PPACK. Not one has a
small molecule on the quadruplex. There was never anything in them to score.

### The set is unchanged, and that is the result

| | |
|---|---:|
| confirmed quadruplexes with a drug-like ligand | **154** |
| of those, with a cognate (non-cofactor) ligand | **126** |
| unique cognate chemotypes | **78** |

126 / 78 is exactly what the non-cognate filter gave before this check. Two independent
filters — one chemical, one structural — select the same set. `affinity_match.py` now reads
`triage_checked.tsv` when it exists, so the pipeline runs on the validated set.

## Citation audit (21 Dec 2026)

Fixing `7QVQ` raised the obvious question: how many more are wrong? Two checks were run
over all 154 confirmed entries.

**Depositors vs citation authors.** Zero entries have no author in common with their
primary citation. This is a weak test and it would *not* have caught `7QVQ` — Bazzicalupi
and Gratteri are authors of both the berberine paper and the gold paper, which is exactly
why the wrong citation was plausible in the first place. It only rules out wholesale
mis-assignment.

**Chemotype coherence within a paper.** Fifteen papers cover more than one chemotype. Each
was read by eye against its title: seven acridines under "Ligand Recognition of
G-Quadruplex Loops", three GFP-chromophore analogues under "DNA mimic of GFP", Λ/Δ pairs
under "Enantiospecific Recognition", and so on. All fifteen are coherent. The two that
look odd at first glance are not: PMID 32025680 pairs colchicine with berberine, and
PMID 36224201 pairs berberine with coptisine — both are selectivity comparisons on one
sequence, with the two ligands in sibling entries.

So `7QVQ` appears to be the only mis-citation in the set, but the audit cannot prove it:
the failure mode is a same-group sibling paper, and no cheap signal distinguishes that
from a correct citation. Treat it as "none found", not "none present".

### Two caveats on 7QVQ itself

- **It has no unique reference pose.** The gold complex is modelled over **four equally
  occupied positions**; the paper's whole point is "unravelling non-unique ligand
  positioning". It should be excluded from RMSD scoring, or scored against all four.
- **Its ΔTm is negative.** The paper reports "a slight destabilisation of the quadruplex
  upon adduct formation" — a ligand that binds and destabilises. Valuable for a scoring
  benchmark, which is usually trained on stabilisers only, but the number is in the paper
  and *Int J Biol Macromol* is paywalled and not in PMC. Add it to the 26.

## Ligand contacts from the coordinates (`contacts.py`, 21 Dec 2026)

The non-cognate list was curated by component name — the last `shortcut:` in the code.
It is now checked against the structures. RCSB precomputes each non-polymer instance's
closest interactions (`rcsb_target_neighbors`), so the partner residue of every ligand
can be read off without downloading a single coordinate file.

**The first attempt was wrong and the check caught it.** `rcsb_target_neighbors` is not a
full atom-pair list within a cutoff; it is a short list of closest interactions, and most
of its records are hydrogen bonds written *between hydrogen atoms*. Filtering hydrogens
out — which looked obviously right, since deposited H positions give 1.6 Å contacts —
emptied the list for almost every NMR entry and produced 86 phantom "no contact" verdicts.
What the field gives reliably is the **identity** of each partner, so the verdict now reads
`target_comp_id` and keeps distances only as supporting detail.

| | instances |
|---|---:|
| ligand instances examined | 726 |
| contacting a nucleotide | 580 |
| contacting protein only | 139 |
| no interaction data | 7 |

### The cofactor calls are confirmed exactly

Every component excluded as a protein cofactor is confirmed by the coordinates, with no
exception: **PPACK 16/16, ADP 16/16, ATP 14/14, AGS 1/1, SF4 1/1** — 48 instances, all
`binds_protein_only`.

### And the stated reason for five of them was wrong

`DGP`, `DCM`, `PCG`, `4BW` and `P5R` **do** contact the nucleic acid. They are rightly
excluded — they are free mononucleotides and a polyethylene glycol, not ligands — but on
chemical grounds, not because they bind somewhere else. The README said otherwise; this
corrects it.

### The benchmark set is clean

Of 264 kept drug-like ligand instances, 212 contact a nucleotide, 48 are the cofactors
already removed, and 4 lack data (`3CCO`, `3TVB` — the symmetry-completed pair, whose
contacts lie outside the asymmetric unit). **Not one kept ligand turned out to sit on
protein or in a packing site instead of the quadruplex**, and all **126** affinity-set
entries have a cognate ligand in contact with the DNA.

## Which structures can serve as a reference pose (`ligand_quality.py`, 21 Dec 2026)

`7QVQ` raised the question — its gold complex is modelled over four positions, so there is
no single pose to score against. Rather than special-case one entry, every ligand was
screened on the three things that break the one-true-pose assumption. RCSB's validation
scores carry all of them, so again nothing had to be downloaded.

**A second false-clean-bill bug, caught the same way as the first.** NMR entries return a
validation-score object with every field empty. The first run read that as a pass and
reported 130 of 154 entries as clean single poses. It was claiming a density check that
can never have happened for an NMR structure — 124 of the 264 ligand instances. Fixed; the
honest count is 61.

| tier | entries (of 154) | in the affinity set (of 126) | what it means |
|---|---:|---:|---|
| **A** single pose | 61 | 41 | occupancy 1, no alternates, RSCC ≥ 0.80 |
| **B** multiple positions | 11 | 11 | alternate locations or partial occupancy |
| **C** weak density | 11 | 11 | RSCC < 0.80: the reference itself is uncertain |
| **D** no density data | 71 | 63 | solution NMR — nothing to validate against |

### What this means for the project

**Nearly half the structures are NMR.** That is not a flaw in the set, it is what the
G-quadruplex ligand literature is: these complexes are hard to crystallise. But it means a
pose benchmark built here cannot quietly assume a crystallographic reference. Tier D is
scored against model 1 by convention, with the ensemble spread reported beside it — a 2 Å
success threshold is meaningless if the reference models disagree by 3 Å among themselves.

### The 7QVQ decision

**Keep it, score it as tier B, exclude it from the headline single-pose statistics.**

Its four I6K positions are each at exactly 0.25 occupancy, with RSCC 0.81–0.90 — well
resolved individually, genuinely ambiguous collectively. A prediction is counted correct if
it reproduces **any** of the four, and tier B results are reported separately throughout.

Dropping it would have been easier and worse. Entries like this one are where docking
actually fails, and a benchmark that quietly removes them measures how well the method does
on the problems it was never going to get wrong. The same argument keeps tier C.

The screen also caught `6PNK` independently: MMP in chain B at 0.5 occupancy in two
orientations — exactly what that paper's own table footnote says. A check that reproduces a
known annotation it was never told about is a check worth trusting.

## The ruthenium diastereomers, settled (`chirality.py`, 21 Dec 2026)

`2MCC` and `2MCO` hold the two diastereomers of the same dinuclear ruthenium complex and
carry **identical deposition titles**. Their affinities differ 40-fold, so the assignment had
to be right or the entries had to go.

Two independent lines of evidence agree.

**The geometry.** The six donor atoms of a tris-chelate form two opposite triangular faces,
and the twist between them is the handedness. The sign convention was not assumed — it was
calibrated on two PDB components whose names state their chirality, `KSB`
(*lambda*-[Ru(tap2-dppz-CN)]2+) and `QHL` (the *delta* isomer):

| component | twist | |
|---|---:|---|
| KSB — labelled lambda | −53.9° | calibration |
| QHL — labelled delta | +54.2° | calibration |
| **2FJ** | −47.8°, −48.0° | **ΛΛ** |
| **RUL** | +52.0°, +51.5° | **ΔΔ** |

Both metal centres of each complex agree in sign, which is the homochiral ΛΛ/ΔΔ pair the
paper describes and not a Λ∆ meso form — an internal check that had to pass and did.

**The name.** `2FJ`'s IUPAC name ends `...diruthenium(4+) L enantiomer`. The label was there
all along, 180 characters into the string, past where any earlier listing had truncated it.
`RUL` has no such suffix.

| entry | ligand | isomer | Kb (HTS) |
|---|---|---|---:|
| `2MCO` | 2FJ | **ΛΛ-2** | 1.16 × 10⁷ M⁻¹ |
| `2MCC` | RUL | **ΔΔ-2** | 2.95 × 10⁵ M⁻¹ |

Both rows are now in `affinities.tsv` (28 rows, 19 entries). At 39-fold this is the largest
stereochemical effect in the set and the sharpest test in it: the two ligands are
constitutionally identical, so any scoring function that returns the same number for both
has failed in a way no pose-RMSD statistic would show. Caveat recorded in the table — the
NMR structures were solved in 50 mM NaCl, the binding constants measured in 200 mM KCl.

## The paywalled papers, read (22 Dec 2026)

All 27 were downloaded to `paywall/`. `paywall_map.py` matched them by the DOI printed on
page 1 rather than by filename — Angewandte serves the same article under both an `anie`
and an `ange` DOI, so those are merged before matching. 26 of the 27 matched; one file was
a duplicate; **PMID 23909929** (`10.1021/ja405843r`, ligand `L2H`, entry `2MB3`) is still
missing.

### What came out

`affinities.tsv` has grown from 28 rows over 19 entries to **56 rows over 41 entries**.
`normalise.py` puts every constant on one scale (`affinities_norm.tsv`): **21 entries now
carry a comparable association constant, 23 a melting shift, 9 both.**

### And what did not

**11 of the 26 papers report no binding measurement at all.** They are recorded in
`no_affinity.tsv` with what each does report, because for a benchmark "measured and
absent" is itself a fact — these entries are pose-only, not pending.

The worst case is the one I had ranked first. **PMID 19173611**, the *Biochemistry* paper
carrying seven chemotypes — the whole NC-series acridine set — is pure crystallography:
Table 1 is data collection, Table 2 is intermolecular distances, and the single `Ka` in the
text is a citation to someone else's work. Ranking the reading queue by how many chemotypes
a paper covers assumed every paper measures something. Seven of the 36 chemotypes I was
chasing do not exist as numbers anywhere in their own source.

### The heterogeneity problem is now much worse than it looked

| | before | after |
|---|---:|---:|
| distinct ionic conditions | 7 | **22** |
| affinity range | — | 585 M⁻¹ to 1.46 × 10⁸ M⁻¹ |
| melting-shift range | — | −2.0 °C to +30.8 °C |

Seven rows carry no cation information at all: the papers defer the FRET protocol to a
reference ("see ref 13", "protocols previously described by us") and never restate it.

**The single most useful number in the table is a spread, not a value.** N-methyl
mesoporphyrin IX appears nine times across five structures, and spans **1,667-fold** —
3 × 10⁴ to 5 × 10⁷ M⁻¹. Seven of those nine were measured in the *same* buffer, so this is
sequence and topology, not salt. A scoring function that cannot reproduce a three-order
spread for one unchanged ligand has failed, and no pose-RMSD statistic would reveal it.

### Specific traps found while reading

- **`7QVQ` melts in ammonium acetate.** The ΔTm of −2 °C was measured in 0.1 M ammonium
  acetate with **no potassium at all**, while the crystal grew in 20 mM potassium cacodylate
  + 50 mM KCl. The largest buffer mismatch in the set, in the one entry that reports
  destabilisation.
- **Three ligands bind without stabilising.** `6H5R` (gold dicarbene, ΔTm ≈ 0 up to 5:1),
  `6JWE` (colchicine, ΔTm ≈ 0 up to 1:4) and `7QVQ` (−2 °C) are all crystallographically or
  spectroscopically bound with no favourable thermal effect. Any benchmark that treats ΔTm
  as a proxy for affinity breaks on these three.
- **Colchicine binds at 1.71 mM** — 585 M⁻¹, five orders weaker than the next weakest
  ligand. It is in the set because it has a structure, not because it is a binder.
- **Two entries are covalent.** `8GP7` (trioxacarcin A, alkylating G4) and `8IJC`
  (platinum to guanine N7) must leave any non-covalent docking comparison. `8GP7`'s ΔTm is
  also measured on a 2-fluoro-guanine variant, not the wild-type sequence.
- **Assay sequence ≠ deposited sequence, repeatedly.** `2JWQ`'s ΔT½ is on F21T while the
  structure is tetramolecular d(TTAGGGT)₄; `3QSC`/`3QSF` are assayed on the 22-mer HTelo
  while the crystals are a bimolecular 12-mer; `3NYP`/`3NZ7` are the worst — the paper
  states outright that no affinity data exist for the crystallised *Oxytricha* quadruplex
  and never names the DNA it used for FRET.
- **Six entries have only a range**, because the paper quotes a span across several
  sequences and puts the per-sequence numbers in a supplementary table. A range is carried
  through as text and kept out of the numeric column: averaging it would invent precision.

## Chasing the supplementary files (22 Dec 2026)

Six entries hold only a range and three rows hold no buffer, because the per-sequence
numbers sit in supplementary tables. **None could be fetched.** Every route answers a
scripted request with a Cloudflare bot check: Wiley, ACS, RSC and Elsevier, and the
Florence institutional repository that holds the one open accepted manuscript. Wiley's
check does not clear in the in-app browser either. Defeating a bot check is out of bounds,
so this stops here rather than continuing by another route.

Ruled out first, so the ask is as small as it can be:

| route | result |
|---|---|
| SI bundled inside the 27 article PDFs | not present in any |
| Europe PMC `supplementaryFiles` | 404 for all — these papers are not in PMC |
| ChEMBL, for all 15 ligands involved | **zero activities**, no InChIKey match at all |
| OpenAlex, for an open copy | one hit, itself bot-gated |

`si_ingest.py` is waiting for them: drop anything into `paywall/si/` under any filename and
it identifies each file by the DOI printed inside, then prints the region around the table
that file was asked for, with a note of which requests are still outstanding. Tested on
article PDFs renamed to `mmc1.pdf` and `unknown.pdf`, which it identified correctly.

`si_request.md` lists the ten files with, for each, the exact table or figure and the exact
number needed. Supporting Information is usually free even when the article is not, so most
should open in a signed-in browser without a subscription.

The one that matters beyond its own row is **PMID 21221451**. The paper states that no
affinity data exist for the crystallised *Oxytricha* quadruplex and never names the DNA it
actually measured, so until the ESI settles that, the ΔTm values for `3NYP` and `3NZ7` may
belong to a different structure and cannot be used at all. Every other gap narrows a value;
this one decides whether two values exist.

## The supplementary files, read (22 Dec 2026)

All ten arrived, plus PMID 23909929 and its SI. `affinities.tsv` is now **57 rows over 42
entries**, of which **53 carry a number on a comparable scale** — 25 association constants
and 28 melting shifts — leaving only 4 text-only rows, down from 7.

**My matching assumption was wrong and the real files proved it.** `si_ingest.py` identified
each file by the DOI printed inside, which is how `paywall_map.py` handles the articles. But
supplementary documents almost never reprint the article's DOI: ten of the eleven contained
none at all, and the eleventh offered a *cited* reference, which the tool duly believed. The
publisher's own filename is the reliable identifier for SI, so matching is now filename-first
with the DOI as fallback, over three filename shapes that all turned up in practice — the DOI
suffix (`anie202106256-sup-0001`), the PMID (`35561865.docx`), and a truncated numeric tail
(`f600286_s.pdf` for `cmdc.200600286`).

### What the files settled

| entry | was | now | from |
|---|---|---|---|
| `7EL7` | 11.2–12.6 °C | **12.6 ± 0.4 °C** | Table S1 |
| `8IJC` | 10.6–16.2 °C | **2.0 ± 0.1 °C** at 1:1 | Table S1 |
| `6LNZ` | 1.0–10.3 °C | **9.3 ± 0.2 °C** | Table S10 |
| `7QVQ` | "around −2 °C" | **−2.0 ± 0.9 °C** | Table S3 |
| `6XCL` | *no value at all* | **log β = 8.3 ± 0.4** (2 × 10⁸ M⁻¹) | Table S2 |

### A wrong ligand, caught

`8IJC` was recorded as **L1-cispt**. It is **L1-transpt** — Figure 2 of the paper names the
deposition explicitly, and the SI's structural statistics are for the trans complex. The two
isomers differ by 5.6 °C in the same assay, so the error would have been invisible in range
form and wrong by half once resolved. `check.py` now verifies every value against the
ligands its entry actually contains, which is the check that would have caught it.

### `-layout` shifted a table again

Table S1 of PMID 34288320 came back from `pdftotext -layout` with every row label displaced
one row up, which would have given MYT1L the G4-ds-1 value — 11.2 instead of 12.6. This is
the **second** time that has happened. `-raw` read it correctly, and three numbers quoted in
the body agree with `-raw`. The rule holds: read tables with `-raw`, and confirm against a
number the body quotes.

### What the files did not settle

- **`3NYP` and `3NZ7` are now worse, not better.** The ESI was obtained and contains **no
  FRET section at all** — only crystallisation. So between paper and ESI the DNA behind those
  two ΔTm values is never named, and the paper states no affinity data exist for the
  crystallised *Oxytricha* quadruplex. The numbers are real and what they describe is
  unrecoverable. Both rows are flagged **DO NOT POOL**.
- **`6KFI` / `6KFJ`**: buffers recovered (60 mM potassium cacodylate for FRET, 100 mM K⁺ for
  titration), values not. Figures S29 and S30 are vector charts with no text labels and no
  backing table; `pdfimg.py` found no bitmap to read because there is none.
- **`5LIG`**: the SI has no fitted constants, so DAOTA-M2 keeps its one row whose error is
  four times its value.
- **`2MB3`**: article and SI both obtained; neither reports a constant or a melting value.
  Ligand `L2H` moves to `no_affinity.tsv`, which now holds 15 ligands.
- **Two FRET buffers stay unknown** (`2JWQ`, `3QSC`/`3QSF`) — both papers defer to method
  references that the SI does not restate.

### A bonus from Table S3

Free Tel24 melts at **39.6 °C** in 0.1 M ammonium acetate. In potassium phosphate, Tel23
melts at **58.7 °C**. A 19 °C gap in the free DNA shows just how far `7QVQ`'s assay condition
sits from everything else in the table — and the metal-free TPymT-α ligand gives +0.7 °C,
so the destabilisation genuinely needs the gold.

## The audit (`check.py`)

Ten checks over the whole project, each one there because something went wrong at least once:
every value belongs to a structurally confirmed entry; every value is attributed to a ligand
that entry actually contains; every source is the entry's own citation; nothing is in both
`affinities.tsv` and `no_affinity.tsv`; units are ones `normalise.py` can read; no row lacks a
source or a locator inside the paper; no measurement is entered twice; confidence is a
controlled vocabulary; nothing claims high confidence while its own note warns otherwise; no
field hides a tab or newline that would shift a column.

First run found three: `6XCL` left in the no-value register after gaining one, and two logK
rows whose unit the checker did not know. All fixed. **All ten now pass**, alongside 16
module self-tests.

| | |
|---|---:|
| affinity range | 585 M⁻¹ to 2 × 10⁸ M⁻¹ — **342,000-fold** |
| melting range | −2.0 °C to +30.8 °C |
| distinct ionic conditions | 22 |
| rows high / medium / low confidence | 36 / 11 / 10 |
| entries with a value | 42 of 126 |

## How much does the reference pose itself move? (`ensemble_rmsd.py`, 22 Dec 2026)

A docking prediction is called correct at 2 Å from the deposited pose. For a solution
structure that number is borrowed rather than derived: the deposition is 10 or 20 models, and
if the ligand already swings 3 Å between them then no prediction can be judged to 2 Å and the
threshold is measuring the ensemble instead of the docking. **96 ligand instances across 63
ensembles**, each one superposed model-to-model and the ligand's own displacement read off.

Measured in two frames — the whole quadruplex, which is what a naive run does, and the
binding site alone, which is the frame a docking program is actually scored in.

| | site frame | whole G4 |
|---|---:|---:|
| median ligand spread | **0.60 Å** | 0.71 Å |
| 75th percentile | 1.15 Å | 1.17 Å |
| 90th percentile | 2.13 Å | 1.94 Å |
| 95th percentile | 3.03 Å | 3.20 Å |
| worst | 5.27 Å | 5.75 Å |
| pocket / receptor control | 0.87 Å | 1.14 Å |

**The 2 Å convention survives, for most entries.** Half the references are defined to better
than 0.6 Å, and the frame barely matters — which is itself the useful result, because it means
the conclusion is not an artefact of how the structures were aligned.

**But 11.5 % of reference poses are looser than 2 Å before any docking happens**, spread over
**8 entries**: `2MCC`, `2MGN`, `5MVB`, `6K3Y`, `6KN4`, `6KXZ`, `7CPS`, `7CSK`. For these a 2 Å
criterion is not a measurement of a docking program. They stay in the benchmark and are scored
against an entry-specific threshold — the ensemble's own spread — with the headline figure
quoted over the 2 Å-resolvable set.

### The ligand is usually the best-defined part

In **70 of 96 cases the ligand moves less than the quadruplex around it**. That is the
opposite of the intuition that a small molecule rattles in its site, and it has a plain cause:
the NOEs were collected to place the ligand, while the flexible overhangs and loops that drag
the global superposition were never the point. It also means a loose-looking reference is more
often a loose *structure* than a loose *pose* — which is exactly what the pocket control
column separates.

### One chemotype accounts for half the ambiguity

Five of the ten worst instances are **anthracyclines** — `DM6` and `DM2`, the
daunomycin/doxorubicin family — and every one of them sits in a **rigid** pocket (0.95–1.69 Å).
`7CPS` is the extreme: the ligand moves **5.27 Å** while its binding site holds to 0.98 Å. That
is a genuinely ambiguous ligand placement, not a floppy structure, and it is a property of the
chemotype rather than of any one deposition. Docking will be scored against those entries
knowing that in advance.

`2MCC` is the one ambiguous entry that also carries an affinity value — the ΔΔ-ruthenium
complex whose handedness `chirality.py` settled. Its 3.48 Å spread over only 5 models is a
caution on both numbers.

### Two errors this turned up

- **Tier D is not "solution NMR".** It is *no validation data*, which is a different set: of
  its 71 entries, **66 are NMR, 4 are cryo-EM and 1 is X-ray**. The X-ray entry (`7PNL`) has no
  density score at all, which is missing data rather than a statement about the method. The
  earlier "71 NMR ensembles" figure was wrong twice over — 63 entries actually have an
  ensemble to measure, the rest being single-model depositions and single-structure methods.
- **An altloc filter silently erased an entry.** Keeping only altloc `A` or blank looked
  correct and was not: `6KN4` deposits its entire daunomycin under altloc `D`, so the ligand
  vanished and the entry dropped out of the run with no error. The parser now keeps the first
  copy of each repeated atom name and assumes nothing about which letters a depositor chose.
  The recovered entry landed at **2.22 Å** — the bug was hiding a finding, not a footnote.

No numpy on this machine, so the optimal rotation is Horn's quaternion method over a Jacobi
eigendecomposition. The self-test rotates a known shape and demands it back, checks the inverse
direction, and asserts a reflection *cannot* be fitted away — the failure a hand-rolled
superposition reaches for first.

## Preparing to dock (22 Dec 2026)

`prep_spec.py` and `runsheet.py` turn the curation into the numbers a Maestro run has to be
given; `MAESTRO.md` is the protocol. Per-instance grid centres, box sizes, charges and RMSD
cutoffs are in `maestro_runsheet.tsv`.

**Of 126 entries with a real ligand, 28 were ready to dock as deposited; after ion placement,
69 are.** The remainder are held up by what cannot be fixed computationally: 21 are metal
complexes OPLS4 cannot type, 24 have a ligand longer than Glide's default box, and 6 have no
tetrad cage to put an ion in.

### Contact is not the same as being a ligand

The first run sheet had 132 entries, and its largest "chemotype family" was glycerol, PEG,
MPD, tetraethylene glycol and spermine — **crystallisation additives**. They were there
because `prep_spec.py` filtered on `binds_nucleic` alone, and they do touch the DNA. Nine
components were removed (`GOL`, `PEG`, `PG4`, `MPD`, `SPM`, `SPK`, `EPE` HEPES buffer, `THM`
thymidine, `NCO` cobalt hexammine, a K+ surrogate rather than a drug). The exclusion list lives
once, in `affinity_match.NONCOGNATE`, and `prep_spec.py` now imports it rather than keeping a
second copy that could drift.

### The missing channel ions, placed (`ion_place.py`)

**53 of the 59 entries that had no channel cation now have one**, 92 ions in all. The position
is not guessed: a channel cation sits between two G-tetrads coordinated by eight guanine O6
atoms at about 2.8 A, so the site is found by searching for points with that coordination
shell.

**The method was calibrated before it was trusted.** Run blind on the 67 entries whose ions
*are* deposited, it recovers **97 %** of the inter-tetrad ions to a **median 0.13 A**, with
**one** predicted site of 168 having no deposited ion, and the right count in 60 of 67 entries.

A threshold sweep settled the one free parameter. Requiring only 4 coordinating O6 recovers
more ions and produces **256 false positives** — a 4-atom shell is satisfied all over the
grooves. At 5 and 6 the recovery is identical, and 6 has one fewer false positive, so 6 stands.

#### A grid search looked right and was wrong

The first version scanned a grid for points with the right coordination. The acceptance shell
is only 0.9 A wide, so whether a grid point lands inside it is luck: **2MGN gave zero hits at
0.5 A spacing and a clean 6-coordinate hit at 0.6 A**. That bug silently under-placed ions.
Seeding instead from the midpoint of every O6 pair that spans a cage cannot miss a site for
want of resolution, because a real site *is* such a midpoint. Recovery went 94 % to 97 %,
median error 0.35 A to 0.13 A, and the run got 120 times faster.

Ions are written as HETATM fragments in `ions_placed/`, never merged into the deposited
coordinates, and the run sheet carries `ions_deposited`, `ions_placed` and `ions_source` as
separate columns. **Every result must be reported both ways.** Adding 92 atoms to 53 targets is
a modelling intervention, and hiding it inside a "channel ions" count would be indefensible.

**Six entries cannot be done this way** and are excluded rather than forced: `3QCR` and `3TVB`
have too few guanines in the asymmetric unit (their biological assembly needs generating), and
`2KVY`, `6KXZ`, `6SX3` and `7CSK` reach only 2-5 coordination anywhere — no cage exists to
fill. Two of those, `6KXZ` and `7CSK`, are also the anthracyclines whose ligand pose is
ambiguous, which is unlikely to be a coincidence.

### Effective sample size: 44, not 99

109 entries is only 109 independent tests if the ligands differ, and G4 chemistry is a handful
of flat polycyclic cores with different arms. `scaffold.py` computes Murcko scaffolds the
original way -- delete every atom of degree one until none are left, and the ring systems plus
their linkers remain -- with no RDKit on this machine.

| set | entries | ligands | ring systems |
|---|---:|---:|---:|
| all with a dockable ligand | 126 | 78 | 62 |
| deposited ions only, non-metal | 55 | 34 | 26 |
| **deposited or placed ions, non-metal** | **99** | **57** | **44** |
| tier A only | 35 | 21 | 14 |

The **top five ring systems cover 38 % of the entries** — berberine/epiberberine (10),
`MMP` (10), the DFHBI-type aptamer fluorophores (8), the NC-series acridines (5) and `PQ3` (5).
Both numbers have to be reported: 99 entries is the benchmark's size, 44 ring systems is its
diversity, and a success rate quoted against the first while the second does the work is the
usual way these papers overstate themselves.

**Tier A alone is too narrow to be the headline set** — 35 entries but only 14 ring systems.
Use all 99 and report per tier.

Two scaffolds with the same ring sizes and the same ring-atom elements are merged, so 44 is a
**floor** on diversity rather than an exact count. That is the safe direction for deciding
whether N is large enough.

## The files a docking run starts from (`split.py`)

Glide lives inside Maestro, but Smina and RxDock want a receptor file and a ligand file, and
the split is not a formality -- it decides what the target is. `split.py` writes, per entry:

| | |
|---|---|
| `dock/receptor/<entry>.pdb` | model 1, one altloc per atom, no waters, no ligand, no additives, no groove cations, channel cations kept, placed ions merged |
| `dock/receptor_noions/<entry>.pdb` | the same without the placed ions, so the both-ways comparison needs no second preparation |
| `dock/ref/<entry>_<comp>_<chain><seq>.pdb` | the reference ligand in **deposited** coordinates -- the answer key, never prepared |
| `dock/instances.tsv` | all 210 instances with the box span and RMSD cutoff each one earns |

The filter is an exclusion list, not an inclusion list, and that is the point: a modified
nucleotide is deposited as HETATM, so selecting "what looks like DNA" would quietly delete
part of the strand.

**126 receptors, 210 reference ligands, nothing left for hand work.** Getting there took one
more silent failure. The first run produced 204 ligands, not 210, and no error. The five
entries with no legacy PDB file are exactly the five carrying **five-letter CCD codes**
(`A1EOV`, `A1AVT`, `A1EOB`, `A1EIH`) -- codes the PDB residue-name field is three characters
too small to hold. Rebuilding those entries as PDB text truncated the code, re-reading the
text no longer matched the ligand, and all five ligands were filed into the receptor as if
they were part of the nucleic acid. Component identity is now carried in the parsed key and
never through the text; the self-test asserts a five-letter code survives the trip.

Smina and RxDock both run from `dock/run_smina.sh` and `dock/run_rxdock.sh`, which read
`instances.tsv`, fix the seed, and size the search region from the ligand rather than from a
global 20 A. WSL2 Ubuntu was already on this machine with `D:` mounted, so both live in one
micromamba environment and the methods section has one environment to describe. Both have
been run end to end on `1L1H`/`PYN`.

### The placed ions were written one column to the left

Every file in `ions_placed/` had its coordinates in PDB columns 30–53 instead of 31–54 —
one space missing from the format string in `ion_place.py`. It survived 53 entries and 92
ions undetected because `%8.3f` right-justifies: a narrow value like `2.273` carries a
leading space, so a fixed-column reader lands on whitespace and parses the right number
anyway.

It surfaced on `26JR`, the only record in the set with a coordinate wide enough to fill all
eight columns (`z = -122.574`). There the fields ran together as `-89.890-122.574`, and the
preparation batch died on it at entry 24 of 126, taking the other 102 with it.

Two things were wrong and both are fixed. The format now writes the PDB's own columns, and
`ion_place.selftest()` asserts the alignment against a record built from a deliberately
wide coordinate rather than trusting it. All 92 ions were regenerated and **every position
is unchanged to 1e-6 Å** — the bug was in the writing, never in the placement — so no
result that depended on ion positions is affected. `dock/receptor/26JR.pdb` was the one
file a strict reader could not parse at all.

The batch itself was the second fault: one malformed line should not cost 102 entries.
`prepare_entry` now catches, records the failure as a row, and carries on.

### RxDock would have scored a positively charged quadruplex

RxDock assigns formal charges to the receptor by residue name, from
`ionic-atom-charges.json`. The names it ships are RNA -- `A`, `G`, `C`, `U` -- with the
pre-2008 atom names `O1P`/`O2P`. Every receptor here is DNA (`DA`, `DC`, `DG`, `DT`, `DI`)
with modern `OP1`/`OP2`, so **not one phosphate matches**.

Measured on 1L1H: with the stock table RxDock assigns **8 formal charges to the entire
receptor -- the four K+ ions, at +1 each**. A quadruplex that should sit near -40 is handed
to the scoring function at **net +4**, repelling precisely the cationic ligands this
benchmark is made of. With the table extended by `rxdock_params.py` it assigns **96**: 88
phosphate oxygens at -0.5 plus the four ions. Both runs finish cleanly and report plausible
scores. `run_rxdock.sh` now counts the assignments on its first entry and refuses to go on
below 10.

This is the same shape of error as docking without the channel ions, and harder to see.

## Still to do

1. Four rows remain text-only and cannot be fixed from these sources: `6KFI`/`6KFJ` (values
   exist only inside vector charts) and `3NYP`/`3NZ7` (target DNA never named). The two
   missing FRET buffers would need the method papers those two cite.
2. Receptor and ligand preparation in Maestro, then the runs. The programs are settled --
   **Glide SP/XP, Smina with both the Vina and Vinardo functions, RxDock** -- and HADDOCK is
   deliberately excluded, because supplying Ambiguous Interaction Restraints in a blind pose
   benchmark would hand the method the answer. The pose threshold is set: 2 A for the 85
   resolvable instances, each ensemble's own spread for the 8 ambiguous entries. What is left
   on this machine was exporting `prep/rec` and `prep/lig`, and that is now scripted too
   (`prep_all.py`, Protein Preparation Wizard and LigPrep from the command line), because
   126 receptors prepared by hand cannot be put in a methods section. The conda
   environment is installed, and the Glide inputs -- 210 grids, 210 SP and 210 XP -- are
   generated and test-run: 210 grids and **four docking arms of 210 each**, SP and XP
   crossed with Glide's `NUCLEIC_ACID_MODE`, a docking keyword that reweights
   electrostatics to 0.75 and van der Waals to 1.75 for nucleic-acid targets. It is off by
   default and is run both ways here, because a quadruplex benchmark that ignored it would
   be asked why. Schrodinger labels it beta. **XP is deprecated in Glide 2025-3** (build 131; `PRECISION`
   documents only `SP` and `HTVS`) and is kept deliberately, because XP is the mode most of
   the G4 docking literature this benchmark audits was run in. It also means the two Glide
   arms are not one engine at two settings: SP runs the optimized backend that became the
   default in 2025-3, XP runs the legacy one on GlideScore XP5.0. Both facts go in the
   methods section.
3. The failure taxonomy, once there are failures to classify.
