# QuadBind

A curated structural benchmark of G-quadruplex–ligand complexes, and a
systematic assessment of docking and scoring against it.

**206 binding instances, from 123 PDB entries, covering 77 distinct ligands**,
prepared uniformly and re-docked under **eleven parameter settings of five
programs**: Glide SP and XP with and without nucleic-acid mode, RxDock,
AutoDock Vina and Vinardo in two search volumes, and DOCK 6 under its grid
score and a Hawkins GB/SA rescore.

## The result in one line

No setting ranks first more than **58.3%** of the correct poses it already
generated. The best top-1 pose recovery is 20.8% (Glide SP), the best
best-of-10 is 48.1% (RxDock), and **64 of 206 complexes are solved by no
program at all**, even allowing ten poses.

This confirms and quantifies, on a set 26 times larger and across 123
quadruplexes rather than one, the inference drawn from eight complexes by
Dickerhoff et al. (*Int. J. Mol. Sci.* **2021**, 22, 10801).

## What is here

| | |
|---|---|
| `PAPER.md` | the manuscript |
| `SUPPLEMENTARY.md` | Supplementary information: S1 the silent toolchain defects, S2 the full robustness treatment with Tables S1-S3. Built to `QuadBind-supplementary.docx` by the same script, and read by `verify_doc.py` together with `PAPER.md` so a check does not lapse when text moves between them. |
| `supp_tables.py` | Writes S3 (the structural flags and their counts), S4 (the 64-instance hard set, listed) and S5 (every entry in the benchmark) into `SUPPLEMENTARY.md` from the scored tables. The hard set was promised in the text and never listed until this existed. |
| `QUADBIND_CLUSTER_UNIT` | Environment variable, not a file. Unset (the default, and what the paper reports) clusters on the chain sequence *and* its multiplicity: 62 keys. Set to `sequence`, it drops the multiplicity and clusters on the sequence alone: 55 keys. §S2 reports every clustered result under both. One definition, in `figures.sequences()`; `stats_audit` and `topology` had their own copies and now delegate to it. |
| `cluster_sensitivity.py` | Runs every clustered result under both units and writes `cluster_sensitivity.tsv`, which §S6 is generated from. Slow (several 20 000-replicate bootstraps twice over), so it is not in the gate; the gate checks the prose against its committed output. It saves and restores every summary table the runs rewrite, because running the analysis under the coarse unit otherwise leaves coarse numbers in the paper's own tables. |
| `RESULTS.md` | every result in full, including those that did not reach the paper |
| `pose_rmsd.tsv` | the scored table: 2125 rows, eleven arms |
| `flags.tsv` | 147 pre-specified structural flags |
| `excluded.tsv` | the four excluded instances and the rule that excluded them |
| `replicates/` | three independent Smina passes and the all-210 sensitivity table |
| `dock/` | every preparation and docking driver, one per program |
| `stats_audit.py` | re-tests every significant claim with sequence-level clustering and Holm; writes `stats_summary.tsv` |
| `bio_audit.py` | ligand descriptors and binding mode against difficulty; writes `bio.tsv` |
| `refs_check.py` | citations against the reference list, and the list's order |
| `refs_verify.py` | resolves every DOI against Crossref and compares the record |
| `flips.py` | classifies the top-ranked pose of every ranking failure; writes `flips.tsv` and its summary |
| `figures.py` | writes the six plotted figures, and composes figure 7 from the rendered panels |
| `svg2pdf.py` | converts those figures to vector PDF for submission |
| `structfig.py` | renders the two structural panels of figure 7 with PyMOL |
| `topology.py` | annotates each quadruplex's fold from coordinates, and tests it |
| `round2.py` | second-round review analyses: the headline difference as a bootstrapped interval, metal/covalent exclusion, the exact reversal baseline, atom-correspondence validation, recovery by experimental method, the clash screen and crossed variance components | `round2_summary.tsv` |
| `sensitivity.py` | Pose-count and preparation sensitivity: scores the `dock/sensitivity.sh` runs, bootstraps the pose-count gain over sequence clusters, and clash-screens the poses found only beyond rank 10. Writes `sensitivity_rmsd.tsv` and `sensitivity_summary.tsv`. |
| `md2docx.py` | writes both .docx from PAPER.md, figures embedded, stdlib only |
| `docx_qc.py` | checks both against PAPER.md and against each other |
| `verify_doc.py` | re-derives every number in the documents and fails on any mismatch |
| `gate_audit.py` | Mutation audit of `verify_doc.py` itself: re-runs every needle and table check with its figures corrupted and fails if any still passes. Exists because two checks here once passed for the wrong reason. |
| caption checks (in `verify_doc.py`) | Each figure caption's numbers are matched against the section that caption illustrates. Added after Figure 7 was found quoting p = 0.153 for a test §3.8 settles at 0.395: the number was real, derived and matched its own source, so every per-number check passed while the figure contradicted the section. A caption may now state only what its own section states. |
| `MASTERLOG.md` | dated record of the docking and scoring phase |
| `ASSEMBLY.md` | dated record of how the set was assembled, decision by decision |

## Reproducing the numbers

```
python3 verify_doc.py     # re-derives 84 figures from the scored tables
python3 flags.py --check  # re-derives all 147 flag rows
python3 flips.py          # flips.tsv + flips_summary.tsv, the 3.7 numbers
python3 figures.py        # regenerates fig1-7 (fig7 needs the panels below)
python3 svg2pdf.py        # fig1-7.pdf, vector, for submission
python3 svg2pdf.py --png  # fig1-7.png at 300 dpi, for the .docx
python structfig.py <dir> # panelA.png, panelB.png -- needs PyMOL, Windows
python3 topology.py       # topology.tsv + topology_summary.tsv
python3 md2docx.py        # QuadBind.docx + QuadBind-reading.docx
python3 docx_qc.py        # verifies both against PAPER.md
python3 stats_audit.py    # the clustered re-tests
python3 bio_audit.py      # the ligand and binding-mode analysis
python3 refs_verify.py    # checks all 17 DOIs against Crossref (network)
sh dock/gate.sh           # the whole gate: verify_doc, flags, references, self-tests
```

`verify_doc.py` exits non-zero on any mismatch between a document and the
data. No number in `PAPER.md` or `RESULTS.md` is typed by hand.

Re-running the docking itself needs the programs: Glide requires a Schrödinger
licence, the other four are freely available. `dock/` carries the drivers and
`inputs.sha256` records exactly what the published numbers were docked from.

## Five software faults were found and corrected

Documented in `PAPER.md` §2.5 and in the log. Briefly: a `sphere_selector`
parser bug in DOCK 6 (patch in `dock/sphere_selector_fix.patch.txt`), a DOCK 6
input-file abort that had silently prevented the GB/SA arm from ever producing
a pose, and three OpenBabel format-conversion faults affecting metal complexes
that between them made 62 of 395 DOCK 6 rows unscoreable. All were corrected
and the nine non-DOCK-6 arms verified row-by-row as unchanged.

## What is deliberately absent

Publisher PDFs, their supplementary files, and text extracted from them are not
in this repository and never were. They are other people's copyright. The
measurements taken from them are in the curated tables; the sources are cited
by DOI in `PAPER.md` and listed in `paywall_map.tsv`.

## Licence

Two licences, because this is code and data together.

- **Code** — the Python scripts and the drivers under `dock/` — MIT. See `LICENSE`.
- **Data** — the curated set and every table derived from it, and the figures —
  CC BY 4.0. See `LICENSE-DATA`. Reuse it freely; cite it.

Neither covers the underlying PDB entries or the published papers the binding
measurements were read from. Those are cited by DOI and are not redistributed.

## Citing

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25662845.svg)](https://doi.org/10.5281/zenodo.25662845)

> Das, S. *QuadBind: a curated structural benchmark of G-quadruplex–ligand
> complexes*, v1.0.0. Zenodo, 2026. DOI: 10.5281/zenodo.25662846

- **10.5281/zenodo.25662845** — concept DOI, always the latest version. Cite
  this for the benchmark in general.
- **10.5281/zenodo.25662846** — version DOI for v1.0.0, the exact state behind
  the numbers in `PAPER.md`. Cite this to reproduce them.

Manuscript in preparation; its reference will be added here on publication.
