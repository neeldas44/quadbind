# Master log

One line per run that produced or changed a result, newest at the bottom.
Written because this study's numbers were assembled across several days and a
reader -- including us in a month -- cannot otherwise tell which pass a figure
came from. Times are local (UTC+5:30); WSL logs are UTC and have been
converted. Every entry here is read off the filesystem or a run log, not from
memory.

Append with `sh dock/mlog.sh "<what happened>"`.

Audited 25 December against file timestamps, run logs and the git history.
It had begun at 23 December 14:14, two thirds of the way through the project,
and was missing the reference strip that moved RxDock's headline. Both are
fixed below. The earlier phases are dated from artefact timestamps, which
record when a file was last written rather than when the work began, so those
times are a lower bound; the docking rows come from run logs and are exact.

### Corpus and preparation

| when | what | outcome |
|---|---|---|
| 17 Dec 02:04 | PDB triage, 320 candidate entries screened | `triage.tsv` |
| 17 Dec 07:45 | ChEMBL affinities matched to the candidates | 78 matched, `affinity_match.tsv` |
| 21 Dec 22:11-23:26 | triage checked by hand; citations, sources, ligand quality and pose tiers assembled | 320 checked, 126 citations, 53 sources |
| 22 Dec 00:07 | paywalled set identified for manual download | `paywall_scan.txt` |
| 22 Dec 22:00 | RxDock ionic-charge table patched (`rxdock_params.py`) | without it a -40 quadruplex is handed over at +4 |
| 23 Dec 02:12-02:36 | **preparation**: receptors, ligands and references built | 126 of 126 receptors (3 failed), 210 of 210 ligands; 210 instances |
| 23 Dec 02:54 | first Glide grid build | 201 of 210, outer boxes undersized |
| 23 Dec 12:32 | ligands converted to V2000 for RxDock, which cannot read Schrodinger's V3000 | `prep/lig_v2000` |

### Docking

| when | what | outcome |
|---|---|---|
| 23 Dec 10:30-12:30 | first full pass (SP, Smina, RxDock) overnight | **RxDock produced 0 poses**; superseded |
| 23 Dec 14:14-14:40 | Glide grids rebuilt, all 210, one batch | 210 of 210; inputs for every Glide arm since |
| 23 Dec ~14:40-20:00 | first SP and XP pass, undersized outer boxes | superseded; kept in `diag/run1` |
| 23 Dec 20:13 | metal re-dock after `metal_fix.py` | 13 instances recovered |
| 23 Dec 20:39-21:34 | **nucleic-acid-mode arms added**, SP+NA and XP+NA built for the first time | sp_na 181, xp_na 187 |
| 23 Dec 21:54 | free arms re-run after the metal repair | rxdock 210, smina 204, vinardo 204 |
| 23 Dec 23:37-24 Dec 01:22 | **tight-box arms**, Smina and Vinardo re-run in Glide's own box | the box was not handicapping Smina; see BOX.md |
| 24 Dec 13:51-14:02 | last two metal charges settled (`7QVQ` I6K, `9B6Z` H9C), 5 files re-docked in all nine arms | 2 best-of-10 hits gained, 1 lost |
| 24 Dec 14:37:44-17:06:23 | **clean nine-arm pass**, all arms re-docked from current inputs | SP 181, SP+NA 181, XP 187, XP+NA 187, RxDock 210 of 210 |
| 24 Dec 17:13-17:27 | `6LNZ` EL9 carbene repaired, re-docked in the four Glide arms under a hash guard | XP and XP+NA 187 to 188; EL9 was our error, not XP's |
| 24 Dec 17:33-18:24 | Smina + Vinardo, loose box, replicate 1 | 204 each |
| 24 Dec 19:10-20:07 | Smina + Vinardo, Glide's box, replicate 1 | 204 each |
| 24 Dec 16:11 | **three invented `6XCL` V4A reference bonds stripped** (commit at 16:11, scored into the clean pass) | RxDock best-of-10 **46.6% to 48.1%** -- the whole of its rise -- and 4 new Glide `inf` rows. The largest single change to a headline figure in the project, and it was missing from this log until 25 December. |
| 24 Dec 21:12 | clean pass scored | `inf` rows 29 to 11, best-of-10 hits 596 to 609 |
| 24 Dec 21:26-22:22 | Smina replicate 2, loose box | 204 each |
| 24 Dec 22:57-00:57 | Smina replicate 2, Glide's box | 204 each; killed mid-run at session end, resumed, resume verified complete |
| 24 Dec 23:18-23:21 | **premetal XP test**, six rejected ligands re-docked pre-repair | 0 of 6 posed; the rejections are XP's, not our metal bonds |
| 25 Dec 00:0x | inputs frozen: `inputs.sha256`, 2422 files + 4 program versions | every docking entry point now verifies it |
| 25 Dec 00:57 | replicate 2 complete, all 816 files end in `$$$$` | |
| 25 Dec 01:00 | replicate 2 scored | 64 of 800 Smina rows moved, 1 top-1 and 5 best-of-10 hit flips |
| 25 Dec 01:0x | `3NZ7_SNS_A17` re-docked 6x solo through the script's own code path | **two different results from the same command**: Smina is not deterministic with a fixed seed |
| 25 Dec 01:27- | Smina replicate 3, triggered by the hit flips | running |
| 25 Dec 01:51 | master log started |  |
| 25 Dec 01:51 | pass 3 docking, Glide+RxDock replicate queued behind it |  |
| 25 Dec 02:24 | re-read MAESTRO/PREPARATION/PROJECT/QC2; two exclusions found never applied; POH symmetry check run for the first time |  |
| 25 Dec 02:30 | flags.tsv derived, 65 of 210 flagged; clean/flagged split shows the SP-RxDock tie is two opposite significant results |  |
| 25 Dec 02:44 | replicate_compare.py added; true Smina drift is up to 15.5 A, not the 2.4 A reported earlier |  |
| 25 Dec 05:13 | three-pass Smina reproducibility written: 19 of 204 instances unstable, headline stable to 1 point |  |
| 25 Dec 05:09-07:24 | **Glide x4 + RxDock replicate 2**, re-docked from scratch | SP 181, SP+NA 181, XP 188, XP+NA 188, RxDock 210 -- same counts as replicate 1 |
| 25 Dec 07:26 | replicate 2 scored and compared | 738 Glide pose files byte-identical; RxDock identical in coordinates and all score fields; 0 of 930 scored rows moved |
| 25 Dec 07:28 | `dock/canonical.sh`: replicate 1 restored to the bare directory names, re-scored | pose_rmsd.tsv byte-identical to the canonical table |
| 25 Dec 07:30-07:31 | all-210 exclusion sensitivity re-measured on the clean pass, then restored | largest move 1.3 points (Glide XP+NA top-1); top-1 ranking unchanged |
| 25 Dec 07:37 | QC2's two open checks closed: composition over all nine arms (1764 pairs, 0 mismatches); centroid bound re-run after fixing an arm-map bug that silently skipped RxDock and both tight arms (1718 of 1730 rows, 0 impossible) |  |
| 25 Dec 11:01 | Smina quoting convention settled: replicate 1 plus the observed range, with the caveat that replicate 1 is never below the max of three; three scored passes versioned in replicates/ |  |
| 25 Dec 11:18 | master log audited and backfilled to 17 December; the 6XCL V4A reference strip was missing entirely | that strip is the whole of RxDock's 46.6 to 48.1 rise; mlog.sh re-anchored on a marker after the new tables broke its old one |
| 25 Dec 11:54 | metal-bond rule changed: every bond touching a metal stripped from reference and poses; all nine arms, three replicate passes and the all-210 table re-scored | 11 inf rows to 0, 6 of them hits; XP 32.6 to 33.7 and XP+NA 30.4 to 32.6 best-of-10; SP, SP+NA, RxDock, Vina unchanged; 20 of 20 moved rows improved, which is a mathematical property of the rule and is disclosed |
| 25 Dec 12:26 | three-pass Smina drift re-derived on the re-scored tables | every drift figure unchanged, down to the 16.076 A max; absolute rates moved (Vinardo best-of-10 per pass 32.0/32.0/31.5); two per-pass count triples in RESULTS.md were wrong and are now checked by verify_doc.py |
| 25 Dec 12:33 | verify_doc.py extended to re-derive every table and key prose figure in RESULTS.md | 52 figures checked, 0 mismatched; found 3 stale: the Vinardo clean/flagged row, hits mislabelled as discordant pairs, and 19/204 mixing a scored numerator with a docked denominator |
| 25 Dec 12:38 | analysis done and PAPER.md drafted: scoring is the bottleneck (no arm ranks first >58% of poses it found), 71 of 206 unsolved by any program, consensus headroom 17.9 points that no majority vote can reach | verify_doc.py now re-derives 67 figures across RESULTS.md and PAPER.md |
| 25 Dec 12:39 | guarded the exclusion list and corrected two paper wordings (MULTI_POSITION described as partial occupancy; 65-of-210 sitting beside a 63-of-206 table) | verify_doc.py at 73 figures, 0 mismatched |
| 25 Dec 12:49 | literature check before writing the introduction: found Dickerhoff et al. IJMS 2021 22:10801, the only prior systematic G4 docking evaluation, which already concluded scoring-not-sampling on 8 MycG4 complexes and called for a larger set | reframed the paper as confirmation-at-scale rather than discovery; introduction and discussion written; DOCK 6 absence, topology gap, self-docking and no validity filter added to limitations |
| 25 Dec 13:46 | DOCK 6.13 built from the BSD-licensed GitHub source (gcc 15 needed -std=gnu17: C23 reads K&R foo() as foo(void); flex absent, used DOCK's own pre-generated lexer) | dock6, grid, sphgen, showbox, sphere_selector, nchemgrid_GB/SA all built; mksurf.py generates the .ms surface dms would, validated byte-for-byte against DOCK's tutorial file; sphgen gives 666 spheres in 12 clusters for 1L1H |
| 25 Dec 14:03 | DOCK 6 pipeline brought up: surface, spheres, box, grid (8s/instance, 13MB) all working; dock6 running. Charge model settled on EEM after QEq gave -17.86 on an atom and Gasteiger refused every metal ligand and every K+ receptor | dock6_mol2.py rewrites OpenBabel mol2 into DOCK's strict dialect (blank line before ATOM record, num_subst, SUBSTRUCTURE record), each fix read out of src/grid/io_mol2.c |
| 25 Dec 14:07 | DOCK 6 validated end to end on a non-metal instance (2JT7_DMY_B7): 51s, 10 poses, real RMSDs, best-of-10 3.15 A which sits mid-pack among the nine existing arms | pipeline sound; the all-inf result on the metal instance is the known metal-graph issue the existing strip rule handles. dock/d6_all.sh staged but NOT run pending parameter sign-off |
| 25 Dec 14:25 | DOCK 6.13.1 has the GB/SA secondary-score hook commented out in its own source (score_solvent.cpp:1269 for Hawkins, :252 for Zou), so gbsa_hawkins_score_secondary does nothing; only gbsa_hawkins_score_primary is live | the GB/SA arm therefore scores WITH GB/SA rather than rescoring fixed grid poses, which is a weaker test of the scoring-vs-sampling claim and must be described that way |
| 25 Dec 16:49 | First clustering sweep was INVALID: the second dock6 run crashed (std::out_of_range), run 1's out_scored.mol2 was still on disk, and the copy duplicated it - producing 12 identical pairs that looked like 'the parameter does nothing' | sweep rewritten so each threshold gets its own full run and no pose file is copied unless that run wrote it. Also: 10 of 24 instances had too few spheres, a much higher rate than the 2-of-10 first sampled |
| 25 Dec 16:55 | ROOT CAUSE of the DOCK 6 sphere failures: prep/lig holds LigPrep output which for 92 of 210 instances (44%) is origin-centred, up to 231 A from its own receptor. sphere_selector was given that file, so the site was chosen at random | fixed to use prep/ref (deposited pose, in frame, >25A for only 8 of 210). EVERY DOCK 6 run before this is invalid, including the 2JT7 numbers used to argue about clustering |
| 25 Dec 20:05 | DOCK 6 clustering sweep, corrected site, 40 instances in an isolated tree | threshold does not matter: top-1 tied on 36/36 (p=1.000), best-of-10 3 hits either way; DOCK 6 top-1 2/36 (5.6%), mean 9.72 A vs best-of-10 6.08 A |
| 25 Dec 23:57 | DOCK 6 bulk run relaunched with a 6-slot job pool (barrier wasted 4.6x; MD run holds 8 cores) | 56 finished runs backed up and skipped; eem then gbsa, est 5 h |
| 26 Dec 01:28 | corrected the GB/SA arm's header, which described a search the script does not do | Methods must say rescoring; best-of-10 identical to grid by construction |
| 26 Dec 01:35 | patched DOCK 6 sphere_selector: %s parsing merged run-together coordinate fields | 10 instances affected; 26JT had run with a corrupted site and was discarded; 38/40 controls byte-identical |
| 26 Dec 01:45 | re-audited reference framing with a self-tested parser (frame_audit.py) | NO reference is out of frame; the 8 at >25A centroid are multi-chain assemblies, all contacting at 2.5-3.4A. Real outliers are 4 instances whose ligand is >5A from the receptor: 3TVB A10/B11/B12 and 3CCO_NII_A3 |
| 26 Dec 02:08 | added a derived WEAK_CONTACT flag (deposited pose >5 A from its receptor) | 4 instances, all inside the by-hand ASSEMBLY_NEEDED set; kept in the set, reported apart; 0 hits in 36 rows across the 9 scored arms |
| 26 Dec 03:44 | GB/SA arm was broken for every instance: dock6 appends prompted parameters back into dock.in with no value, and the rescore aborts on substr of an empty string | fixed by stripping valueless lines when building resc.in; defaults are unchanged so no score moves. Arm now returns 10 re-ranked poses |
| 26 Dec 03:47 | validated d6_derive.sh against the full GB/SA arm on 2JT7_DMY_A7 | byte-identical out_scored.mol2, 2 s against 133 s; grid path confirmed untouched (still reads dock.in) |
| 26 Dec 03:52 | derived the GB/SA arm for 183 of 187 finished grid runs | 4 failed with empty dock6 output and had left a byte-identical copy of the GRID poses where a GB/SA result belongs; d6_derive.sh now moves the grid poses aside first, removes its output dir on any failure, and refuses a result with no Hawkins_GBSA_Score |
| 26 Dec 04:12 | narrowed the 4 empty GB/SA rescores: all 4 are metal complexes, and the 'Any' atom type is exactly the 40 metal-bearing instances, not an unrelated correlate as first recorded | 36 of the 40 rescore normally, so metal+Any is necessary but not sufficient; cause still not pinned |
| 26 Dec 04:25 | verified the two scoring fixes touch DOCK 6 only | re-scored all eleven arms and compared row by row: glide sp/sp_na/xp/xp_na, rxdock and all four smina arms each had 0 of their rows change; only dock6 moved (eem 14, gbsa 11). No previously recorded number is affected |
| 26 Dec 04:42 | both DOCK 6 arms complete and scored; inf is 0 in all eleven arms | eem 199 rows top-1 18.1% best-of-10 34.7%; gbsa 196 rows 16.8%/34.2%. GB/SA rescoring has no detectable effect (p=0.263). 42 of 164 instances solved by no arm |
| 26 Dec 04:44 | overnight run complete: eleven arms scored, inf 0, all gates green | 7 self-tests pass, 17 shell scripts parse, verify_doc 80 figures 0 mismatched, flags 147 rows, working tree clean |
| 26 Dec 10:04 | SUPERSEDES the 25 Dec clustering-sweep entry's DOCK 6 rate (top-1 2/36, 5.6%, mean 9.72 A) | that figure came from the pipeline before the five faults in PAPER.md 2.5 were fixed; it is not a DOCK 6 result and must not be cited. The clustering conclusion from that sweep (threshold does not matter) still stands. Correct rates: top-1 18.1%, best-of-10 34.7% |
| 26 Dec 21:12 | paper brought to a complete draft | References: 1 entry -> 14, every DOI checked against the publisher or an indexing record, every one cited from the text. Figures: none -> three, written by figures.py from pose_rmsd.tsv and flags.tsv so they cannot drift from the text (SVG, stdlib only; matplotlib is not in the env and a figure script is no reason to change the env the benchmark ran in). Abstract 359 -> 275 words. Four Discussion claims had gone FALSE when DOCK 6 was added and are corrected: (a) 'Testing it at this scale is the obvious next experiment and we have not run it' -- we had; the GB/SA rescore null result (34->33 of 196, mean +0.170 A, p=0.263) now has its own subsection; (b) 'DOCK 6 ... is absent from ours'; (c) '71 of 206 ... four independent programs' -> 64, five; (d) 'Nothing here tests DOCK 6'. verify_doc.py extended to five programs and to four consensus figures that had never been checked: 84 figures, 0 mismatched. |
| 26 Dec 21:29 | DOCK 6 reproducibility measured properly | The 40-instance comparison cited earlier was pre-patch binary against patched binary -- a REGRESSION test of the sphere_selector fix, which says nothing about re-runs. Citing it as reproducibility evidence would have been a false claim and it was removed from the abstract. Replaced with a real test: 24 instances re-docked from the same inputs with the same binary into a separate tree. 23 of 23 compared byte-identical, 0 differ (1 excluded, still docking at the time of comparison). DOCK 6 is therefore exactly reproducible alongside Glide and RxDock; the Vina family remains the only non-reproducible one. |
| 26 Dec 21:47 | public deposit created | github.com/neeldas44/quadbind, public, MIT for code and CC BY 4.0 for data. Before pushing, the full history was audited because a public repo publishes all of it: paywall_scan.txt held 29 KB of verbatim text from 27 paywalled publisher PDFs and was removed from all 78 commits (filter-branch, refs/original dropped, reflog expired, gc --prune=now), verified absent from every commit AND every blob; the file is kept on disk and gitignored. No secrets, no PDFs ever tracked, no institutional identifier. README was stale (titled 'candidate set triage', linked a file outside the repo) and is now a real front page; the old 49 KB one is preserved as ASSEMBLY.md. Verified by cloning the public repo fresh: 138 files, 79 commits, extracted prose absent. NEXT: Zenodo webhook must be switched ON for this repo before any release is tagged, or no DOI is minted. |
| 26 Dec 22:31 | Zenodo DOI minted | v1.0.0 tagged and released; Zenodo archived it. Concept DOI 10.5281/zenodo.25662845 (always latest), version DOI 10.5281/zenodo.25662846 (the exact state behind the manuscript's numbers). Both are now in PAPER.md section 7 and README.md. NOTE: the GitHub webhook delivery reported HTTP 409, which looked like a failure but was Zenodo rejecting a duplicate retry -- the record was created correctly, confirmed against Zenodo's public API. NOTE 2: Zenodo recorded the licence as CC-BY-4.0 only, picking one of the repo's two; the code is MIT and that is stated in the repo. Editable in the Zenodo record if it matters. |
| 26 Dec 22:47 | Methods read end to end; seven errors found and fixed | First full read of section 2 since the eleven-arm rewrite. (1) 2.4 claimed faults 3 and 4 made '62 of 395 DOCK 6 rows unscoreable' -- the commit that made the fix records 38 of 199 and 35 of 196 = 73 for the element fault ALONE, contradicting 2.5 in the same document; 62 is not reproducible from any record and is replaced by the documented per-arm figures. (2) 2.4 said 'instances with no metal ... 0 of 143 moved' -- 143 is the count of UNFLAGGED instances; non-metal is 165. (3) 2.6 'discordant counts being 12-59' -- actually 17-72. (4) 2.6 'Twenty comparisons' -- 22 p-values. (5) 3.5 '43 of the 63 flagged are metal' -- 43 is over all 210, 63 over the scored 206; the matching figure is 41. (6) 2.2 'hash-frozen, 2842 files plus four program versions' -- true but misleading: the four are openbabel/rxdock/schrodinger/smina and DOCK 6 is NOT among them, being a source build; now stated explicitly. (7) 2.3 'Eleven arms, five programs' over a four-row table now explains the convention. verify_doc gained two checks that derive 2.6's numbers from PAPER.md's own text, proven to fail on the stale values and pass on the correct ones: 86 figures, 0 mismatched. inputs.sha256 re-verified clean: 2842 files, 4 tools unchanged. |
| 26 Dec 22:53 | Results and Discussion read end to end; five more errors fixed | Second half of the full-document read. (1) Section 4 'Why the ranking is mostly not a ranking' said eight settings cannot be told apart from Glide SP at top-1, then named SIX -- the list was written for nine arms and never gained the two DOCK 6 arms, both of which are inseparable (p=0.487, p=0.200). Same class of stale list as the four Discussion claims fixed earlier today. (2) 3.1 said 'Eight of the eleven settings cannot be separated from Glide SP:' followed by a list of seven; the eight counts Glide SP itself, now stated. Recomputed independently: 3 separable, 7 inseparable, 11 total. (3) Limitation 8 still said 'Twenty uncorrected pairwise comparisons' after 2.6 was corrected to twenty-two -- the count lived in two places; the duplicate is removed and 5.8 now points at 2.6, so it cannot drift again. (4) Limitation 11's topology count of 42 of 123 was reproducible only under an unstated rule: 42 counts titles saying parallel/antiparallel/hybrid and silently drops 2MB3, whose title gives its fold as (3+1). Corrected to 43 with the rule stated. A per-class breakdown was drafted and then removed because four titles name two classes each, so it summed to 47. (5) Five overlong lines from this session's edits rewrapped. Verified clean: 3.5's subset tests reproduce exactly (SP vs RxDock clean top-1 25:8 p=0.0046; flagged best-of-10 4:13 p=0.0490), as do 3.2's ranking-efficiency figures, 3.3's 64/14/167/49, 3.4's 44.3/22.2/13.2, 3.6's reproducibility counts, and every Limitations flag count (COVALENT 2, NO_CHANNEL_ION 14). The advisor tool was unavailable for the third time. |
| 26 Dec 23:00 | Abstract and Introduction read; the 2.0 A cutoff provenance was false | Final section of the full-document read. THE SERIOUS ONE: 2.4 justified the 2.0 A success threshold as 'the one the prior quadruplex evaluation used, and we keep it for comparability'. Dickerhoff et al. 2021 used 2.5 A, stated in their Results 2.2, not in their Methods. Confirmed by reading the open-access paper at mdpi.com (no bot block). So our cutoff is STRICTER than theirs, our rates are conservative against theirs, and the comparability claim was backwards; 1's comparison table had it right all along ('2.5 A | 2.0 A (stricter)'), so the paper contradicted itself on the parameter that determines every rate in it. Fixed in 2.4, and 4's per-program comparison now says the two sets of figures are at different thresholds. The same fetch independently confirmed every 2021 figure the paper quotes: Vina 12.5%, DOCK 6 37.5%, Glide SP 12.5%, RxDock 25% top-1, GB/SA 37.5 to 50%, eight complexes of MycG4 (2L7V 6O2L 7KBX 5W77), four programs, and reference 3's title and five-author list verbatim. SECOND: the abstract and the comparison table both claimed '123 quadruplexes'; the 123 entries hold only 62 distinct sequences (GGGGTTTTGGGG in 10 entries, human telomeric AGGGTTAGGGTTAGGGTTAGGG in 8), so the claim was wrong by a factor of two. Corrected to 62 distinct sequences in 123 entries. THIRD: 1's topology footnote still said 42 named and 81 unnamed after 5.11 was corrected to 43 -- an inconsistency created by this session's own earlier fix, the second time today that a figure living in two places drifted in one. Also: abstract said '64 of 206 complexes' where 2.1 defines the unit as an instance; header still said Draft 1, 25 December. verify_doc gained three checks deriving the distinct-sequence count and both topology counts from triage.tsv, proven to fail on the wrong values: 89 figures, 0 mismatched. |
| 26 Dec 23:09 | figures converted to vector PDF; they are too small for a journal column | svg2pdf.py drives the already-installed Chrome (no new dependency, and matplotlib is still absent) to print each SVG to PDF at 1:1 with the page box set to the artwork, so nothing needs cropping. Verified vector, not raster: pdfimages reports 0 embedded raster images in all three, pdffonts shows subsetted Arial and Arial-Bold embedded, pdftotext returns the captions, and fig1 was rendered back to PNG and inspected -- all eleven arms present, nothing clipped, every value matching the 3.1 table. Sizes 675x434, 570x308, 570x417 pt (238x153, 201x108, 201x147 mm). THE PROBLEM THIS EXPOSES: the figures are drawn too large relative to their text. Reduced to a 170 mm double-column width the smallest 9 px labels print at 4.8 pt (fig1) and 5.7 pt (fig2, fig3), against the 7 pt journals ask for. For 9 px text to reach 7 pt at 170 mm the canvas must be at most 620 px wide; fig1 is 900 and fig2/fig3 are 760. Converting cannot fix this because the font-to-canvas ratio is baked into the drawing: figures.py has to be re-proportioned, which shrinks the plotting area because the labels then need wider margins. Not done, and not decided. Note for the future: *.pdf is deliberately NOT whitelisted in .gitignore, and must not be -- the exclusion of the 27 paywalled publisher PDFs partly rests on it, so the figure PDFs are generated but left untracked and regenerated with one command. |
| 26 Dec 23:15 | figures re-proportioned for print; an overflow guard added | The figures were drawn on a 900/760-unit canvas, so reduced to a 170 mm column their 9-unit labels printed at 4.8-5.7 pt. What fixes that is the viewBox width, not the file format: a font-size of f units prints at f * 481.9 / viewBox_width pt, so scaling the finished SVG cannot help. figures.py now derives CANVAS = 578 from PRINT_MM 170 and MIN_PT 7.5 and lays all three out on it; svg2pdf.py emits at exactly 170 mm so the journal places them 1:1. Printed type is now 7.5 pt at font-size 9 and 10.8 pt at 13. Narrowing the canvas CLIPPED fig3's title, which the old canvas had hidden -- caught only because the same change added a guard: Svg.text estimates each run from len * size * 0.52 (0.57 bold) and save() refuses to write a figure with text outside the canvas. It flagged three runs in fig3 immediately. Fixed by starting headers at the canvas edge (HEAD = 12) instead of the plot's left margin, and shortening fig3's title to 'Flagged complexes cost Glide SP 29 points, most arms nothing'; the claim is unchanged and no document quotes the old wording. All three re-rendered to PNG and inspected: fig1 eleven arms and values matching 3.1, fig2 49/32/17/33/22/14 over 167 matching 3.3, fig3 all eleven clean/flagged pairs matching 3.5. PDFs 170x144, 170x121, 170x151 mm, 0 raster images, embedded subsetted Arial. |
| 26 Dec 23:20 | manuscript converted to .docx and checked word for word | Neither pandoc nor LibreOffice nor node is installed, so md2docx.py writes the OOXML directly with zipfile and the standard library, the same choice as figures.py over matplotlib. It covers exactly what PAPER.md uses: h1-h3, paragraphs, tables, bullets, numbered items with indented continuations, block quotes, rules, and inline bold/italic/code. Two deliberate decisions. List numbers are literal, not Word auto-numbering, because the manuscript cites its own items by number ('limitation 11', 'section 5 item 8') and auto-numbering would renumber them. The editorial matter is dropped -- the draft header, the note on the title, and the section headed 'Writing notes, not for the manuscript' -- because this is the file that gets submitted; both exclusions are reported when the script runs. One schema bug was found by inspection before any test: CT_PPrBase fixes the child order and outlineLvl must follow spacing, not precede it. docx_qc.py then checks four things: every required part present and every XML part well-formed; every pPr, rPr, tblPr and tcPr in schema child order; the full word sequence of the manuscript against the document; and heading, table and row counts. Round-trip is 8562 words in both, identical word for word. The first run failed on 'leader.' against 'leader' -- a fault in the comparison, not the document, because bold ending before a full stop splits the text across runs; fixed by joining a paragraph's runs before tokenising. NOT verified: the file has not been rendered. lxml and defusedxml are absent so the skill's XSD validator cannot run, and there is no LibreOffice or Word to open it with. |
| 31 Dec 01:35 | Introduction ligand counts corrected; docx confirmed to open in Word | Closed the last verification gap I had flagged. Section 1 said 'several hundred quadruplex-binding small molecules have been reported' against 'a ligand literature an order of magnitude larger' than the PDB's hundred-odd complexes. G4LDB 2.2, which the sentence cites, actually catalogues 3099 G4 ligands plus 110 i-motif and about 28500 activity records -- read from the paper at academic.oup.com. So 'several hundred' understated by a factor of ten and the ratio is about 25 to 1, not 10 to 1. Corrected, with the 3099 cited. While rewriting it I introduced a claim that nothing here measures -- that the gap 'is widening faster than the structures are being solved', an assertion about rates over time -- and removed it before committing. Reference 2's annotation now records the verified counts, including that G4LDB catalogued 44 PDB G4-ligand complexes against the 126 entries retained here, with the caveat that the two are not directly comparable: theirs was a 2021 cutoff under its own inclusion rule, five years of depositions ago. NOT closed: Briefings in Bioinformatics' abstract word limit and figure specifications. Both author-guideline pages fetch cleanly but neither contains the 'Preparing your manuscript' section they refer to, so the 275-word abstract is still unchecked against the target. USER CONFIRMED the .docx opens correctly in Word, which was the one thing that could not be verified on this machine -- no LibreOffice, and lxml and defusedxml absent so the skill's XSD validator would not run. docx rebuilt after these edits: 8657 words, identical word for word. |
<!-- mlog: new rows are inserted immediately above this line -->

## Where each thing is written up

The log says when something happened; this says where to read why. Added
25 December, because a log of runs on its own is not enough to write a paper
from -- the methods and limitations sections are built out of the documents,
not the timestamps.

| the paper needs | read | holds |
|---|---|---|
| how the set was assembled | README.md | the triage of 320 candidates down to 210 instances, entry by entry |
| what was done to the structures | PREPARATION.md | receptor, ligand and reference preparation, and what is *not* verified |
| preparation parameters, verbatim | MAESTRO.md | every keyword given to PrepWizard, LigPrep, gridgen and Glide |
| every number in the results | RESULTS.md | the headline, the flag split, the paired tests, reproducibility, how Smina is quoted |
| the metal complexes | METALS.md | the perception fault, the repair, the V4A strip and what it cost |
| whether the box was fair to Smina | BOX.md | the tight-box arms and why the loose box is Smina's best case |
| what was checked, and what broke | QC.md, QC2.md | two QC passes, including the checks that found real bugs |
| which pass a figure came from | this file | one row per run that produced or changed a result |
| what the numbers were docked from | `inputs.sha256` | sha256 of all 2842 input files plus 4 program versions |
| the scored tables themselves | `pose_rmsd.tsv`, `replicates/` | the canonical pass, and the three Smina passes behind every range |

### Known limitations, for the limitations section

Collected here so they are in one place when the paper is written. Each is
stated in full in the document named.

| limitation | where |
|---|---|
| `26JR`, `6PNK`, `7QVQ` fail `check_prep` for real atom loss | PREPARATION.md |
| receptors are dry -- waters deleted before docking | PREPARATION.md |
| 6 instances cannot be docked by AutoDock atom typing (no Sr, Ba, Tl) | MAESTRO.md |
| 4 instances excluded for missing site atoms; sensitivity measured both ways | RESULTS.md |
| 11 rows remain unscoreable (`inf`), all Glide, 2 entries | METALS.md, QC2.md |
| 14 instances have no channel cation; kept and reported apart | RESULTS.md |
| 2 covalent entries docked non-covalently | RESULTS.md |
| Smina is not reproducible per instance; 19 of 204 instances unstable | RESULTS.md |
| everything was run on one machine, one build of each program | RESULTS.md |
| RxDock replicate comparison is on parsed fields, not raw bytes | RESULTS.md |

## What the passes are called on disk

Renamed 25 December by `dock/canonical.sh`, because "out/smina holds pass 3"
is the kind of thing that is true until someone forgets it. The bare name is
now always replicate 1, the canonical pass, and the repeats say which they are.

    out/<arm>              replicate 1, the canonical scored pass
    out/<arm>_rep2         replicate 2
    out/<arm>_rep3         replicate 3 (Smina arms only)
    glide/dock_<arm>       replicate 1, canonical
    glide/dock_<arm>_rep2  replicate 2
    out/rxdock, _rep2      the same two passes

pose_rmsd.tsv is scored from the bare names, so it always matches replicate 1.
After the renaming it was re-scored and came back byte-identical to the
canonical table (sha256 12bee2ab...), which is the only check that the scored
file still corresponds to the files on disk.

    glide/dock_<arm>_pre20261224_1437   pre-clean-run Glide output
    out/<arm>_pre20261224_1437          pre-clean-run free-arm output
    glide/dock_xp_premetal              the premetal XP test, kept as evidence
