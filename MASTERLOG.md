# Master log

One line per run that produced or changed a result, newest at the bottom.
Written because this study's numbers were assembled across several days and a
reader -- including us in a month -- cannot otherwise tell which pass a figure
came from. Times are local (UTC+5:30); WSL logs are UTC and have been
converted. Every entry here is read off the filesystem or a run log, not from
memory.

Append with `sh dock/mlog.sh "<what happened>"`.

| when | what | outcome |
|---|---|---|
| 23 Dec 14:14-14:40 | Glide grids built, all 210, one batch | inputs for every Glide arm since |
| 23 Dec ~14:40-20:00 | first SP and XP pass, undersized outer boxes | superseded; kept in `diag/run1` |
| 23 Dec 20:13 | metal re-dock after `metal_fix.py` | 13 instances recovered |
| 24 Dec | last two metal charges settled (`7QVQ` I6K, `9B6Z` H9C), 5 files re-docked in all nine arms | 2 best-of-10 hits gained, 1 lost |
| 24 Dec 14:37:44-17:06:23 | **clean nine-arm pass**, all arms re-docked from current inputs | SP 181, SP+NA 181, XP 187, XP+NA 187, RxDock 210 of 210 |
| 24 Dec 17:13-17:27 | `6LNZ` EL9 carbene repaired, re-docked in the four Glide arms under a hash guard | XP and XP+NA 187 to 188; EL9 was our error, not XP's |
| 24 Dec 17:33-18:24 | Smina + Vinardo, loose box, replicate 1 | 204 each |
| 24 Dec 19:10-20:07 | Smina + Vinardo, Glide's box, replicate 1 | 204 each |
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
