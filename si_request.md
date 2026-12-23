# QuadBind — supplementary files needed

Ten supplementary files would resolve every remaining gap in `affinities.tsv`. I could not
fetch any of them: Wiley, ACS, RSC, Elsevier and even the Florence institutional repository
all answer scripted requests with a Cloudflare bot check, and Wiley's does not clear in the
in-app browser either. I did not try to defeat those checks. In your own browser, already
signed in, each is a click.

**Supporting Information is usually free even when the article is not**, so most of these
should open without a subscription once the bot check passes.

Checked and ruled out first: the SI is not bundled in any of the 27 PDFs, Europe PMC has no
supplementary files for any of these papers (they are not in PMC at all), and none of the 15
ligands involved appears in ChEMBL with a single activity value.

## Ordered by what it unblocks

### 1. PMID 34288320 — Table S1
`10.1002/anie.202106256` · https://onlinelibrary.wiley.com/doi/10.1002/anie.202106256
**Need:** the FRET ΔTm of **MYT1L** with **L1Pt(dien)**, on its own row.
**Now:** 11.2–12.6 °C, a range spanning MYT1L and G4-ds-1. Entry `7EL7`.

### 2. PMID 37464955 — Tables S1 and S2
`10.1002/anie.202305645` · https://onlinelibrary.wiley.com/doi/10.1002/anie.202305645
**Need:** the ΔTm of **MYT1L** with **L1-cispt** specifically, not L1-transpt.
**Now:** 10.6–16.2 °C, a range over both platinum isomers. Entry `8IJC`.

### 3. PMID 33899272 — Table S10
`10.1002/anie.202104624` · https://onlinelibrary.wiley.com/doi/10.1002/anie.202104624
**Need:** the ΔTm of **VEGF-G4** with **Pt1**.
**Now:** 1.0–10.3 °C across six quadruplexes. The paper calls VEGF the strong case, so the
value is probably near 10.3 — but that is inference, which is exactly what should not go in
the table. Entry `6LNZ`.

### 4. PMID 33090592 — Table S2, and the numbers behind Figures 1C and 2
`10.1002/anie.202012520` · https://onlinelibrary.wiley.com/doi/10.1002/anie.202012520
**Need:** the 1:1 and 2:1 binding constants for **Pt(L)₂ with 22AG**, and its ΔTm.
**Now:** nothing at all — every value in this paper is in a bar chart or the SI. Entry
`6XCL` currently has no affinity row. The paper claims this is a record-setting G4 binder,
so it is the most interesting blank in the set.

### 5. PMID 32173994 — Figures S28–S30 and Table S4
`10.1002/anie.202002422` · https://onlinelibrary.wiley.com/doi/10.1002/anie.202002422
**Need:** the Ka and ΔTm of **NBTE** for **wtTel26** and **Tel26** separately.
**Now:** Ka 1.19–1.95 µM⁻¹ and ΔTm 7–19 °C, both ranges pooled across several DNAs — the
ΔTm range even mixes quadruplex with duplex. Entries `6KFI`, `6KFJ`.

### 6. PMID 27577037 — the fitted dissociation constants
`10.1002/anie.201606877` · https://onlinelibrary.wiley.com/doi/10.1002/anie.201606877
**Need:** the KD values for **CMA3** and **CMA5** (the two single-ligand complexes).
**Now:** only "micromolar", plus one quoted number — 0.1 ± 0.4 µM — whose error is four
times the value. Entry `5LIG`.

### 7. PMID 35561865 — Table S3
`10.1016/j.ijbiomac.2022.05.033` · https://doi.org/10.1016/j.ijbiomac.2022.05.033
**Need:** the exact melting temperatures for Tel24 alone and with product (I).
**Now:** "destabilisation by around 2 °C" from the text. Entry `7QVQ` — the only negative
ΔTm in the set, so worth having precisely.
*An open accepted manuscript exists at the University of Florence repository
(`flore.unifi.it/bitstream/2158/1289760/2/IJBIOMAC-S-22-02169.pdf`) but it is behind the
same bot check.*

## Buffer gaps — smaller, but they decide what can be pooled

Seven rows in `affinities.tsv` have no cation information, because the paper defers the
protocol to a reference and never restates it. Without the salt, a value cannot be compared
with any other.

### 8. PMID 21221451 — the ESI
`10.1039/c0ob00886a` · https://doi.org/10.1039/c0ob00886a
**Need:** which DNA the FRET melting used, and in what buffer.
**Why it matters most:** the paper says outright that no affinity data exist for the
crystallised *Oxytricha* quadruplex, and never names the sequence it did measure. Until
that is settled, the ΔTm values for `3NYP` and `3NZ7` may belong to a different structure
entirely and cannot be used at all.

### 9. PMID 22112241 — FRET conditions
`10.1021/jm201140v` · https://doi.org/10.1021/jm201140v
**Need:** the FRET melting buffer (the paper cites its own refs 6, 7 and 11).
Entries `3QSC`, `3QSF`. The UV-vis constants already have theirs.

### 10. PMID 17385760 — FRET conditions
`10.1002/cmdc.200600286` · https://doi.org/10.1002/cmdc.200600286
**Need:** the standard FRET buffer, deferred to De Cian et al., *Methods* 2007
(`10.1016/j.ymeth.2006.10.0004`) — that paper would do just as well. Entry `2JWQ`.

## Still missing entirely

**PMID 23909929** (`10.1021/ja405843r`) — the article itself, not just its SI. It is the
only source for ligand `L2H` in entry `2MB3`, and was the one paper of the 27 not in the
folder.

## Where to put them

`paywall/si/` — any filename is fine, I match on the DOI printed inside.
