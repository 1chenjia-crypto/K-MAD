# Figure 5b heatmap — Rule A vs Rule B term-selection audit (READ-ONLY)

Nothing was plotted. No ORA was rerun. No corrected-ORA output and no Figure 5 file was modified.

## The rule change

Audit #1 keyed exact-overlap redundancy on the ordered pair (execution genes, checkpoint genes)
in every block. For one-sided terms that pair is contaminated by the *non-significant* module's
incidental overlap, so terms carrying identical evidence in the significant module stayed apart.

**Rule A** keys one-sided blocks on the significant module's overlap genes alone. Shared terms
keep the pair. Everything else — the Jaccard >= 0.80 filter, the ranking, the deterministic
tie-breaks — is unchanged.

## Counts

| Status block | Step 1 | after exact-overlap | after Jaccard >= 0.80 | audit #1 equivalent |
|---|---|---|---|---|
| Shared significant terms | 14 | 13 | **12** | 12 |
| Significant only in cell-cycle execution | 99 | 61 | **60** | 60 |
| Significant only in checkpoint regulation | 81 | 8 | **8** | 21 |
| Nonsignificant in both (audit only) | 205 | — | — | 205 |

Removed by exact-overlap: **112** (was 99). Removed by Jaccard: **2** (unchanged).
The entire difference is in the checkpoint-only block, **21 -> 8**, which is what the rule change
targeted. Shared and execution-only blocks are untouched, confirming the change is confined to
one-sided terms.

## Rule A — 4/5/5, 14 rows

| Block | # | DB | Term | exec adj *P* | check adj *P* |
|---|---|---|---|---|---|
| Shared | 1 | KEGG | Cell cycle | 3.35e-08 | 3.30e-08 |
| Shared | 2 | GO BP | Regulation Of Cyclin-Dependent Protein Kinase Activity | 9.07e-07 | 4.70e-05 |
| Shared | 3 | KEGG | p53 signaling pathway | 6.61e-05 | 3.02e-05 |
| Shared | 4 | KEGG | Cellular senescence | 1.05e-03 | 1.70e-04 |
| Execution | 1 | Hallmark | G2-M Checkpoint | 5.43e-16 | 0.208 |
| Execution | 2 | GO BP | Mitotic Cell Cycle Phase Transition | 2.00e-09 | 0.0585 |
| Execution | 3 | Hallmark | E2F Targets | 8.53e-09 | 0.0536 |
| Execution | 4 | GO BP | Mitotic Spindle Assembly Checkpoint Signaling | 3.75e-08 | no overlap |
| Execution | 5 | Hallmark | Mitotic Spindle | 1.02e-07 | no overlap |
| Checkpoint | 1 | GO BP | Negative Regulation Of Phosphate Metabolic Process | no overlap | 4.60e-06 |
| Checkpoint | 2 | KEGG | Thyroid cancer | no overlap | 1.85e-05 |
| Checkpoint | 3 | KEGG | Transcriptional misregulation in cancer | 0.344 | 2.13e-05 |
| Checkpoint | 4 | GO BP | **Negative Regulation Of Cyclin-Dependent Protein Kinase Activity** | no overlap | 5.63e-04 |
| Checkpoint | 5 | GO BP | Positive Regulation Of p38MAPK Cascade | no overlap | 6.81e-04 |

## Rule B — 4/6/6, 16 rows

Identical to Rule A plus two rows:

| Block | # | DB | Term | exec adj *P* | check adj *P* |
|---|---|---|---|---|---|
| Execution | 6 | KEGG | Progesterone-mediated oocyte maturation | 2.41e-07 | no overlap |
| Checkpoint | 6 | GO BP | Regulation Of Cell Cycle G1/S Phase Transition | no overlap | 3.73e-03 |

Rule B exhausts 6 of the 8 surviving checkpoint-only terms. The two it still omits are
Stress-Induced Premature Senescence (1.39e-02, CDKN1A alone) and Positive Regulation Of Cellular
Response To Transforming Growth Factor Beta Stimulus (3.37e-02, CDKN1C alone).

## Collapsed families (Rule A, checkpoint-only block)

| Representative (retained) | adj *P* | Shared checkpoint genes | Collapsed |
|---|---|---|---|
| Thyroid cancer | 1.85e-05 | CDKN1A;GADD45B;GADD45G | **16** — Basal cell carcinoma, Breast cancer, CML, Colorectal cancer, Endometrial cancer, **Epstein-Barr virus infection**, **FoxO signaling pathway**, Gastric cancer, Glioma, Hepatocellular carcinoma, Melanoma, NSCLC, Pancreatic cancer, Pathways in cancer, **Regulation Of Cell Cycle (GO:0051726)**, Small cell lung cancer |
| Stress-Induced Premature Senescence | 1.39e-02 | CDKN1A | **31** — incl. Mitotic G1/G2 DNA Damage Checkpoint Signaling, DNA Damage Response by p53 Class Mediator, Negative Regulation Of Cell Cycle G1/S Phase Transition, Negative Regulation Of CDK Ser/Thr Kinase Activity |
| Positive Regulation Of p38MAPK Cascade | 6.81e-04 | GADD45B;GADD45G | **10** — incl. Apoptosis, MAPK signaling, NF-kappa B signaling, JNK cascade terms, Regulation Of Apoptotic Process |

Execution-only block also collapses, e.g. Free Ubiquitin Chain Polymerization absorbs terms sharing
UBE2C;UBE2S exactly.

**Yes — the revised rule collapses the KEGG disease family as intended.** FoxO signaling and
Epstein-Barr virus infection are now removed into Thyroid cancer; they were separate display rows
under audit #1.

## Fate of the watched checkpoint terms

| Term | check adj *P* | Rule A | Rule B |
|---|---|---|---|
| Negative Regulation Of Cyclin-Dependent Protein Kinase Activity | 5.63e-04 | **rank 4, SELECTED** | rank 4, SELECTED |
| Positive Regulation Of p38MAPK Cascade | 6.81e-04 | **rank 5, SELECTED** | rank 5, SELECTED |
| Regulation Of Cell Cycle | 2.11e-03 | collapsed into Thyroid cancer | collapsed |
| Negative Regulation Of Cell Cycle | 3.73e-03 | collapsed (exact signature) | collapsed |
| Negative Regulation Of Cell Population Proliferation | 3.73e-03 | collapsed (exact signature) | collapsed |

None was forced. Negative Regulation Of CDK Activity enters **naturally** under Rule A, because the
collapse of the 16-member KEGG family freed the ranks it previously sat behind.

## Interpretation check

| Claim | Rule A | Rule B |
|---|---|---|
| Shared broad cell-cycle regulatory annotations | supported (identical rows in both) | supported |
| Execution associated with mitotic/G2-M/spindle programs | strongly supported, 5/5 rows | strongly supported, 6/6 rows |
| Checkpoint associated with negative cell-cycle/CDK-regulatory programs | **supported, 3/5 rows** (Negative Regulation Of Phosphate Metabolic Process, Negative Regulation Of CDK Activity, Positive Regulation Of p38MAPK Cascade) | **supported, 4/6 rows** (adds Regulation Of Cell Cycle G1/S Phase Transition) |

Under audit #1 only 1 of 5 checkpoint rows supported the third claim. Under Rule A it is 3 of 5,
under Rule B 4 of 6.

**Is the checkpoint block still dominated by generic disease pathways?** No — but it is not free of
them. Two of five Rule A rows are KEGG disease pathways (Thyroid cancer, Transcriptional
misregulation in cancer); the majority is now GO BP regulatory terms. Under Rule B the ratio
improves to 2 of 6.

## Remaining risks

1. **The retained representative can be the least interpretable member of its family.** Thyroid
   cancer is retained over Regulation Of Cell Cycle, FoxO signaling and 14 others purely because it
   has the smallest adjusted *P*. The rule is deterministic and defensible, but the displayed name
   is the worst label in the family for an HCC manuscript. Any figure using it must state in the
   caption that it represents 16 collapsed terms with identical gene support.
2. **The checkpoint evidence is thin and highly redundant.** 81 significant terms collapse to 8
   distinct gene signatures, and three of those eight are single-gene (CDKN1A, CDKN1C). A heatmap
   row implies more independent evidence than exists; the k/K values must be visible.
3. **Aggressive collapse hides interpretable terms.** 31 CDKN1A-only terms — including several
   explicit DNA-damage-checkpoint GO terms — vanish behind Stress-Induced Premature Senescence,
   which is itself outside both caps. A reader sees none of that checkpoint vocabulary.
4. **Asymmetric block sizes.** Execution collapses 99 -> 60 but checkpoint collapses 81 -> 8. Equal
   display caps therefore sample the two blocks at very different depths (5 of 60 vs 5 of 8). This
   is worth one caption sentence.
