# Figure legends affected by the MES/ADR signature cutoff (|log2FC| > 0.95)

The MES/ADR signature of this study is now defined as: DESeq2, design `~ batch + cell_line + cell_type`,
24 samples (4 cell lines, n=3 per cell line and phenotype), BH padj < 0.05 and **|log2FC| > 0.95**
(shrunken log2FC; was |log2FC| > 1 in the submitted version). The cutoff was lowered so that JUN
(log2FC 0.98) stays in the MES signature. 0.95 corresponds to a **1.93-fold** change, so any legend
that says "2-fold" for the RNA-seq signature is no longer exact.

Gene numbers of the new signature (to replace the old numbers quoted in the legends):

| Gene universe | MES | ADR | Old numbers in legends |
|---|---|---|---|
| All significant DEGs (incl. pseudogenes, lncRNAs) | 3174 | 2662 | 2304 / 2099 |
| DEGs with an Entrez ID (the gene sets used as terms) | 2977 | 2244 | 1957 / 1579 |
| Strict list, \|log2FC\| > 3.32, all DEGs | 908 | 422 | 521 / 459 |
| Strict list, \|log2FC\| > 3.32, Entrez-mapped (Supplementary Data 4) | 848 | 375 | 521 / 459 |

All paper panels now use the Entrez-mapped gene sets, so the first row should not be quoted any more
(the submitted Fig. 6d and Suppl. Fig. 12c legends quoted the unfiltered numbers).

## Legends that must change

| Panel | What the legend says now | What changes |
|---|---|---|
| Fig. 1c (volcano) | "two-sided Wald test, 2-Fold change, adj. p-value <0.05" | Cutoff text: 1.93-fold (\|log2FC\| > 0.95). Note: the plotting helper colours points at its own default \|log2FC\| > 0.58, not at the signature cutoff — legend and plot should be made consistent (see open point 1). Also "n=1 biological experiment each" becomes n=3 per cell line and phenotype. |
| Fig. 4b | "ADR (top) or MES (bottom) signature genes, as defined by RNA-seq (n=1957 MES genes, n=1579 ADR genes)" | n=2836 MES / 2025 ADR genes (Entrez-mapped signature genes inside the 5 kb locus definition). Odds ratio 4.7 for each peak set in its own signature. |
| Fig. 4f | "MES signature genes, as defined by RNA-seq (n=1957 MES genes)" | n=2836 MES genes. MES peaks with TEAD+AP-1 co-occurrence: 45 MES genes, odds ratio 2.4, FDR 0.007. |
| Fig. 6d | "ADR and MES gene signatures as defined by RNA-seq (n=2304 MES genes, n=2099 ADR genes)" | n=2977 MES / 2247 ADR gene symbols (Entrez-mapped genes; 3 ADR Entrez IDs carry two symbols). Universe changes from all DEGs to Entrez-mapped genes. |
| Fig. 6h | "differentially expressed genes in MES and ADR cells as defined by RNA-seq (n=1957 MES, n=1579 ADR genes)" | n=2836 MES / 2025 ADR (signature genes inside the 5 kb locus definition). |
| Fig. 7a | "MES signature - as defined in this study" | No number in the legend; values change because the signature changed. Methods must state the cutoff. |
| Fig. 8c, 8f | "ADR and MES signatures as defined in this study" | Same as Fig. 7a. |
| Suppl. Fig. 8c | "genes associated with ADR or MES states as defined by RNA-seq" | No number; content changes. |
| Suppl. Fig. 12c | "n=2304 MES genes, n=2099 ADR genes" | n=2977 MES / 2244 ADR; new values: 24h NES -1.78 (padj ~3e-33), 48h NES -2.01 (padj 2e-50). |
| Suppl. Fig. 13d | "Differentially accessible regions associated with MES signature genes" | No number; content changes. |
| Suppl. Fig. 19a | module scores for ADR/MES gene sets "from this study" (strict list) | New strict list (scRNA-seq analysis is outside this repository). |
| Suppl. Fig. 21a | "ADR (this study)", "MES (this study)" signatures | Signature changed; panel must be recomputed with the new lists. |
| Supplementary Data 4 | "log2 fold change cutoff of 1 or 3.32. Marker genes based on cutoff of 1 (2099 ADR / 2304 MES) ... cutoff of 3.32 (459 ADR / 521 MES)" | Cutoff 0.95 instead of 1; new numbers; state that lists are Entrez-mapped genes. |
| Methods (RNA-seq, signature definition) | \|log2FC\| > 1 | \|log2FC\| > 0.95, batch term in the design, n=3 per group. |

## Legends NOT affected by the 0.95 cutoff (but affected by the new replicates)

| Panel | Why not affected by the cutoff | What still changes |
|---|---|---|
| Fig. 1d, Suppl. Fig. 1d, 1e, Fig. 3g | Use all genes / published signatures, no cutoff | "n=1 biological experiment each" -> n=3; values. |
| Fig. 3b, 5b, Suppl. Fig. 7a, 14a | Per-gene Wald test, padj only | n per group; p-values. JUN: padj 4.8e-04, log2FC 0.98. TEAD4 is now significant (padj 0.023, was p=0.87); TEAD1 padj 6e-7 (was 0.032). |
| Fig. 4a, 4c, 4d, 4e, Suppl. Fig. 8a, 8b, 8e | ATAC-seq DARs keep their own cutoff (\|log2FC\| > 1, padj < 0.05), independent of the RNA-seq signature | 101,727 DARs = 58,593 MES + 43,134 ADR, of 269,067 consensus peaks tested (was 30,376 = 16,874 MES + 13,502 ADR); n=12 ADR + 12 MES samples (4 cell lines x 3 replicates, 3 sequencing batches). Fig. 4d (TOBIAS, replicates pooled per phenotype): TEAD1 MA0090.4 bound sites 15,106 MES / 6,397 ADR; FOS::JUN MA0099.3 25,986 MES / 4,953 ADR. |
| Fig. 7d, 8g | chromVAR motif deviations | Motif list unchanged (the 14 new MES-up motifs are all in the curated list). Fig. 7d, both cell lines: TEAD motifs drop after K-975 in SK-N-SH and CLB-Ma; AP-1 motifs drop in SK-N-SH only. |
| Suppl. Fig. 12d, 12e | K-975 up/down genes (own cutoff \|log2FC\| > 0.37) | Not the signature, but K-975 gene numbers change slightly (24h 354 up / 360 down, 48h 907 / 868; Entrez-mapped sets used as terms: 328 / 346 and 813 / 839) and one cell of 12d becomes borderline significant (shared SEs, 24h up genes, FDR 0.049). |

## Open points

1. Fig. 1c: the volcano colours genes at \|log2FC\| > 0.58 (default of `plotVolcano()`), which matched
   neither the old legend (2-fold) nor the new cutoff. **Resolved:** the volcano now colours at 0.95 (same as the signature).
2. The WWTR1 overexpression notebook also uses a 0.95 cutoff for its own contrasts (TDI vs DMSO,
   dox+TDI vs dox); check its legends/methods if a fold-change is quoted there.
