# Wheat RNA-seq Set 2: transcriptome response to heat, drought and salt

**Differential gene expression in flag leaves of spring wheat Stettler under eight stress treatments**

| | |
|---|---|
| Prepared for | *[customer name]* |
| Prepared by | Omixly |
| Date | 31 December 2026 |
| Report version | 1.1 |
| Data | GEO [GSE183007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183007), "Multi-omics atlas of combinatorial abiotic stress responses in wheat", deposited by the National Research Council Canada; published as Da Ros et al. 2023, The Plant Journal 116:1118–1135 ([10.1111/tpj.16332](https://doi.org/10.1111/tpj.16332)) |

**How to read this report.** Section 1 gives the findings on one page. Sections 2 to 4 say where the data came from, what we did and how we checked the data. Sections 5 to 7 are the results: how many genes changed, which, and what they do. Section 8 lists the limits of the study and section 9 what we recommend next. Every technical term is explained the first time it is used and again in the glossary at the end. File names in `code font` refer to the delivered results folder.

---

## 1. Summary

**Each stress switches on its own protective programme. Salt, alone or with heat, also shuts down the light-harvesting genes of photosynthesis.**

Across 32 samples (8 treatments x 4 plants), between 785 and 5,405 genes changed per treatment compared with the control, out of 54,079 genes tested in the flag leaf.

- **Heat** switches on protein-protection genes (heat shock proteins and protein-folding helpers): 84 of the 237 tested genes annotated as heat-responsive. Fewer genes go down than up.
- **Drought** switches on the drought hormone (abscisic acid) programme and dehydrin protection proteins, and switches off defence against microbes.
- **Salt** mostly switches genes off: defence, salicylic acid signalling, oxidative-stress genes and the light-harvesting genes of photosynthesis (18 genes). It switches on cell-wall building and proline, a known salt protectant.
- **Combined stresses are not the sum of the parts.** Salt + heat changed 4,309 genes and all three stresses 5,405, against 785 to 2,028 for single stresses; 1,903 genes respond only to the triple stress. Under salt + heat and under all three stresses, more light-harvesting genes of photosynthesis are switched off than under salt alone (30 and 37 genes, against 18), which can cost yield. Salt + drought shows no such signal, and heat + drought only a weak one (5 genes, at the edge of significance).
- **37 core genes** change in every one of the seven treatments, always in the same direction and detectable in most plants: an oxidative-stress signature that includes HEAT-STRESS-ASSOCIATED 32, the chloroplast protease EGY3 and the transcription factor ERF112. They are candidate markers for general stress tolerance.

**What this means.** For single stresses, breeding or editing targets are the specific programmes (chaperones, ABA signalling, cell-wall genes). Where salt is present, alone or with heat, the targets include the genes that protect photosynthesis, which these plants switch off. Heat and drought together, the common field combination, did not switch off the light-harvesting genes in this experiment, although the original study measured photosynthesis falling with every stress added. For general stress tolerance, the 37 core genes are the starting point.

**Quality.** All 32 samples passed every check: 77 to 84% of reads were assigned to a gene and none was excluded. One design limit runs through the report: the four heat treatments were grown in a separate greenhouse, so heat effects include any difference between the two greenhouses (section 8).

---

## 2. The study and the data

The data come from a published greenhouse experiment (Da Ros et al. 2023, The Plant Journal) on the Canada Western Red Spring wheat variety Stettler, grown in a greenhouse at Agriculture and Agri-Food Canada and deposited in GEO by the National Research Council Canada as GSE183007. We re-analysed the raw sequencing reads from scratch with our own pipeline; the authors' own processed values were not used. The experimental details below are as recorded in GEO and in the paper's Methods.

**Treatments.** From spike initiation (five weeks after sowing) until maturity, pots were kept under one of eight treatments. Eight pots were grown per treatment and four were sequenced. Each pot held two plants; each sample is one pot, which this report calls a plant for short.

| Treatment | Code | Samples | How it was applied |
|---|---|---|---|
| Control | C | C1, C2, C4, C8 | 24/18 °C day/night, watered to 100% field capacity |
| Drought | D | D1, D4, D6, D8 | pots kept at 40% field capacity |
| Heat | H | H1, H2, H3, H4 | 30 °C from 9 am to 3 pm, in a second greenhouse |
| Salt | S | S1, S3, S5, S8 | salt water stepped up to 80 mM NaCl |
| Heat + drought | HD | HD3, HD4, HD7, HD8 | both; heat greenhouse |
| Salt + drought | SD | SD1, SD5, SD6, SD8 | both |
| Salt + heat | SH | SH2, SH3, SH4, SH8 | both; heat greenhouse |
| Salt + heat + drought | SHD | SHD4, SHD5, SHD6, SHD7 | all three; heat greenhouse |

**Tissue and sequencing.** The flag leaf (the top leaf, which feeds the grain) was sampled late in grain filling (GEO says during grain filling; the paper's Methods say at ripening, Feekes stage 11), so the data show the plant's settled state after weeks of stress, not its first reaction. RNA was sequenced on an Illumina HiSeq 2500 as paired-end reads: 24.3 to 40.5 million read pairs per sample as delivered (1,013 million in all), of which 23.6 to 39.6 million per sample (990 million) remained after cleaning.

**Reference.** Reads were assigned to genes of the wheat reference genome IWGSC RefSeq v1.0 with the Ensembl Plants release 63 annotation (120,744 genes, 146,597 transcripts). Gene IDs in the result tables are the standard `TraesCS` IDs for protein-coding genes and `ENSRNA` IDs for non-coding RNAs, and can be looked up directly in Ensembl Plants.

---

## 3. What we did

Every sample went through the same six steps, run as one pipeline, so the analysis is identical for all 32 and can be repeated exactly. Software versions are in `pipeline_info/versions.txt`.

1. **Clean the reads** (fastp 0.23.4). Adapter sequence and low-quality read ends were trimmed; 96 to 99% of reads were kept.
2. **Build a reference index** (Salmon 1.10.3). All wheat transcripts plus the whole genome as decoy sequence. Including the genome stops reads from outside genes being wrongly counted against a gene they resemble.
3. **Count reads per gene** (Salmon, selective alignment, sequence and GC bias correction). Each read was assigned to the transcripts it fits, shared between them in proportion to their estimated abundance; counts were summed per gene.
4. **Compare treatments** (DESeq2 1.42.0, R 4.3.3). For every gene, each treatment was compared with the control. A gene is called changed when its adjusted p-value is below 0.05 and its estimated change is at least 2-fold. The tables also give a *shrunk* fold change, which pulls the estimate back towards zero for genes with few reads so that noise does not look like a large effect; the 2-fold rule was applied to the plain estimate, so about 4 in 10 changed genes (38 to 50% per treatment) show less than 2-fold once shrunk. The shrunk value is the better measure of size, but rank genes by it only after removing those that fail the per-plant check (section 6): shrinkage does not remove genes whose change rests on one or two plants.
5. **Group changed genes by function.** Each list of changed genes was tested for over-represented Gene Ontology (GO) terms against the 45,406 of the 54,249 filtered genes that carry a GO annotation (84%), with a hypergeometric test and Benjamini-Hochberg correction across all GO terms (GO annotation from Ensembl Plants release 63). The report discusses the biological-process terms.
6. **Quality report** (MultiQC 1.35). All per-sample checks in one page: `multiqc/multiqc_report.html`.

Genes were kept for testing if they had at least 10 reads in at least 4 of the 32 samples: 54,249 of the 120,744 annotated genes passed this filter, and 54,079 of them received a p-value. DESeq2 gave no p-value to the other 170, in which one sample was an extreme outlier (Cook's distance); some of these are highly expressed. The run was restarted three times: once after a memory limit stopped the index build, and twice during counting of sample D6. Each restart repeats the interrupted step from the beginning, so the results are unaffected.

---

## 4. Data quality

**All 32 samples are usable and none was excluded.**

| Check | Result | What is good |
|---|---|---|
| Base quality before trimming | 91 to 94% of bases at Q30 | above 80% |
| Reads kept after trimming | 96 to 99% | above 90% |
| Duplicate reads | 9 to 26% | under 30% for RNA-seq |
| Reads assigned to a gene | 77 to 84% (median 79.8%) | above 70% for wheat with decoys |
| Genes tested | 54,079 | about half of wheat's genes are active in flag leaf |

![Figure 1. Reads assigned to a gene, per sample.](figures/mapping_rate.png)

*Figure 1. Share of reads assigned to a gene in each sample. Every sample is above the 70% line.*

**Sample map.** A principal component analysis (PCA) compresses the 54,000 gene values of each sample into two summary axes and places the samples on them; samples that look alike sit close together (figure 2). The first axis captures 30% of all the differences between samples (using the 2,000 most variable genes) and pulls most of the salt + heat and triple-stress samples to the left; two salt + heat plants (SH3, SH8) instead separate along the second axis (15%). Most single-stress plants sit close to the controls, and three of the four controls (C1, C2, C8) group tightly.

![Figure 2. Sample map (PCA) of the 32 samples coloured by treatment.](figures/pca.png)

*Figure 2. Sample map. Salt + heat and triple-stress samples sit apart; most single-stress plants sit near the controls. The pipeline's own `deseq2_salmon/pca.png` uses the 500 most variable genes, so its percentages differ (32% and 19%) and its first axis is mirrored: the same samples appear on the right there.*

**Replicate spread.** Replicates of the same treatment do not always sit together: H1 and H3 separate from H2 and H4, SH3 and SH8 from SH2 and SH4, and control C4 sits apart from the other controls (figure 3). The experiment records no sampling dates or blocks, so this most likely reflects plant-to-plant variation after weeks of stress in a greenhouse. The statistics take the spread into account: the test penalises genes whose four plants disagree, so inconsistent genes are less likely to pass, although a single very high plant can still carry a gene over the line (section 6 shows where this happened).

![Figure 3. Sample-to-sample distances.](figures/sample_distances.png)

*Figure 3. Distance between every pair of samples (darker = more similar), ordered by clustering. Controls C1, C2 and C8 group tightly, as do three of the four heat + drought plants (HD3, HD4, HD8) and three of the four triple-stress plants (SHD5, SHD6, SHD7). Salt + drought groups with one salt plant (S3), and the salt + heat plants split (SH3 with SH8, SH2 and SH4 apart).*

---

## 5. Genes that changed under each stress

**Salt + heat and the triple stress change by far the most genes (4,309 and 5,405); the other two pairs (1,889 and 1,926) change about as many as salt alone (2,028). Heat alone mostly switches genes on; salt alone mostly switches genes off.**

| Treatment vs control | Genes changed | Up | Down |
|---|---|---|---|
| Heat | 785 | 508 | 277 |
| Drought | 1,482 | 844 | 638 |
| Heat + drought | 1,889 | 948 | 941 |
| Salt + drought | 1,926 | 862 | 1,064 |
| Salt | 2,028 | 820 | 1,208 |
| Salt + heat | 4,309 | 2,581 | 1,728 |
| Salt + heat + drought | 5,405 | 2,433 | 2,972 |

![Figure 4. Genes changed per treatment.](figures/de_counts.png)

*Figure 4. Genes changed in each treatment compared with the control (adjusted p < 0.05 and at least 2-fold). Combined stresses in blue.*

**Shared and specific responses.** Of all genes that changed in any treatment, 4,324 changed in only one. For the three single stresses and the heat + drought and salt + drought pairs, 80 to 92% of the changed genes are shared with at least one other treatment; salt + heat shares 71% and the triple stress 65%. The largest specific sets belong to those two: 1,903 genes respond only to the triple stress and 1,234 only to salt + heat (figure 5). Combined stress is a response of its own, not the single responses added together. The specific lists are delivered in `deseq2_salmon/treatment_specific_genes.csv`.

![Figure 5. Genes specific to one treatment versus shared with others.](figures/shared_vs_specific.png)

*Figure 5. For each treatment, how many of its changed genes are specific to it and how many are shared with at least one other treatment.*

**The signature genes.** The genes with the strongest statistical evidence (smallest adjusted p) in each treatment match the known biology of that stress, which is the best check that the analysis is sound. Fold changes are the shrunk estimates; descriptions are from NCBI.

| Stress | Gene | Change | What it is |
|---|---|---|---|
| Heat | TraesCS1A02G285000, 1D02G284000, 1B02G294300 | 19 to 31x up | heat shock protein 70-4; the 1B gene has no description but sits at the matching position on chromosome 1B, so the A, B and D copies of one gene appear to respond alike |
| Heat | TraesCS2D02G276000 | 80x up | peptidyl-prolyl isomerase (a protein-folding helper) |
| Heat | TraesCS6B02G346700 | 22x up | 24.1 kDa mitochondrial small heat shock protein |
| Drought | TraesCS6B02G383600, 6D02G333100 | 77 to 89x up | dehydrin DHN3 (a drought-protection protein) |
| Drought | TraesCS6A02G350700 | 37x up | dehydrin WZY2 |
| Drought | TraesCS1D02G430700 | 9x down | beta-1,3-glucanase 13 (a PR-2 defence protein) |
| Salt | TraesCS1D02G430700, 1A02G422900 | 44 to 57x down | beta-1,3-glucanases (PR-2 defence proteins) |
| Salt | TraesCS1D02G271500 | 10x down | proline-rich receptor-like kinase PERK6 |
| Salt + drought | TraesCS6A02G271300 | 4x down | abscisic acid 8'-hydroxylase: the plant keeps its stress hormone high |
| Salt + heat | TraesCS1B02G139500 | 10x up | heat shock protein 70-15 |
| All three | TraesCS5B02G257000 | 120x up | chloroplast small heat shock protein |

![Figure 6. Heat vs control: every tested gene by fold change and confidence.](figures/volcano_heat.png)

*Figure 6. Heat vs control. Each dot is a gene; red = up, blue = down, grey = unchanged. The five genes with the strongest evidence (smallest adjusted p-value) are labelled.*

The full lists, one file per treatment, are in `deseq2_salmon/de_<treatment>_vs_control_significant.csv`; the top genes with descriptions are in `deseq2_salmon/top_genes_annotated.csv`.

---

## 6. Core stress genes shared by all treatments

**37 genes changed in all seven treatments, every one in the same direction and detectable in most plants: 15 up and 22 down.**

58 genes passed the statistical test in all three single stresses, and 44 of them in all seven treatments. We checked each of the 44 against the per-plant read counts: 7 fail the per-plant check in at least one treatment where they changed (fewer than 3 plants with 10 or more reads) and have fewer than 10 reads in every control plant, so their result there rests on one or two plants and they are not usable as markers. They are kept in the delivered table, flagged, and left out of the figure. The remaining 37 are the plant's general stress response, independent of which stress is applied, and the natural starting point for markers of overall stress tolerance.

| Gene | Change across the 7 treatments (shrunk) | What it is |
|---|---|---|
| TraesCS7B02G351000 | 2.9 to 39x up | HEAT-STRESS-ASSOCIATED 32 |
| TraesCS4D02G059000, 4B02G059500 | 1.6 to 27x up | zinc metalloprotease EGY3, chloroplast (protects photosynthesis under stress) |
| TraesCS3D02G024700 | 1.7 to 14x up | cytochrome P450 709B1 |
| TraesCS3B02G219500 | 1.8 to 8x up | CO2-response secreted protease |
| TraesCS2D02G564900 | 1.6 to 3x up | fructan 6-exohydrolase (sugar-reserve mobilisation) |
| TraesCS2D02G583100 | 2.2 to 22x down | cationic peroxidase SPC4 |
| TraesCS3A02G413700, 3D02G408100, 3D02G408000 | 2.0 to 25x down | BTB/POZ and TAZ domain protein 2 (a stress-signalling regulator) |
| TraesCS4B02G299600 | 1.9 to 10x down | ethylene-responsive transcription factor ERF112 |
| TraesCS6A02G271300 | 2.6 to 8x down | abscisic acid 8'-hydroxylase 1 (breaks down the stress hormone; switching it off keeps ABA high) |
| TraesCS3B02G152300 | 1.6 to 10x down | glutathione S-transferase 1 |
| TraesCS6D02G241900 | 2.1 to 8x down | REVEILLE 1 (a clock-controlled transcription factor) |
| TraesCS6D02G083200 | 1.5 to 10x down | L-aspartate oxidase, chloroplast |

The change varies by treatment, usually smallest under a single stress and largest under salt + heat with or without drought (31 of 37 genes), which figure 7 shows gene by gene. As a group, the core genes are enriched for responses to salicylic acid, hydrogen peroxide and reactive oxygen species (all three from the same 3 genes, the A and D copies of BTB/TAZ protein 2) and to oxidative stress (4 genes, adding peroxidase SPC4): an oxidative-stress signature, which fits a leaf under long-term stress of any kind. (This enrichment was run on all 44 core genes; a glutathione term found there rests on 3 genes, one of them flagged, and is not counted.) The full table, with the fold change in each treatment and the per-plant detection flag, is `deseq2_salmon/core_stress_genes.csv`.

![Figure 7. The 37 core genes across the seven treatments.](figures/core_genes_heatmap.png)

*Figure 7. Shrunk fold change (log2) of each core gene in each treatment. Red = up, blue = down, colour clipped at ±6; every gene keeps its direction across all seven.*

---

## 7. Biological processes behind each response

Gene Ontology (GO) enrichment asks which biological processes appear in a list of changed genes more often than they would in a random list of the same size. The table shows the strongest processes for each treatment (adjusted p < 0.05); the number in brackets is how many times more often than expected, followed by the number of genes behind it. Very high enrichments built on a handful of genes are the least stable numbers in this report.

| Treatment | Switched on | Switched off |
|---|---|---|
| Heat | response to heat (36x, 84 genes), protein folding and refolding (17 to 27x, 94 and 30 genes), response to hydrogen peroxide (32x, 25 genes) | light and far-red light signalling (49 to 58x, 5 genes each), cytokinin signalling (13x, 5 genes) |
| Drought | abscisic acid signalling (10x, 21 genes), protein dephosphorylation (8x, 29 genes), hormone responses (3x, 57 genes) | response to other organisms (3x, 63 genes), including defence against bacteria (3x, 31 genes); receptor kinase signalling (8x, 13 genes) |
| Salt | lignin and phenylpropanoid breakdown (23x, 9 genes), cold acclimation (26x, 8 genes), proline synthesis (25x, 4 genes), cell-wall biogenesis (4x, 12 genes), response to water deprivation (5x, 10 genes) | **photosynthesis, light harvesting (7 to 9x, 18 genes)**, response to other organisms (3x, 113 genes), including defence against oomycetes (7x, 28 genes) and bacteria (2.4x, 44 genes); salicylic acid response (11x, 17 genes), oxidative stress (4x, 35 genes) |
| Heat + drought | response to heat (22x, 93 genes), protein folding (10x, 98 genes), salt and osmotic stress responses (9 to 12x, 27 genes) | purine and amino acid transport |
| Salt + drought | lignin and phenylpropanoid metabolism (11 to 23x, 10 to 12 genes), protein dephosphorylation (5x, 20 genes), cold acclimation (18x, 6 genes) | salicylic acid response (12x, 16 genes), nitrate assimilation (28x, 8 genes), oxidative stress (5x, 32 genes) |
| Salt + heat | response to heat (8x, 93 genes), protein folding (4x, 104 genes), small-molecule catabolism (3x, 59 genes), response to salt (5x, 30 genes) | **photosynthesis, light harvesting (9 to 11x, 30 genes)**, amino acid transport (5x, 32 genes), sulfate assimilation (12x, 13 genes) |
| Salt + heat + drought | response to heat (8x, 81 genes), protein folding (4x, 88 genes), nucleosome assembly (5x, 26 genes), RNA modification (2x, 84 genes) | **photosynthesis, light harvesting (6 to 8x, 37 genes)**, salicylic acid and hormone responses (8x and 2x, 28 and 138 genes), detoxification (3x, 70 genes), response to ozone (12x, 14 genes) |

![Figure 8. Enriched biological processes for the three single stresses.](figures/go_dotplot.png)

*Figure 8. The strongest enriched processes among genes switched on (orange) and off (blue) under heat, drought and salt. Dot size = number of genes.*

Read across the rows, the pattern is: each single stress triggers a specific protective programme (chaperones for heat, abscisic acid for drought, cell wall and proline for salt). Drought and salt also switch off defence against disease; heat does not (no defence process is enriched among the genes it switches off). Salt alone, salt + heat and all three stresses switch off the light-harvesting genes of photosynthesis, the process that produces the plant's sugars (18, 30 and 37 genes); salt + drought does not, and heat + drought only weakly (5 genes, adjusted p 0.05). Full tables, one per list, are in `deseq2_salmon/go_enrichment/`.

---

**Comparison with the original study.** Da Ros et al. 2023 analysed the same 32 samples with the same test and cut-offs (DESeq2, at least 2-fold, false discovery rate below 5%), counted with a different pipeline. The main results agree:

- **The combined stresses with salt and heat respond most.** Genes changed only under the triple stress: 1,852 theirs, 1,903 ours. Only under salt + heat: 734 theirs, 1,234 ours. Only under heat + drought: 290 theirs, 233 ours. Only under salt + drought: 299 theirs, 154 ours. In both analyses the triple stress and salt + heat have by far the most genes of their own.
- **Genes shared by every treatment of one kind**, counted as changed in all of them and in no other treatment: all drought treatments 6 theirs, 8 ours; all heat treatments 186 and 215; all salt treatments 170 and 182.
- **The core set.** They report 31 genes changed in all seven treatments (ours: 44, 37 after the per-plant check), about half of them switched off, including the same ERF transcription factor (TraesCS4B02G299600, ERF112 here) and MYB-related gene (TraesCS6D02G241900, REVEILLE 1 here), which they name as top candidates, and three BTB-TAZ domain genes, as in our core set.
- **Salicylic acid.** They measured salicylic acid itself rising under stress, highest under the combined stresses, while the salicylic-acid response genes go down in our salt, salt + drought and triple-stress lists. The two are different measurements and need not conflict.

## 8. Caveats

- **Heat and greenhouse are confounded.** The four heat treatments (H, HD, SH, SHD) were grown in a second greenhouse; the others in the first. No control was grown in the heat greenhouse, so "heat vs control" includes any difference between the two houses (light, humidity, handling). The heat signature itself (heat shock proteins, protein folding) is unmistakably heat, but smaller heat-only changes should be read with this in mind.
- **Four replicate pots per treatment, with visible spread.** Four replicates is the usual minimum. The gene lists are reliable for the strong, consistent changes; a gene near the 2-fold or p = 0.05 line in one treatment may move in or out of the list with a repeat experiment.
- **Genes with no reads in the control.** When a gene has zero reads in all four controls and reads in only one or two stressed plants, the test can still call it significant with an extreme fold change (typically log2 12 to 22). Such results are unreliable; we flag them in the core-gene table and recommend a per-plant count check before any such gene is followed up.
- **One variety, one tissue, one time point.** Stettler flag leaf during grain filling. Other varieties, roots, or earlier time points can respond differently; this dataset describes the settled state, not the first days of stress.
- **GO annotations are transferred.** Most wheat GO terms are assigned by similarity to genes in other plants. A term such as "defence response to oomycetes" means the genes resemble known defence genes, not that any disease was present.
- **Our counts differ from the authors'** because the counting differs: they trimmed with Trimmomatic and counted with RSEM (aligned with STAR, according to GEO) on IWGSC v1.0 gene models including low-confidence genes, while we used fastp and Salmon with decoys on the Ensembl Plants release 63 annotation. The conclusions agree (see the comparison in section 7); individual numbers do not match exactly.

---

## 9. Recommended next steps

1. **Validate the core genes.** Measure a panel of the 37 core genes (starting with HEAT-STRESS-ASSOCIATED 32, EGY3, ERF112 and ABA 8'-hydroxylase) by qPCR in an independent stress experiment; genes that respond in a second variety are the strongest candidates for a general stress-tolerance marker set.
2. **Work on the combined-stress lists** (`treatment_specific_genes.csv`). 1,903 genes respond only to the triple stress and 1,234 only to salt + heat; among them are the genes that protect, or fail to protect, photosynthesis when stresses combine.
3. **Rank the transcription factors** (ERF, WRKY, NAC, HSF families) by how many treatments they respond in; these are the usual targets for breeding or editing.
4. **Cross-check with the GWAS loci** from the companion wheat field study: genes near the heading-date and canopy-temperature loci can be looked up in these lists to see whether they respond to heat or drought in the leaf.
5. **If a repeat experiment is planned:** grow a control set in each greenhouse, and record sampling date and bench position per pot, so these can be included in the statistics.

---

## 10. Files delivered

All files open in Excel or any text editor. Gene IDs are IWGSC `TraesCS` IDs (and `ENSRNA` for non-coding RNAs); treatment names in file names are `heat`, `drought`, `salt`, `heat_drought`, `salt_drought`, `salt_heat`, `salt_heat_drought`.

| File | What it holds |
|---|---|
| `deseq2_salmon/de_summary.csv` | genes up and down per treatment |
| `deseq2_salmon/de_<treatment>_vs_control_significant.csv` | the changed genes for that treatment: fold change (plain and shrunk), p-value, adjusted p-value |
| `deseq2_salmon/de_<treatment>_vs_control.csv` | the same for every tested gene |
| `deseq2_salmon/top_genes_annotated.csv` | the genes with the smallest adjusted p per treatment, with their descriptions; some rest on one or two plants (for example TraesCS3B02G336300 under drought), so check their per-plant counts in `counts_raw.csv` before use |
| `deseq2_salmon/core_stress_genes.csv` | the 44 genes changed in every treatment, with the shrunk log2 fold change in each treatment (`log2FC_*` columns), descriptions and the per-plant detection flag (37 pass) |
| `deseq2_salmon/treatment_specific_genes.csv` | the genes that changed in exactly one treatment, by treatment |
| `deseq2_salmon/go_enrichment/go_summary.csv` | enriched processes per gene list, one line per list |
| `deseq2_salmon/go_enrichment/go_<treatment>_vs_control_up.csv` (and `_down.csv`) | the full enrichment table for that list |
| `deseq2_salmon/go_enrichment/go_core_all_contrasts.csv`, `core_genes.csv` | enrichment for the core set, and the core set as found by the pipeline |
| `deseq2_salmon/counts_raw.csv`, `counts_normalized.csv`, `gene_tpm.csv` | read counts and TPM per gene and sample, for further analysis |
| `deseq2_salmon/pca.png`, `sample_distances.png` | the sample map and distance heatmap as produced by the pipeline |
| `deseq2_salmon/volcano_<treatment>_vs_control.png`, `ma_<treatment>_vs_control.png` | one plot per treatment |
| `multiqc/multiqc_report.html` | the quality report for all 32 samples |
| `pipeline_info/versions.txt`, `salmon_index.json`, `samplesheet.csv` | software versions, index build record and the sample sheet, for the Methods section |
| `logs/` | the log of every step |
| `report/figures/` | the figures in this report, with the script that makes them |

---

## Glossary

| Term | Meaning |
|---|---|
| RNA-seq | Sequencing the RNA copies of genes to measure how active each gene is |
| Read | One short piece of sequence from the machine, 100 to 150 letters; reads come in pairs, one from each end of a fragment |
| Reads assigned (mapping rate) | The share of reads matched to a gene; the rest come from outside genes or could not be placed |
| Count | The number of reads from one gene in one sample; the raw measure of activity (`counts_raw.csv`) |
| TPM | Transcripts per million: counts scaled so that samples can be compared (`gene_tpm.csv`) |
| Fold change | How much a gene's activity changed: 2x = doubled; log2 fold change 1 = 2x, 2 = 4x, 10 = about 1,000x |
| Shrunk fold change | A fold change pulled back towards zero when the gene has few reads, so that noise does not look like a large effect |
| Adjusted p-value | The p-value corrected for testing about 54,000 genes at once; below 0.05 counts as significant |
| Replicate | One sample of a treatment: one pot of two plants; four were sequenced per treatment |
| PCA, sample map | A plot that places samples by their overall similarity |
| Decoy | Genome sequence added to the index so that reads from outside genes are recognised and set aside |
| GO term, enrichment | A labelled biological process; enrichment tests whether a gene list holds more of it than a random list would |
| Core genes | Genes changed in every treatment, in the same direction |
| Homoeologs | The A, B and D copies of a gene in bread wheat, from its three ancestral genomes |
| PR protein | Pathogenesis-related protein: part of the plant's defence against disease |
