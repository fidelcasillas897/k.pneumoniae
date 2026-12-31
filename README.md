# RtT sequence variants are associated with distinct tRNA gene neighborhoods in *Klebsiella pneumoniae*

This repository accompanies manuscript V3.4. It contains the supplementary tables in CSV format, two supplementary figures and Python scripts to check key results and reproduce Figure S2.

## Reproducible R Markdown report

[Read the rendered report](RtT_analysis.md) or [inspect the R Markdown source](RtT_analysis.Rmd). The report recalculates panel sizes, context counts, pairwise summaries and the sensitivity table at a fixed window from the supplied CSVs. Software versions are recorded at the end.

Open `RtT.Rproj` in RStudio. Install the packages once in the R console and render from the project root.

```r
install.packages(c("knitr", "rmarkdown"))
rmarkdown::render("RtT_analysis.Rmd")
```

The output is `RtT_analysis.md`. Include both the source and the rendered report when sharing changes. The Python checks and figure script can be run separately.

## Study overview

The primary analysis covered **47 chromosomes from 23 multilocus sequence types (STs)**. The 325 annotated RtT copies formed 152 clusters and represented 60 distinct nucleotide sequences. Each variant occurred in a single tRNA context, even though 46 chromosomes carried more than one context.

| tRNA context | Chromosomes | Clusters | Copies | Distinct variants |
|---|---:|---:|---:|---:|
| Tyr | 47 | 47 | 185 | 31 |
| Ser | 43 | 50 | 69 | 10 |
| Pro | 33 | 33 | 43 | 9 |
| Lys + Val | 20 | 22 | 28 | 10 |

Chromosomes can contribute to multiple rows. A variant is a distinct strand-oriented RtT sequence. An ST describes the bacterial isolate's multilocus profile.

## Start here

- To compare two chromosomes of the same ST, filter [Table S7b](data/S7b_assembly.csv) to ST15. The two assemblies have the same three contexts but differ by one Tyr-associated copy.
- To explore sensitivity, open [Figure S1](figures/Figure_S1.pdf) and filter [Table S6](data/S6_sensitivity.csv) to panel_size = 47 and window_bp = 2000. Cluster counts vary from 148 to 205 while copies_changed_context stays at zero.
- To interpret the folding distance, see [Figure S2](figures/Figure_S2.pdf). The example compares A01 and A02 using the area between predicted pairing-depth profiles scaled to the same relative sequence length. This distance does not measure the fraction of identical base pairs.

## Supplementary tables

The CSV files correspond to the data sheets in the accompanying Excel workbook. Row counts exclude headers.

| Table | Contents | Rows |
|---|---|---:|
| [S1](data/S1_assemblies.csv) | Assembly inventory | 50 |
| [S2a](data/S2a_copies.csv) | RtT copies | 342 |
| [S2b](data/S2b_clusters.csv) | RtT clusters | 158 |
| [S2c](data/S2c_spacers.csv) | Inter-copy spacers | 184 |
| [S2d](data/S2d_variants.csv) | Variant identifiers | 64 |
| [S3a](data/S3a_folding.csv) | Folding predictions | 60 |
| [S3b](data/S3b_profiles.csv) | Positional profiles | 8,046 |
| [S4](data/S4_comparisons.csv) | Pairwise comparisons | 1,770 |
| [S5a](data/S5a_alignment.csv) | Alignment conservation | 158 |
| [S5b](data/S5b_pairs.csv) | Consensus pairing | 11 |
| [S6](data/S6_sensitivity.csv) | Threshold sensitivity | 450 |
| [S7a](data/S7a_ST.csv) | Contexts by sequence type | 23 |
| [S7b](data/S7b_assembly.csv) | Copy counts by assembly | 47 |
| [S8](data/S8_distribution.csv) | Context and variant prevalence | 4 |
| [S9](data/S9_lengths.csv) | Lengths of distinct variants | 9 |
| [S10a](data/S10a_summary.csv) | Profile distances | 12 |
| [S10b](data/S10b_permutation.csv) | Permutation tests | 3 |
| [S10c](data/S10c_omit.csv) | Context omission | 12 |

## Reading the data

- **Panels.** S1 and S2 include the expanded set of 50 assemblies (342 copies, 158 clusters, 64 variants). It includes the primary 47 plus three records flagged in S1. The panels overlap. Use primary_47 = yes in S2a and S2b for the main analysis. Use the S2d crosswalk to translate variant identifiers between panels. S6 reports both panels. S3–S5 and S7–S10 describe the primary panel.
- **Identifiers.** Join S1 to S2a by assembly_accession, S2a to S2b by cluster_id and primary copies to S3a by the primary variant identifier. Treat blank values as missing or inapplicable. A numeric zero is an observed value.
- **Distances.** Consecutive same-strand copies on a replicon were grouped if at most 1,000 bases separated them. An isolated copy formed a singleton cluster. The context includes tRNA types inside the cluster span or within 2,000 bp of either edge. An internal tRNA has zero distance to the cluster even if separated from both copies. In S2b, min_copy_gap_bp and max_copy_gap_bp summarize distances from individual copies to their nearest tRNA. S2c reports distances between copies.
- **Sensitivity.** S6 crosses 15 maximum gaps with 15 tRNA windows per panel. Each row compares one setting with the reference for that panel. The 450 rows are parameter evaluations on two nested panels.
- **Sequence and folding.** S4 contains each unordered pair of distinct variants once. Median nucleotide identity was 94.96% within contexts (591 pairs) and 54.11% between contexts (1,179 pairs). Median minimum free energy (MFE) profile distances were 2.14 and 4.54, respectively. The distance distributions overlap. Computed folds do not establish mature RNA structure or function in vivo.

## Run locally

Use Python 3.10 or later from the repository root. The table checks use only the standard library.

```bash
python scripts/check_tables.py
```

To regenerate Figure S2 from the positional profiles in S3b and compare the example distance with S4, run

```bash
python -m pip install -r requirements.txt
python scripts/figure_s2.py
```

The figure files are written to `generated/`. The supplied PDFs remain unchanged. The file `SHA256SUMS` lists checksums of the distributed tables, figures, scripts and dependency list. The checksums in S1 refer separately to the original GenBank annotation files.

## Scope and provenance

The tables consolidate archived annotations, sensitivity results and folding summaries for this manuscript. Assembly status reflects the archived snapshot. Versioned RefSeq accessions are listed in S1. The study used the [Institut Pasteur typing scheme](https://bigsdb.pasteur.fr/klebsiella/).

This is a derived-data release. It excludes the source genome files, raw sequences, upstream analysis pipeline, chromosomal alignment and tree files. The scripts check selected reported results and illustrate the distance calculation. They do not rerun genome annotation, phylogenetic inference, folding predictions or permutation tests.
