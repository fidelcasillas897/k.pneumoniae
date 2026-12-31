RtT sequence variation and tRNA contexts in Klebsiella pneumoniae
================

- [Study panels](#study-panels)
- [Contexts of the primary variants](#contexts-of-the-primary-variants)
- [Pairwise identity and predicted folding
  profiles](#pairwise-identity-and-predicted-folding-profiles)
- [Sensitivity to distance
  thresholds](#sensitivity-to-distance-thresholds)
- [Software used to render this
  report](#software-used-to-render-this-report)

This report checks selected results of manuscript V3.4 from the
[supplementary tables](README.md). It uses archived observations and
predictions. It does not reconstruct the genomic annotations, alignment,
tree or RNA folds.

``` r
knitr::opts_chunk$set(error = FALSE, collapse = TRUE)
read_table <- function(name) {
  read.csv(file.path("data", name), stringsAsFactors = FALSE,
           check.names = FALSE, fileEncoding = "UTF-8")
}
copies <- read_table("S2a_copies.csv")
clusters <- read_table("S2b_clusters.csv")
pairs <- read_table("S4_comparisons.csv")
grid <- read_table("S6_sensitivity.csv")
st <- read_table("S7b_assembly.csv")
n_distinct <- function(x) length(unique(x))
```

## Study panels

The expanded panel includes all primary assemblies. Each panel uses its
own variant identifiers.

``` r
x <- subset(copies, primary_47 == "yes")
y <- subset(clusters, primary_47 == "yes")
counts <- function(d, id) {
  c(Assemblies = n_distinct(d$assembly_accession), Copies = nrow(d),
    Clusters = n_distinct(d$cluster_id), Variants = n_distinct(id))
}
panels <- rbind(Primary = counts(x, x$variant_47),
                Expanded = counts(copies, copies$variant_50))
stopifnot(all(panels[1, ] == c(47, 325, 152, 60)),
          all(panels[2, ] == c(50, 342, 158, 64)),
          setequal(x$cluster_id, y$cluster_id),
          setequal(st$assembly_accession, x$assembly_accession),
          n_distinct(st$mlst_sequence_type) == 23)
knitr::kable(panels)
```

|          | Assemblies | Copies | Clusters | Variants |
|:---------|-----------:|-------:|---------:|---------:|
| Primary  |         47 |    325 |      152 |       60 |
| Expanded |         50 |    342 |      158 |       64 |

## Contexts of the primary variants

The same chromosome may contribute to several rows. Each sequence
variant is counted once per context.

``` r
by_context <- split(x, x$context)
context_counts <- t(vapply(by_context, function(d) {
  counts(d, d$variant_47)
}, numeric(4)))
colnames(context_counts) <- colnames(panels)
contexts_per_variant <- tapply(x$context, x$variant_47, n_distinct)
contexts_per_chr <- tapply(x$context, x$assembly_accession, n_distinct)
stopifnot(all(contexts_per_variant == 1), sum(contexts_per_chr > 1) == 46)
knitr::kable(context_counts)
```

|         | Assemblies | Copies | Clusters | Variants |
|:--------|-----------:|-------:|---------:|---------:|
| Lys+Val |         20 |     28 |       22 |       10 |
| Pro     |         33 |     43 |       33 |        9 |
| Ser     |         43 |     69 |       50 |       10 |
| Tyr     |         47 |    185 |       47 |       31 |

Of the primary chromosomes, **46** carried multiple contexts. **0**
distinct variants appeared in more than one context.

## Pairwise identity and predicted folding profiles

Each comparison uses two distinct variants. Pairs sharing a variant are
statistically dependent. Distances measure differences in predicted
pairing depth over normalized sequence length.

``` r
key <- with(pairs, paste(pmin(variant_a, variant_b),
                          pmax(variant_a, variant_b), sep = "/"))
stopifnot(n_distinct(key) == choose(60, 2), !anyDuplicated(key),
          all(pairs$variant_a != pairs$variant_b),
          setequal(c(pairs$variant_a, pairs$variant_b), x$variant_47))
summarize_pairs <- function(d) {
  z <- d$pairwise_identity_pct
  c(Pairs = nrow(d), Min_pct = min(z), Median_pct = median(z),
    Max_pct = max(z), Median_MFE_distance = median(d$distance_MFE))
}
results <- rbind(Within = summarize_pairs(subset(pairs, context_comparison == "within")),
                 Between = summarize_pairs(subset(pairs, context_comparison == "between")))
stopifnot(sum(results[, "Pairs"]) == nrow(pairs))
knitr::kable(results, digits = 2)
```

|         | Pairs | Min_pct | Median_pct | Max_pct | Median_MFE_distance |
|:--------|------:|--------:|-----------:|--------:|--------------------:|
| Within  |   591 |   77.70 |      94.96 |   99.28 |                2.14 |
| Between |  1179 |   37.58 |      54.11 |   67.65 |                4.54 |

The minimum within-context identity exceeded the maximum between-context
identity by **10.05 percentage points**. Differences in predicted
profiles alone cannot establish functional differences.

## Sensitivity to distance thresholds

At a fixed 2,000 bp tRNA window, changes in cluster counts can be
compared with the number of copies that changed context relative to the
reference setting. See [Figure S1](figures/Figure_S1.pdf).

``` r
stopifnot(nrow(grid) == 450, all(table(grid$panel_size) == 225),
          !anyDuplicated(grid[c("panel_size","max_gap_bp","window_bp")]))
w <- subset(grid, panel_size == 47 & window_bp == 2000)
stopifnot(nrow(w) == 15, all(w$copies_changed_context == 0))
knitr::kable(w[c("max_gap_bp", "clusters", "copies_changed_context")],
             row.names = FALSE)
```

| max_gap_bp | clusters | copies_changed_context |
|-----------:|---------:|-----------------------:|
|         50 |      205 |                      0 |
|        100 |      199 |                      0 |
|        200 |      154 |                      0 |
|        250 |      154 |                      0 |
|        275 |      154 |                      0 |
|        276 |      152 |                      0 |
|        500 |      152 |                      0 |
|        750 |      152 |                      0 |
|       1000 |      152 |                      0 |
|       1500 |      152 |                      0 |
|       2000 |      152 |                      0 |
|       2945 |      152 |                      0 |
|       2946 |      150 |                      0 |
|       3000 |      150 |                      0 |
|       5000 |      148 |                      0 |

## Software used to render this report

``` r
sessionInfo()
## R version 4.5.0 (2025-04-11)
## Platform: x86_64-pc-linux-gnu
## Running under: Debian GNU/Linux 13 (trixie)
## 
## Matrix products: default
## BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.1 
## LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.1;  LAPACK version 3.12.0
## 
## locale:
##  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
##  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
##  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
## [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
## 
## time zone: America/Mexico_City
## tzcode source: system (glibc)
## 
## attached base packages:
## [1] stats     graphics  grDevices utils     datasets  methods   base     
## 
## loaded via a namespace (and not attached):
##  [1] compiler_4.5.0    fastmap_1.2.0     cli_3.6.4         tools_4.5.0      
##  [5] htmltools_0.5.8.1 yaml_2.3.10       rmarkdown_2.29    knitr_1.50       
##  [9] xfun_0.51         digest_0.6.37     rlang_1.1.5       evaluate_1.0.3
```
