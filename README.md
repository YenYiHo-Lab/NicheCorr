# NicheCorr

<!-- badges: start -->
[![R-CMD-check](https://github.com/YenYiHo-Lab/NicheCorr/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/YenYiHo-Lab/NicheCorr/actions/workflows/R-CMD-check.yaml)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
<!-- badges: end -->

**NicheCorr: Identifying Niche-Specific Differential Gene Co-Expression in Spatial Transcriptomics**

This repository contains the `NicheCorr` R package.

## What question does NicheCorr answer?

Cells are shaped by their neighbors. A tumor cell surrounded by T cells may run
different gene programs from a tumor cell with no T cells nearby. These changes
do not always appear as a gene going up or down; often two genes that rise and fall together **become more or less coordinated**. Methods that only
compare average expression miss this.

NicheCorr asks: **within one cell type, does the co-expression of two genes
change depending on which cells are nearby?**

**Example.** For every tumor cell, NicheCorr measures the local abundance of
T cells in its neighborhood (its *niche*), giving more weight to T cells that
are closer. It then estimates how the correlation between two genes in tumor
cells changes as T-cell abundance increases or decreases. 

## What NicheCorr can do

- **Correlation along the niche.** For any gene pair, estimate a smooth curve of
  their correlation against the niche and test whether it changes. The niche can
  be the local abundance of a neighboring cell type (e.g. T cells, fibroblasts)
  or the local expression of a gene in neighboring cells.
- **Co-expression, not just expression level.** NicheCorr models each gene's
  average expression along the niche at the same time, so two genes that both
  simply rise near T cells are not mistaken for a change in co-expression.
- **Compare subgroups in one model.** Fit several subtypes of the same cell type
  together and test whether their niche responses differ. 
- **Link changes to signaling.** Genes whose co-expression shifts most are scored
  against ligand–target networks to suggest which ligands from the
  neighboring cells may drive the changes.
- **Scale to the whole transcriptome.** A fast approximation prioritizes gene pairs
  in larger gene panels, and the full model is then fitted to the most promising
  ones.

> Yang S, Ho Y-Y, Fan D. NicheCorr: Identifying Niche-Specific Differential
> Gene Co-Expression in Spatial Transcriptomics. *Manuscript in preparation.*

## Installation of NicheCorr

```r
# install.packages("devtools")
devtools::install_github("YenYiHo-Lab/NicheCorr", build_vignettes = TRUE)

install.packages("GJRM")
# Optional: fast neighbour search and sparse eigen-decomposition for large tissues,
# and network plotting
install.packages(c("RANN", "RSpectra", "igraph"))
```

NicheCorr contains compiled C++ code, so a compiler is needed (Rtools on
Windows, Xcode command-line tools on macOS). It has been tested with R 4.3.

## Overview of NicheCorr

<details>
<summary><b>Background</b></summary>

Most spatial methods ask whether the *mean* expression of a gene changes
across tissue regions or niches. Cell-cell signaling can also
change how genes *co-vary* inside a cell without changing their average
levels. Existing co-expression methods either estimate one global network,
test for correlation differences between predefined regions, or ignore space.
NicheCorr models co-expression as a continuous, nonlinear function of the
spatial niche, separately from mean expression, so that changes in
correlation are not confounded by changes in expression level.

The counts of a gene pair in cell *i* follow a Gaussian copula with negative
binomial margins. Both the Fisher-transformed copula correlation and the log
means are penalized-spline functions of a cell-level covariate *x<sub>i</sub>*,
with Moran eigenvector maps (MEMs) adjusting for broad-scale spatial
autocorrelation:

<p align="center">
arctanh ρ<sub>i</sub>(g<sub>1</sub>,g<sub>2</sub>) = β<sub>ρ</sub> + s<sub>ρ</sub>(x<sub>i</sub>) + m<sub>i</sub><sup>T</sup>ψ<sub>ρ</sub>,
&nbsp;&nbsp;&nbsp;
log μ<sub>i,g</sub> = β<sub>μ,g</sub> + s<sub>μ,g</sub>(x<sub>i</sub>) + m<sub>i</sub><sup>T</sup>ψ<sub>μ,g</sub>
</p>

</details>

<details>
<summary><b>Main functionalities of NicheCorr</b></summary>

- Construct the **effective niche** of every cell with a Gaussian kernel and
  choose the **kernel bandwidth** by cosine distance (`nc_effective_niche()`,
  `nc_select_bandwidth()`).
- Use the **local expression of a third gene** in neighboring cells as the
  covariate, to link co-expression changes to candidate mediators such as
  ligands (`nc_thirdgene()`).
- Build and select **Moran eigenvector maps** for spatial adjustment
  (`nc_mem()`, `nc_select_mem()`).
- **Test** whether a gene pair's correlation varies with the niche, and
  estimate the **correlation curve** with confidence bands (`nc_fit()`,
  `nc_rho_curve()`).
- **Compare subtypes**: test whether the niche-dependent correlation
  trajectory differs between groups of index cells and quantify the
  divergence (`nc_fit(group = )`, `nc_group_divergence()`).
- **Screen genome-wide** with a closed-form first-order approximation: a
  score test and Demmler-Reinsch correlation curves at about 0.15 ms per pair
  (`nc_screen()`).
- Run many pairs in parallel with Benjamini-Hochberg control
  (`nc_fit_pairs()`).
- Build **niche-dependent co-expression networks** and prioritize
  **ligand-receptor** interactions from NicheCorr statistics
  (`nc_network()`, `nc_gene_stats()`, `nc_ligand_activity()`,
  `nc_niche_lr()`).
- **Simulate** data from the model and reproduce the manuscript's simulation
  designs (`nc_simulate_pair()`, `nc_simulate_genes()`), and run the binned
  Pearson permutation comparator (`nc_binned_perm_test()`).

</details>

<details>
<summary><b>Inputs and outputs</b></summary>

**Inputs**: cell coordinates, cell-type labels, and a raw count matrix
(cells x genes) for the index cells. Optional: a subtype label for the index
cells, and expression of candidate third genes in niche cells.

**Outputs**: per gene pair, a test statistic, degrees of freedom, p-value and
BH-adjusted p-value, ΔAIC, the estimated correlation curve along the niche
(per group), its range or between-group divergence; gene-level statistics,
co-expression networks and ranked ligand-receptor pairs.

</details>

![](man/figures/overview.png)

### Two estimation engines

`nc_fit(engine = "native")` uses NicheCorr's
own implementation of the joint penalized likelihood. The genome-wide
screen (`nc_screen()`) is NicheCorr's own closed-form method and does not use
either. See `vignette("model", package = "NicheCorr")`.

`nc_fit(engine = "gjrm")` fits with GJRM (Marra and Radice).

## Learning to use NicheCorr

The following vignettes explain the main functionalities.

**Basic analysis**

- [Getting started: niche-dependent co-expression in one cell type](vignettes/getting_started.Rmd):
  `vignette("getting_started", package = "NicheCorr")`

**Follow-up analyses**

- [Comparing niche-dependent co-expression between cell subtypes](vignettes/multigroup.Rmd):
  `vignette("multigroup", package = "NicheCorr")`
- [Third-gene modulation: linking co-expression to niche-cell genes](vignettes/thirdgene.Rmd):
  `vignette("thirdgene", package = "NicheCorr")`

**Genome-wide analysis**

- [Genome-wide screening with the closed-form approximation](vignettes/genome_wide.Rmd):
  `vignette("genome_wide", package = "NicheCorr")`

**Model, parameters and simulations**

- [The NicheCorr model and its estimation engines](vignettes/model.Rmd):
  `vignette("model", package = "NicheCorr")`
- [Selecting tuning parameters: bandwidth, MEMs, basis size, bins](vignettes/parameter_selection.Rmd):
  `vignette("parameter_selection", package = "NicheCorr")`
- [Reproducing the simulation studies](vignettes/simulations.Rmd):
  `vignette("simulations", package = "NicheCorr")`

## Quick start

```r
library(NicheCorr)

# coords: cells x 2; cell_type: labels; counts: tumor cells x genes (raw counts)
bw  <- nc_select_bandwidth(coords, cell_type, sigmas = c(25, 50, 100, 200, 400),
                           index = cell_type == "tumor")
E   <- nc_effective_niche(coords, cell_type, sigma = bw$sigma,
                          index = cell_type == "tumor")
mem <- nc_mem(coords[cell_type == "tumor", ], k = 6)

fit <- nc_fit(counts[, "HSPB1"], counts[, "SELENOP"], x = E[, "T cells"],
              mem = mem[, 1:3], genes = c("HSPB1", "SELENOP"))
fit
plot_rho_curve(fit)

res <- nc_fit_pairs(counts, x = E[, "T cells"], mem = mem[, 1:3], cores = 8)
subset(res, p.adjust < 0.05)
```
