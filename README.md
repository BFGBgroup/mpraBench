# mpraBench

Benchmark harness for allelic-effect tests on massively parallel reporter assay (MPRA) data.

It runs 15 method wrappers (28 method variants) on one common data format, and builds the benchmark tests:

| Test | What it is |
|---|---|
| `real` | the data as measured |
| `null1` | ref barcodes of each variant split at random into two fake alleles (barcode level only) |
| `null2` | every ref count split binomially (p = 1/2) into two copies with the same barcodes |
| `spike`, `spike1` | 20% of variants get an allelic effect drawn from published effects (on `null2` / `null1`) |
| `spike0`, `spikeL1`–`spikeL4`, `spikeP` | zero effect, fixed effects 0.25 / 0.5 / 1 / 2, effect on half of the barcodes |
| `dnaimb` | library imbalance between alleles |
| `null1_bcf`, `null1_orm`, `spike1_bcf`, `spike1_orm` | low-coverage and outlier-barcode filtering |
| `halfA`, `halfB` | disjoint barcode halves of the real data |

Methods: `mpralm`, `mpralm_dnapool`, `BCalm`, `MPRAnalyze_full`, `MPRAnalyze_fullb`, `MPRAnalyze_scale`, `atMPRA` (6 tests, downsampled),
`atMPRAall` (6 tests, all barcodes), `MPRAmodel` (DESeq2 and t-test paths, each with an active-element filter), `keju`, `fisher`,
`lm_logratio`, `lmm`, `limma_unw`, `lm_empirical`. Each wrapper follows the package's own manual; the packages of a method are installed when it first runs.

## Installation

```r
install.packages("remotes")
remotes::install_github("BFGBgroup/mpraBench")
```

This one command is enough. mpraBench only needs `data.table` to install. The packages of the methods (`mpra`, `limma`,
`lmerTest`, `MPRAnalyze`, `DESeq2`, `atMPRA` and what they depend on) are installed by mpraBench the first time a method
needs them, so nothing has to be installed by hand:

- they go into a library of mpraBench's own, and packages you already have are not changed;
- packages you already have are used if they are complete and recent enough;
- several CRAN and Bioconductor mirrors are tried in turn; the Bioconductor release is the one you already use, or the one that matches your R version;
- Windows and macOS use ready-made binaries, so no compiler is needed;
- `QuASAR` and `atMPRA`, which are only on GitHub, are shipped with mpraBench (see `inst/pkgs/README.md`).

To install all of them at once, for example before working offline, run `mpraBench::mb_setup()`.

Without access to GitHub, download the source package and install it with
`install.packages("mpraBench_0.3.4.tar.gz", repos = NULL, type = "source")` (needs `data.table`).

`BCalm` and `keju` are only needed to rerun the full benchmark. The guide does not use them, and they are installed from
their own GitHub pages (`keju` also needs CmdStan).

## Data format

`S$d`: a data.table with one row per barcode: `cid` (variant), `allele` (`"ref"` / `"alt"`), `bc`, `dna_1..K`, `rna_1..K`.
`S$meta`: `nrep` (K) and `level` (`"barcode"` or `"oligo"`).

## Use

```r
library(mpraBench)
S <- mb_toy_data()
ctx <- mb_prepare(S, nsub = 40, cal_lfc = abs(rnorm(500, 0.6, 0.3)), out_dir = "out/toy")
res <- mb_run(ctx, c("fisher", "lm_logratio", "lm_empirical"), tests = c("real", "null1", "spike1"))
```

## Test data

Two public datasets ship with the package (2,000 variants each, the variants sampled in the benchmark):

| Call | Data | Source |
|---|---|---|
| `mb_example_data("barcode")` | barcode-level counts | Ulirsch et al. 2016, red blood cell trait MPRA in K562 cells (GEO GSE87711) |
| `mb_example_data("oligo")` | counts summed per oligo | Tewhey et al. 2016, MPRA in HepG2 cells (GEO GSE75661) |

```r
library(mpraBench)
S <- mb_example_data("oligo")
mb_recommend(S)                              # branch and recommended methods
g <- mb_guide(S, out_dir = "out/example")    # null check, spike-in check, calls
g
mb_plot(g, "null", "null.png")               # one command, one plot: saved to null.png and shown on screen
mb_plot(g, "spike", "spike.png")
mb_plot(g, "qq", "qq.png")
mb_plot(g, "effect", "effect.png")
mb_plot(g, "pvalue", "pvalue.png")
mb_plot(g, "map", "map.png")
mb_plot(g, "coverage", "coverage.png")
mb_plot_all(g, "plots", "oligo")             # all seven saved as plots/oligo_<type>.png at once, none shown on screen
```

`mb_plot()` saves one plot, prints its full path and draws it on screen (the Plots pane in RStudio). `mb_plot(g, "null")`
without a file name only draws. Under `Rscript` the plot is only saved; `show = TRUE` or `show = FALSE` overrides this.
`mb_plot_all()` only writes the files and lists them, so the plots do not pile up on screen. See `?mb_plot`.

| `mb_plot()` type | What it shows |
|---|---|
| `"null"` | QQ plot of each method on a null built from your data, with its fraction of null P < 0.05 (passes at <= 6%) |
| `"spike"` | observed FDR and TPR at BH 0.1 on planted effects, before and after recalibration |
| `"qq"` | QQ plot of the real-data P values, raw and recalibrated |
| `"effect"` | allelic effect against significance, called variants marked (P histogram if the method has no effect size) |
| `"pvalue"` | P value histogram on the real data with the null data overlaid |
| `"map"` | benchmark medians of every method in your data's branch (null P < 0.05 against TPR), recommended methods and the methods checked on your data marked |
| `"coverage"` | barcodes per variant and allele with the 20-barcode cut that picks the branch (barcode level), or DNA counts (oligo level) |

To test an installation end to end, run the script below. It applies the guide to both examples, forces `mpralm` on the
barcode-level example to show a failed null check followed by recalibration, writes `example_checks.tsv` and
`example_spike.tsv` and seven plots for each run (`<run>_<type>.png`, types as in the table above),
and stops with an error if an outcome check fails.

```sh
Rscript "$(Rscript -e 'cat(system.file("scripts", "run_example.R", package = "mpraBench"))')" out/example 4
```

The null check compares the fraction of null P values below 0.05 with 6%. This fraction is noisy when few variants are tested (its standard error is about 0.011 with 400 variants and 0.005 with 2,000), so with a small dataset a value slightly above 6% can arise by chance.

The methods used by the examples (`mpra` and `limma` at oligo level, `lmerTest` and `atMPRA` at barcode level) are installed on first use.

## Choosing and checking a method on your own data

The guide in Fig. 6f of the study is in the package. `mb_guide()` runs it end to end on one dataset:

1. `mb_recommend()` reads the data features (count level, replicates, median barcodes per allele) and returns the
   recommended methods for that branch, with the benchmark medians (null P < 0.05, TPR, observed FDR).
2. `mb_calibrate()` runs the method on your data and on a null built from the same variants: each variant's ref
   barcodes split into two fake alleles (barcode level), or its counts split binomially (oligo level).
3. If more than 6% of null P values are below 0.05, the P values are recalibrated on that null
   (`mb_recalibrate()`: empirical null P, as in Fig. 5g; or genomic-control style), and the branch's alternative
   method is checked too.
4. Spike-in effects drawn from published allelic effects (shipped in the package) give the observed FDR before and
   after recalibration.

```r
S <- readRDS("my_mpra.rds")                 # list(d = barcode table, meta = list(nrep, level))
mb_recommend(S)                             # which method, and how it did in the benchmark
g <- mb_guide(S, out_dir = "out/guide")     # recommended method, null check, recalibration, observed FDR
g                                           # summary
head(g$results)                             # cid, logFC, P, FDR, P_cal, FDR_cal, call
mb_plot(g, "qq", "qq.png")                  # saved and shown; .pdf also works; plot(g, "qq") only shows it
```

| Data | Recommended | Null P < 0.05 | TPR | Observed FDR |
|---|---|---|---|---|
| oligo-level, >= 3 replicates | `mpralm`, or `limma_unw` | 0.052 / 0.051 | 0.92 / 0.89 | 0.074 / 0.064 |
| oligo-level, 2 replicates | `MPRAnalyze_full` | 0.016 | 0.48 | 0.035 |
| barcode-level, >= 20 barcodes per allele | `lmm`, or `lm_empirical` | 0.051 / 0.045 | 0.23 / 0.24 | 0.043 / 0.047 |
| barcode-level, < 20 barcodes per allele | `atMPRAall_MW`, or `atMPRAall_Adaptive` | 0.039 / 0.038 | 0.34 / 0.32 | 0.11 / 0.12 |

If the null fraction is above 6%, `mb_guide()` first tries the branch's alternative method, and recalibrates P on the null only if no recommended method passes. `results` always holds the raw (`P`, `FDR`) and recalibrated (`P_cal`, `FDR_cal`) values. With `recalibrate = FALSE`, a method that fails the null check keeps its raw P only and the output states that the FDR is not controlled.

Medians over the benchmark datasets in each branch (`inst/extdata/guide_table.tsv`, built by `inst/scripts/make_guide_table.py`).

Command line (same arguments and environment variables as the study's batch script):

```sh
OUTROOT=out/bench TESTS=real,null1,spike1 Rscript inst/scripts/bench_run_pkg.R <dataset> mpralm,fisher,lmm
```

`inst/env/` records the R and package versions used in the study (`packages.tsv`, `sessionInfo.txt`).

## Licence

mpraBench is released under the MIT licence. The source packages of QuASAR (MIT) and atMPRA (GPL) in `inst/pkgs` are separate
works by other authors under their own licences; see `inst/pkgs/README.md`.
