<!-- sentinel:skip-file — hardcoded paths are fixture/registry/audit-narrative data for this repo's research workflow, not portable application configuration. Same pattern as push_all_repos.py and E156 workbook files. -->

﻿
## Downsample and Plot (demo)

```r
# Downsample a large logOR cohort and plot quick effects
setwd("C:/Users/user/OneDrive - NHS/Documents/501MLM")
source("data-raw/examples/downsample_cohort.R")
coh_ds <- read.csv("inst/extdata/cohort_downsampled.csv")

# Base plotting
plot_effects_quick(coh_ds)

# ggplot2 plotting (if available)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  p <- plot_effects_gg(coh_ds, top_n = 50, title = "Downsampled effects")
  print(p)
}
```

## Full Meta–Metaanalysis

- Prerequisite: `inst/extdata/mlm_effects.csv` must exist. If not, run the importer in `data-raw/import_cochrane501.R` (requires access to the Cochrane Pairwise `.rda` files referenced in that script), which writes `inst/extdata/mlm_effects.csv`.
- Then run the meta–metaanalysis pipeline, which:
  - Computes random‑effects summaries for each `analysis_id` within a coherent cohort.
  - Pools those analysis‑level summaries across analyses (random intercept by `review_id`).

```r
# From the package root
source("data-raw/examples/meta_metaanalysis.R")

# Outputs (by cohort) will be written to:
#   inst/extdata/meta_meta_summaries_<OUTCOME>_<MEASURE>.csv
#   inst/extdata/meta_meta_results_<OUTCOME>_<MEASURE>.csv
```
