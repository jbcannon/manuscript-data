# Data and code: pine canopy architecture along a tropical cyclone gradient

Final analysis data and R code to reproduce the statistical results and data figures in:

> Cannon et al. (2026). Interspecific variation in tree wind resistance traits along a tropical cyclone frequency gradient. *In review*.

## Contents

| Path | Contents |
|---|---|
| `data/traits_clean.csv` | Final analysis table: one row per tree, with tree ID, species, site, DBH, basal area and all crown architecture traits |
| `data/qsm_best_fit_pars.csv` | Best-fit QSM parameters and fit distance for each analyzed tree |
| `data/trait_dictionary.csv` | Definition, source and expected direction of each trait |
| `config.R` | Species and trait definitions, including the expected direction of each trait |
| `scripts/01_qsm_fit.R` | Summary and figures of QSM parameters and fit error |
| `scripts/02_multivariate.R` | PERMANOVA and NMDS ordination |
| `scripts/03_univariate.R` | Per-trait species tests, order-restricted gradient test and figure |
| `R/` | Helper functions |

Species codes: `pinech` = *Pinus echinata*, `pinpal` = *P. palustris*, `pinden` = *P. densa*, `pincar` = *P. caribaea*.

DBH is in cm and basal area (`ba`) is local basal area around each tree.

## How to run

Each script runs on its own. Set the R working directory to this folder, then run any script, for example:

```r
source("scripts/02_multivariate.R")
```

Tables and figures are written to `figures/` (created if missing).

Required packages: `tidyverse`, `vegan`, `emmeans`, `restriktor`, `ggrepel`, `ggtext`, `scales`, `ragg`.
Archived copy: https://doi.org/10.5281/zenodo.25808494
