# Applied Spatial Data Analysis: Home range

R lab code from **ENST689Q: Applied Spatial Data Analysis for Environmental Science and Technology**, Department of Environmental Science & Technology, University of Maryland (Spring 2025).

Instructor: **Zehidul Hussain, PhD** · [Website](https://hussain-ecomove.github.io) · [Google Scholar](https://scholar.google.ca/citations?user=jy37tM4AAAAJ&hl=en)

Home range estimation in R, from simple polygons to movement-based and autocorrelated estimators, mostly with GPS-collared white-tailed deer.

## Scripts

| Script | What it covers |
|---|---|
| `Home_Range_Estimation_Part1.R` | MCP, KDE (href, LSCV, manual h), multi-animal loops, LoCoH |
| `Home_Range_Estimation_Part2.R` | Dynamic Brownian bridge movement models (dBBMM) and autocorrelated KDE (**ctmm**) |

## Data

Course datasets (deer GPS tracks) are not included. Set the working directory in each script (`setwd()`) to your own data folder. The LoCoH example uses data bundled with the **adehabitatHR** package.

## Main packages

`sf`, `amt`, `adehabitatHR`, `move`, `ctmm`, `dplyr`, `ggplot2`, `mapview`

## Related modules

- [Movement metrics](https://github.com/Hussain-ecomove/Applied-Spatial-Data-Analysis-Movement-metrics)
- [Habitat selection](https://github.com/Hussain-ecomove/Applied-Spatial-Data-Analysis-Habitat-selection)
