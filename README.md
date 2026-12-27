## HIV-1 PLHIV VARIANT MODELLING 1990-2050 
Ayisha Khalid  
17 December 2026

This repository contains the R code and sample data accompanying the study Global and regional estimates of people living with HIV-1 variants during 1990-2024, with projections under UNAIDS scenarios for 2025-2050: a Bayesian modelling study. The repository includes a reproducible example for East Africa and the code used for global posterior aggregation.


## System requirements
- R version 4.4.1 (2024-06-14) -- "Race for Your Life"
- RStudio version 2024.09.0+375
- Packages: `tidyverse`, `readxl`, `writexl`, `brms`, `posterior`, `rstan`, `ggforce`, and `scales`.

Bayesian models were fitted using four Markov chains, with 2,000 iterations per chain (1,000 warm-up iterations). Model fitting may therefore require substantial computational resources and time. A working Stan installation is required for model fitting.

## Repository contents

**Part A — East Africa example**

The East Africa example includes sample data and a standalone R script reproducing the regional analysis. This includes:

- Preparation of regional estimates of PLHIV by HIV-1 variant, 1990–2024.
- Fitting separate ZIBB models for each eligible HIV-1 variant.
- Model convergence diagnostics.
- Historical posterior predictions for 1990–2024.
- Projections under four UNAIDS treatment and prevention scenarios for 2025–2050.
- Generation of regional figures and tables.


**Part B — Global posterior aggregation**

The global aggregation script demonstrates how regional posterior predictions were combined to obtain global estimates. Regional posterior expected-value draws were summed within each draw, HIV-1 variant and scenario, before calculating global posterior medians and 95% credible intervals.


## Data availability 

Published HIV-1 subtyping data used in this study are referenced in supplementary file 2. Unpublished HIV-1 subtyping data may be made available upon request to the corresponding author, at the discretion of the relevant contributing member of the Global HIV Molecular Epidemiology Collaboration, as listed at the end of the manuscript. Estimates of the numbers of PLHIV are publicly available through the UNAIDS AIDSinfo website (https://aidsinfo.unaids.org/). Sample data for the East Africa reproducibility example are provided in this repository. 


## Installation and instructions for use

1. Install R and RStudio. Installation guidance is available at https://rstudio-education.github.io/hopr/starting.html.
2. Download or clone this repository.
3. Download the sample data.
4. Open the East Africa reproducibility analysis R script (`code_A__east_africa_example.R`).
5. Update the working directory specified in the script to the location of the downloaded repository.
6. Run the script to reproduce the East Africa regional analysis and associated figures and tables.

The global aggregation script (`code_B__global_aggregation.R`) requires the variant-specific estimates of PLHIV, saved regional ZIBB model fits and final UNAIDS scenario-specific PLHIV estimates for each of the 15 regions, which are not provided in this repository.


## License

**Code:** All R scripts in this repository (`code_A__east_africa_example.R` and `code_B__global_aggregation.R`) are released under the [MIT License](LICENSE).  
**Sample Data:** The East Africa sample dataset is provided for reproducibility purposes under the [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org) license. PLHIV estimates are derived from publicly available [UNAIDS AIDSinfo](https://unaids.org) data, and published HIV-1 subtyping data are referenced in supplementary file 2 of the accompanying manuscript.
