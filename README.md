# CPN  <img src="man/figures/cpn_reg.svg" align="right" width="100" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/laszlopecze77/CPN/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/laszlopecze77/CPN/actions/workflows/R-CMD-check.yaml)
[![Codecov](https://codecov.io/gh/laszlopecze77/CPN/graph/badge.svg)](https://app.codecov.io/gh/laszlopecze77/CPN)
<!-- badges: end -->

## Compound Poisson-Normal Regression

The Compound Poisson-Normal model is used to model data that consist of a 
random number of additive, continuous outcomes. In this model, the number of 
events follows a Poisson distribution, while the size of each event is drawn 
from a Normal distribution. The total observed value is the sum of these 
normally distributed amounts. This model is useful for describing aggregated 
outcomes with both random frequency and variation in magnitude, such as 
healthcare costs, environmental measurements, or biological signals. 

## Model assumption

Predictors act only on the **event rate** (`lambda`). The mean event size
(`mu`) and its standard deviation (`sigma`) are assumed to be the same for all
observations. For example, with `y ~ group`, groups can differ in how often
events occur, but not in how large the events are.

## Installation

CPN requires [JAGS](https://mcmc-jags.sourceforge.io/) (Just Another Gibbs
Sampler), a separate program that is not installed automatically with R packages.

**1. Install JAGS 5**

- **Windows and macOS:** download the installer from
  [SourceForge](https://sourceforge.net/projects/mcmc-jags/files/JAGS/5.x/).
- **Linux:** use your package manager or build from source. Check the version,
  as some distributions still provide JAGS 4.

**2. Install the development version of CPN from GitHub**

```r
if (!require("remotes")) install.packages("remotes")
remotes::install_github("laszlopecze77/CPN")
```

**3. Check the setup**

```r
library(rjags)  # should report "Linked to JAGS 5.x.x"
library(CPN)
```

If you see `Failed to locate any version of JAGS`, install JAGS and restart R.

## Getting Started

See the [introductory vignette](https://laszlopecze77.github.io/CPN/articles/CPN-vignette.html).


## Citing `CPN`

To cite `CPN` please see [here](https://laszlopecze77.github.io/CPN/authors.html#citation).

## Development

Development dependencies:

- R version >= 4.5.0
- JAGS 5
- On Windows,
  [Rtools45](https://CRAN.R-project.org/bin/windows/Rtools/rtools45/rtools.html)
- `roxygen2` version 7.3.2 for the documentation
- `Rdpack` for citations within function documentation
- `devtools` to ease development
- `rmarkdown` for the vignettes
