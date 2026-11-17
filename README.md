# GISnetwork3D

**GISnetwork3D** is an open-source toolkit for **3D GIS operations** and **3D network-based accessibility analysis** in **R**.

## Overview

Accessibility research increasingly requires realistic representations of movement, travel experience, and trip chaining. However, many open-source workflows in R and QGIS still rely on 2D operations when handling 3D data. `GISnetwork3D` addresses this gap by providing an integrated workflow for 2D, 2.5D, and 3D network analysis.

Key capabilities include:

1.  **True 3D geometry operations** in R and QGIS
2.  **Integrated 3D workflows** for topological correction, location blending, travel-cost configuration, and network analysis
3.  **Advanced accessibility analysis**, including anisotropic and multipurpose accessibility measures

## Installation (R package)

The package is hosted on GitHub. If needed, install `remotes` first:

``` r
install.packages("remotes")
```

then install `GISnetwork3D`:

``` r
library(remotes) 
remotes::install_github("review124345-cmyk/GISnetwork3D")
```

### R dependencies

`GISnetwork3D` relies on: `Rcpp`, `sf`, `dplyr`, `igraph`, `raster`, `sfheaders`, `purrr`, `furrr`, `future`, and `BH`. Missing dependencies will be installed automatically during package installation.

## Installation (QGIS)

Package for `QGIS` and the step-by-step installation guide can be downloaded from here: <https://drive.google.com/drive/folders/1F8eKH90zswzbjCos7u12TL9400kUHFON?usp=sharing>

The `vignettes` contain a tutorial on installation and demonstration of usage. Please open the `.html` files in sequence to access the tutorial.
