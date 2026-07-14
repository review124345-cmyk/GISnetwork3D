# **`GISnetwork3D` − An open-sourced 3D GIS and 3D spatial access measurement tool in R and QGIS**

A package for 3D GIS operation and 3D network analysis.

## Brief Introduction

Accessibility research is increasingly moving beyond simple travel-cost measures toward more realistic representations of movement, travel experience, and trip-chaining behaviour. However, current open-source GIS tools in R and QGIS have not kept pace with these advances. Existing solutions largely rely on2D geometric operations to process 3D data, and provide limited support for anisotropic accessibility analysis, and lack integrated and user-friendly workflows for multidimensional and multipurpose accessibility assessment.

To break these technological barriers, we introduce `GISnetwork3D`, an open-source R package with an accompanying QGIS interface for advanced accessibility analysis. The package provides four key contributions. **First**, it enables true 3D geometric operations within R and QGIS. **Second**, it integrates 3D capabilities throughout the accessibility workflow, including topological correction, location blending, travel-cost configuration, and network analysis. **Third**, it supports next-generation accessibility measures, including anisotropic accessibility assessment, summary of travel-related attributes, and multipurpose accessibility. **Fourth**, these capabilities are accessible through both R and a code-free QGIS interface. Importantly, these functions are equally applicable to conventional 2D and 2.5D networks.

## Cheatsheets

### 1. Geometry Operation

![](images/Figure.%20GIS%20Operation.png)

**Fig 1.** Cheatsheet for Geometry Operation

### 2. Network Construction

![](images/Figure.%20Network%20Construction.png)

**Fig 2.** Cheatsheet for Network Construction

### 3. Network Analysis

![](images/Figure.%20Network%20Analysis.png)

**Fig 3.** Cheatsheet for Network Construction

## Tutorial

A step-by-step demonstration of the R package in R and QGIS from installation to application using sampled data can be accessed through this link. All of the documentation and data needed are stored inside this Google Drive link.\
<https://drive.google.com/drive/folders/1edYp9Kd6P8l2WTPMmPF1x_j0_ydenFPS?usp=sharing>

Inside the folder, there are **"R"** and **"QGIS"** folders, in which the step-by-step tutorials and data are stored. Please **download the folders and open the file with the ".html" extension in sequence to read the step-by-step guide for installing and applying** this package.

## Installing R Package

The R package is hosted on GitHub. The installation requires the `remotes` package for this process. Please run the following code only if you do not have `remotes` installed.

``` r
install.packages("remotes")
```

Then, you can install the `GISnetwork3D` package directly from the GitHub. This package relies on the following R packages: `Rcpp`, `sf`, `dplyr`, `igraph`, `raster`, `sfheaders`, `purrr`, `furrr`, `future` and `BH`. Their availability will be detected and be installed, in case missing, automatically during the installation of the `GISnetwork3D` package.

``` r
library(remotes) 
remotes::install_github("review124345-cmyk/GISnetwork3D")
```

## Installing QGIS Tool

**!!!!!!! Please first install the R Package in R as stipulated in the last step.**

### Install `Processing R Provider` in QGIS

The running of R code in QGIS requires the “Processing R Provider” Plugin in QGIS. This Plugin serves as a bridge between R and QGIS. Please follow the procedures below for installation.

1.  Open the QGIS.
2.  On the top bar, click “Plugins \> Manage and Install Plugins…”
3.  Then, search the PlugIn name “Processing R Provider” in the search box. (**Fig. 4**)

![](images/step01_plugInSearch.png)

**Fig 4.** Search PlugIn

4.  Click “Install Plugin”

5.  In the “Processing Toolbox”, please click “Options” (**Fig. 5**)

![](images/step02_clickingOption.png)

**Fig 5.** Access setting of Proccessing Toolbox

6.  Expands the “Providers” and “R”. Make sure that the directory of the “R folder” is correctly linked to R.

7.  More details concerning the installation can be found on the URL (<https://north-road.github.io/qgis-processing-r/>

### Install `GISnetwork3D` in QGIS

The final step is to install the `GISnetwork3D` in QGIS.

1.  Go to <https://drive.google.com/drive/folders/1F8eKH90zswzbjCos7u12TL9400kUHFON?usp=sharing> and download the folder "GISnetwork3D".

2.  Store the "GISnetwork3D" folder into your preferred location on your computer.

3.  Go to ***“Options \> Providers \> R”***, double click the cell next to the "R script folder" as in (**Fig. 6**) and click the box with three dots. Then, click "**add**" and then link to the folder you haved just downloaded and then click "**OK**" as in (**Fig. 7**).

    ![](images/step03_locate_package.png)

    **Fig 6.** Locate GISnetwork3D folder

    ![](images/step04_addDirectory.png)

    **Fig 7.** Link to the GISnetwork3D folder

4.  Then, the installation is completed.

5.  Relaunch the QGIS.

6.  If the package is installed properly, all of the functions should be shown in the “Processing toolbox” (**Fig. 8**).

![](images/step05_checkingFunctionAvai.png)

**Fig 8.** Check Installation
