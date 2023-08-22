
## Pre-workshop preparation

For the main hands-on activities of the workshop, it is necessary to have R/Rstudio installed on your computer.

It is also necessary to install our new package [ontophylo](https://github.com/diegosasso/ontophylo).

Please, download the installation file (`.tar.gz` or `.zip`) from the [link](https://github.com/diegosasso/ontophylo/releases/tag/v0.3.0-alpha). For installation, open RStudio, go to "Tools" > "Install Packages" > "Install From" > "Package Archive Files", and then select the installation file.

The workshop tutorials will also make use of some additional R packages for running analyses and plotting figures. Please, check the following list of packages that need to be installed.

You can install all the additional packages necessary for the workshop by running the chunk below in R/RStudio:
```R
install.packages("ape")
install.packages("phytools")
install.packages("geiger")
install.packages("corHMM")
install.packages("ontoFAST")
install.packages("ontologyIndex")
install.packages("tidyverse")
install.packages("grid")
install.packages("grImport")
install.packages("gganimate")
install.packages("RColorBrewer")
```

In this workshop, we will go through the main steps and applications of the *OntoPhylo* [workflow]( https://github.com/diegosasso/workshop_evolution2023/wiki/OntoPhylo-Workflow). Please, check it out. You need to clone the workshop repo (https://github.com/diegosasso/workshop_evolution2023) and set it as your working directory in R/RStudio.

Finally, we strongly recommend reading the PARAMO paper (Tarasov et al. [2019](https://doi.org/10.1093/isd/ixz009)) and our out-of-oven preprint on OntoPhylo (Porto et al. [2023](https://www.biorxiv.org/content/10.1101/2023.06.13.544734v1)).

