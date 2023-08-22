# OntoPhylo Tutorial: Application 3 - Rates of anatomical regions

Authors: *Diego S. Porto and Sergei Tarasov*

## Load packages

If you are starting a new R session (again), then reload *ontophylo*.
```R
library(ontophylo)
```

And all the other packages. If you have not them installed, please do so by running `install.packages()`.
```R
library(ape)
library(phytools)
library(grImport)
library(ontologyIndex)
library(tidyverse)
library(RColorBrewer)
```

## Load data

First, load the data from the tutorial 3.
```R
load("RData/step3_nhpp.RData")
```

# Overview on graphics with OntoPhylo

In this tutorial, we will explore some graphical functions from *grImport* (Murrel [2009]( https://doi.org/10.18637/jss.v030.i04)) to work with vector images in R. *OntoPhylo* is able to color-shade the layers of vector images annotated with ontology terms based on the evolutionary rates of different anatomical entities or anatomical regions. To work with vector images, you have to install [*GhostScript*](https://ghostscript.com/releases/gsdnld.html) in your computer to be able to convert PostScript files, for example those exported from Illustrator, to an XML file that can be read in R.

To instal GhostScript on Mac, download the source distribution. Unzip. Open terminal and navigate to GhostScript folder. Next, execute the following commands in the terminal:

```{bash}
./configure
make
sudo make install

# is all is ok this should work
 gs --version
```



If you do not want to install *GhostScript*, then just import the XML file already converted.

```R
hym_img <- readRDS("data/hym_img.RDS")
```

# STEP 1. Converting files and organizing data

First, let's convert the PostScript file to XML.
```R
# Process postscript vector image.
PostScriptTrace(file = "data/hym.ps", outfilename = "data/hym.xml")

# Import XML file.
hym_img <- readPicture("data/hym.xml")
```

Let's check our wasp image.
```R
grid.picture(hym_img)
```

<p align="center">
 [[https://github.com/diegosasso/workshop_evolution2023/blob/main/wiki_figures/Figure_hym_img.png | height=600px | width=600px]]
</p>

You can also check all the layers of the image (picture paths) by using the function `picturePaths` from *grImport*. The picture paths are important because they will allow us to link each layer to a particular ontology term. For example, if your vector image has several layers, each corresponding to a particular anatomical region. This will allow us to recover the layers corresponding to ontology terms from a particular query of interest. In our case, we want to query all layers that correspond to anatomical entities pertaining to the head, mesosoma and metasoma. Let's first check the figure paths.  
```R
picturePaths(hym_img)
```

<p align="center">
 [[https://github.com/diegosasso/workshop_evolution2023/blob/main/wiki_figures/Figure_hym_img_paths.png | height=600px | width=600px]]
</p>

Note that figure paths will depend on each particular vector image. The matches between layers and anatomy ontology terms have to be done manually. See the example data `hym_graph` below.
```R
# Load table with information on vector image layers.
hym_graph <- readRDS("data/hym_graph.RDS")
hym_graph
```

Now, let's query for the layers corresponding to the anatomical entities of interest.
```R
# Define query terms for anatomical regions.
query_terms <- set_names(as.list(c("HAO:0000397", "HAO:0000576", "HAO:0000626")), query_anat)

# Query layers.
anat_layers <- get_vector_ids_list(terms = query_terms, ONT = onto, GR = hym_graph)
anat_layers
```

## STEP 2. Get statistics from branches

Then, we process the branch data to extract the mean rates estimated in tutorial 3.
```R
# Extract mean lambda from branches and calculate mean across all maps.
hd_stat <- lapply(edge_KDE_hd$lambda.mean.loess, function(x) mean(x) )  %>% unlist()
ms_stat <- lapply(edge_KDE_ms$lambda.mean.loess, function(x) mean(x) )  %>% unlist()
mt_stat <- lapply(edge_KDE_mt$lambda.mean.loess, function(x) mean(x) )  %>% unlist()
ph_stat <- lapply(edge_KDE_ph$lambda.mean.loess, function(x) mean(x) )  %>% unlist()
```

## STEP 3. Plot the figures

Now we can select some of the branches to see how fast different anatomical regions are evolving. First, let's check the branch rates for the entire phenome and get the edge ids.
```R
# Plot contmap.
plot.contMap(nhpp_lambda_mean_ph, lwd = 3, outline = F, legend = F, 
             ftype = "off", plot = F, mar = c(0.1, 3.45, 0.1, 0.35))
edgelabels(frame = "none", col = "black", cex = 0.6)
```

<p align="center">
 [[https://github.com/diegosasso/workshop_evolution2023/blob/main/wiki_figures/Figure_stm_pheno.png | height=600px | width=600px]]
</p>

The phenome seems to be evolving at higher rates on some edges, for example 7 and 8, and at much higher rates on 49 and 50. Let's check what is happening in different anatomical regions.

Set some preliminary parameters for the figures.
```R
# Select target branches.
br = c(7,8,49,50)

# Set limits for scale (based on phenome rates).
scale_lim <- range(ph_stat)

# Set a nice color palette.
hm_palette <- colorRampPalette(brewer.pal(9, "Spectral") %>% rev(), space = "Lab")
```

Export and plot all figures. 
```R
for (i in 1:length(br)) {
  
  # Get branch-specific statistics for each anatomical region.
  plot_stat <- set_names(c(hd_stat[[br[[i]]]], ms_stat[[br[[i]]]], 
                           mt_stat[[br[[i]]]]), query_anat)
  
  # Save a png.
  png(paste0("figures/", "pheno_br_", br[[i]],".png"), units = "in", 
      width = 7, height = 7, res = 300)
  
  # Plot image.
  anat_plot(hym_img, anat_layers, plot_stat, color_palette = hm_palette(100), 
            scale_lim = scale_lim)
  title(main = paste0("BR_", br[[i]]), font.main = 2, line = 1)
  
  dev.off()
  
}
```

<p align="center">
 [[https://github.com/diegosasso/workshop_evolution2023/blob/main/wiki_figures/Figure_anato_rates.png | height=600px | width=600px]]
</p>

And finally, save all the results obtained so far.
```R
save.image("RData/step5_anato.RData")
```
