# m6APrediction

## Overview

`m6APrediction` is an R package for predicting m6A RNA modification sites from genomic features using a pre-trained random forest machine learning model.

## Installation

```r
# Install from GitHub
devtools::install_github("Enle2363096/m6APrediction")

# Or using remotes
remotes::install_github("Enle2363096/m6APrediction")

#Usage
library(m6APrediction)

# Load model and example data
model <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
example_data <- read.csv(system.file("extdata", "m6A_input_example.csv", package = "m6APrediction"))

# Single sample prediction
prediction_single(ml_fit = model, gc_content = 0.6, RNA_type = "mRNA", 
                  RNA_region = "CDS", exon_length = 12, distance_to_junction = 5, 
                  evolutionary_conservation = 0.8, DNA_5mer = "ATCGAT")

# Multiple samples prediction  
prediction_multiple(ml_fit = model, input_data = example_data)
