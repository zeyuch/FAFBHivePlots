#----01_setup----
# DEVELOPMENT VER - Change all dataset_path to input_path when publishing.
#-------------------------------------------------------------------------------
# This is the setup file for connectivity analysis in FAFB.
# Generates a hive plot of top 10 cell types per super class, for v783
# and October 2024 Updated Princeton Connections.
#
# Datasets were downloaded from Codex for v783 (https://codex.flywire.ai/api/download).
# classification last updated Tue, 03 Sep 2024 18:09:36 GMT.
# consolidated_cell_types.csv last updated Thu, 05 Dec 2024 19:53:51 GMT
# classification.csv, connections_no_threshold.csv, neurons.csv, consolidated_cell_types.csv,
# and connections_princeton_no_threshold.csv are required.
# 
# To run the analyses, execute the scripts in order of number. 
# 
# In the beginning of every script are the requirements and available variables,
# dataframes, etc listed. 
#-------------------------------------------------------------------------------
# Libraries
#-------------------------------------------------------------------------------
library(tidyverse)

library(dtplyr)
library(zoo) #for na.locf

library(viridis)
library(tidygraph)
library(igraph)
library(ggraph)
library(svglite)
#-------------------------------------------------------------------------------
# Set Variables
#-------------------------------------------------------------------------------

neuron_filename <- "SELK" # For automatic filenames.

# neurons of interest:----------------------------------------------------------
# List of root ids, manual input.

neuron_list <- list(NOI = c("720575940629543409", "720575940630808827"))

# neurons of interest (from csv):-----------------------------------------------
# Alternatively: List of root ids, from csv.

# neuron_list <- read_csv(paste0(input_path, "Amulet.csv"),
#                             col_types = cols(root_id = col_character(),
#                             col_select = root_id))
# 
#-------------------------------------------------------------------------------
# Always Ran
#-------------------------------------------------------------------------------
NOI_IDs <- neuron_list$NOI

input_path <- "./input/"
output_path <- "./output/"
dataset_path <- paste0(Sys.getenv("R_USER"), "/drosophila_connectome_shared_data/") #Documents/drosophila_connectome_shared_data of current user.
if(!dir.exists(file.path(dataset_path))){ #Uses input_path otherwise.
  dataset_path <- input_path
}

options(dplyr.summarise.inform = FALSE)

if(!dir.exists(file.path(input_path))){
  dir.create(file.path(input_path))
}
if(!dir.exists(file.path(output_path))){
  dir.create(file.path(output_path))
}
if(!dir.exists(file.path(input_path, "tmp"))){
  dir.create(file.path(input_path, "tmp"))
}

#-------------------------------------------------------------------------------
# Misc. Libraries
#-------------------------------------------------------------------------------

# library(nat)
# library(reticulate) #10/29/24 query cave
# library(fafbseg) #10/29/24 query cave
# library(elmr) #for FAFB14.surf
# library(readxl)

# library(ggpattern)

# library(data.table)
# library(patchwork)
# library(hrbrthemes)
# library(gridExtra)
# 
# library(nat)
# library(hemibrainr)
# library(coconat)
# library(nat.jrcbrains)
# 
# #library(ggplot2)
# #library(dplyr)
# 
# library(networkD3)
# library(ggsankey)
# library(circlize)
# library(chorddiag)
# library(readr)


