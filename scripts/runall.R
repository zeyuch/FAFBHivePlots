#----runall.R----
#-------------------------------------------------------------------------------
# Run: 01_setup.R
# Runs 02 - 08 to generate hive plots.
#-------------------------------------------------------------------------------

source("scripts/02_generate_connections.R")
source("scripts/03_top10_major_celltypes.R")
source("scripts/04_hive_plots-output.R")
source("scripts/05_hive_plots-input.R")
source("scripts/06_disynaptic_top10_all-monosyn.R")
source("scripts/07_hive_plots-output-all.R")
source("scripts/08_hive_plots-input-all.R")