#----runall.R----
#-------------------------------------------------------------------------------
# Run: 01_setup.R
# Runs 02 - 08 to generate hive plots.
#-------------------------------------------------------------------------------

source("02_generate_connections.R")
source("03_top10_major_celltypes.R")
source("04_hive_plots-output.R")
source("05_hive_plots-input.R")
source("06_disynaptic_top10_all-monosyn.R")
source("07_hive_plots-output-all.R")
source("08_hive_plots-input-all.R")