# FAFB-Hive-Plots
Generates disynaptic hive plot networks given FAFB IDs, using v783 annotations and v783 and Princeton synapse predictions files. Run files 01-05 sequentially, and 06-08 as needed. Change neuron_filename and neuron_list in 01_setup.R to begin.

### 01_setup.R
Currently set for SELKs.
Change neuron_filename for file naming purposes and neuron_list to root_ids of interest. Supports a .csv, pulling the first column named "root_id".

### 02_generate_connections.R
Filters for monosynaptic and disynaptic connectivity to neurons of interest. Appends annotations.
Neurotransmitter threshold is set to 0.62.

### 03_top10_major_cell_types.R
Isolates top 10 (by synapses) monosynaptically-connected cell types, and top 10 of the aforementioned.

### 04_hive_plots-output.R
Creates disynaptic output hive plots of Neurons_of_Interest -> Top10 -> Top10, including variants with subsetting or faceting.
NOTE: Removes unassigned Cell Types. v783 and Princeton. Subsetting by super class is only for Princeton.

### 05_hive_plots-input.R
Creates disynaptic input hive plots of Neurons_of_Interest <- Top10 <- Top10, including variants with subsetting or faceting.
NOTE: Removes unassigned Cell Types. v783 and Princeton. Subsetting by super class is only for Princeton.

### 06_disynaptic_top10_all-monosyn.R
Includes all monosynaptically-connected cell types, and top 10 of the aforementioned.

### 07_hive_plots-output-all.R
Creates disynaptic output hive plots of Neurons_of_Interest -> All -> Top10, including variants with subsetting or faceting.
NOTE: Removes unassigned Cell Types. Only for v783 synapses.

### 08_hive_plots-input-all.R
Creates disynaptic input hive plots of Neurons_of_Interest <- All <- Top10, including variants with subsetting or faceting.
NOTE: Removes unassigned Cell Types. Only for v783 synapses.
