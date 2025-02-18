#----03_top10_major_celltypes----
#-------------------------------------------------------------------------------
# Run: 01_setup.R
# Creates monosynaptic and disynaptic inputs and outputs for neurons of interest.
#-------------------------------------------------------------------------------
# set variables:----------------------------------------------------------------
write_RDS <- TRUE #Save new files or not
read_RDS <- FALSE
#-------------------------------------------------------------------------------

source("scripts/functions/functions-FAFB.R")

if(read_RDS){
  NOI_data <- readRDS(file = paste0(input_path, "tmp/NOI_data", ".rds"))
  neuron_list <- readRDS(file = paste0(input_path, "tmp/neuron_list", ".rds"))
  output_1HD <- readRDS(file = paste0(input_path, "tmp/output_1HD", ".rds"))
  input_1HU <- readRDS(file = paste0(input_path, "tmp/input_1HU", ".rds"))
  output_2HD <- readRDS(file = paste0(input_path, "tmp/output_2HD", ".rds"))
  input_2HU <- readRDS(file = paste0(input_path, "tmp/input_2HU", ".rds"))
}

#-------------------------------------------------------------------------------
# Making Top 10s.
#-------------------------------------------------------------------------------

# Only keep >=5 Synapse connections.
output_1HD_s5 <- output_1HD[grepl("s5", names(output_1HD))]
input_1HU_s5 <- input_1HU[grepl("s5", names(input_1HU))]

# Broaden to Neuron-Neuron connectivity
output_1HD_s5_byNeuron <- output_1HD_s5 %>% map(~ broaden_grouping(.x, "Neuron"))

# Filter for Neurons in Top 10 cell types, no NA
output_1HD_s5_byNeuron_t10Ct_noNA <- output_1HD_s5_byNeuron %>% map(~ .x %>% filter_outputs(top = 10, by = "Ct", CTna.rm = "Post"))

# Broaden to cell_type-cell_type, in top 10 cell types, no NA
output_1HD_s5_byCt_t10Ct_noNA <- output_1HD_s5_byNeuron_t10Ct_noNA %>% map( ~ .x %>% broaden_grouping("Ct"))

# Broaden to Neuron-Neuron connectivity
input_1HU_s5_byNeuron <- input_1HU_s5 %>% map(~ broaden_grouping(.x, "Neuron"))

# Filter for Neurons in Top 10 cell types, no NA
input_1HU_s5_byNeuron_t10Ct_noNA <- input_1HU_s5_byNeuron %>% map(~ .x %>% filter_inputs(top = 10, by = "Ct", CTna.rm = "Pre"))

# Broaden to cell_type-cell_type, in top 10 cell types, no NA
input_1HU_s5_byCt_t10Ct_noNA <- input_1HU_s5_byNeuron_t10Ct_noNA %>% map( ~ .x %>% broaden_grouping("Ct"))

# Make new Neuron List:---------------------------------------------------------

neuron_list_s5_t10Ct <- list(NOI = neuron_list$NOI)
# 11/14/24 WIP Go back and add on upstream support.
# Append on monosynaptic neurons
neuron_list_s5_t10Ct <- neuron_list_s5_t10Ct %>% append(list(output_1HD = output_1HD_s5_byNeuron_t10Ct_noNA %>% map(~ .x %>% pull(post_root_id) %>% unique())))
neuron_list_s5_t10Ct <- neuron_list_s5_t10Ct %>% append(list(input_1HU = input_1HU_s5_byNeuron_t10Ct_noNA %>% map(~ .x %>% pull(pre_root_id) %>% unique())))


# ------------------------------------------------------------------------------
# Disynaptic Top 10s from Monosynaptic Top 10s
#-------------------------------------------------------------------------------

# Only looking at connections >=5 synapses
output_2HD_s5 <- output_2HD[grepl("s5", names(output_2HD))]
input_2HU_s5 <- input_2HU[grepl("s5", names(input_2HU))]



# Filter full dataset for only connections from 1HD Top 10
output_2HD_s5_fromt10Ct <- map2(output_2HD_s5, neuron_list_s5_t10Ct$output_1HD, ~ .x %>% filter(pre_root_id %in% .y))

# Broaden to Neuron-Neuron connectivity
output_2HD_s5_fromt10Ct_byNeuron <- output_2HD_s5_fromt10Ct %>% map(~ broaden_grouping(.x, "Neuron"))

# Filter for Neurons in the Top 10 cell types, no NA
output_2HD_s5_fromt10Ct_byNeuron_t10Ct_noNA <- output_2HD_s5_fromt10Ct_byNeuron %>% map(~ .x %>% filter_outputs(top = 10, by = "Ct", CTna.rm = "Post"))

# Broaden to cell_type-cell_type, in top 10 cell types, no NA
output_2HD_s5_fromt10Ct_byCt_t10Ct_noNA <- output_2HD_s5_fromt10Ct_byNeuron_t10Ct_noNA %>% map( ~ .x %>% broaden_grouping("Ct"))

# Filter full dataset for only connections from 1HU Top 10
input_2HU_s5_fromt10Ct <- map2(input_2HU_s5, neuron_list_s5_t10Ct$input_1HU, ~ .x %>% filter(post_root_id %in% .y))

# Broaden to Neuron-Neuron connectivity
input_2HU_s5_fromt10Ct_byNeuron <- input_2HU_s5_fromt10Ct %>% map(~ broaden_grouping(.x, "Neuron"))

# Filter for Neurons in the Top 10 cell types, no NA
input_2HU_s5_fromt10Ct_byNeuron_t10Ct_noNA <- input_2HU_s5_fromt10Ct_byNeuron %>% map(~ .x %>% filter_inputs(top = 10, by = "Ct", CTna.rm = "Pre"))

# Broaden to cell_type-cell_type, in top 10 cell types, no NA
input_2HU_s5_fromt10Ct_byCt_t10Ct_noNA <- input_2HU_s5_fromt10Ct_byNeuron_t10Ct_noNA %>% map( ~ .x %>% broaden_grouping("Ct"))

#-------------------------------------------------------------------------------
# Get neuron lists of inputs and outputs. Append.
neuron_list_s5_t10Ct <- neuron_list_s5_t10Ct %>% append(list(output_2HD = output_2HD_s5_fromt10Ct_byNeuron_t10Ct_noNA %>% map(~ .x %>% pull(post_root_id) %>% unique())))
neuron_list_s5_t10Ct <- neuron_list_s5_t10Ct %>% append(list(input_2HU = input_2HU_s5_fromt10Ct_byNeuron_t10Ct_noNA %>% map(~ .x %>% pull(pre_root_id) %>% unique())))


#-------------------------------------------------------------------------------
# Save neuron_list and filtered IO as RDS
#-------------------------------------------------------------------------------

if(write_RDS){
  saveRDS(neuron_list_s5_t10Ct, file = paste0(input_path, "tmp/neuron_list_s5_t10Ct", ".rds"))
  
  # T10 by Cell Type
  saveRDS(output_1HD_s5_byCt_t10Ct_noNA, file = paste0(input_path, "tmp/output_1HD_s5_byCt_t10Ct_noNA", ".rds"))
  saveRDS(input_1HU_s5_byCt_t10Ct_noNA, file = paste0(input_path, "tmp/input_1HU_s5_byCt_t10Ct_noNA", ".rds"))
  # T10 of T10 by Cell Type
  saveRDS(output_2HD_s5_fromt10Ct_byCt_t10Ct_noNA, file = paste0(input_path, "tmp/output_2HD_s5_fromt10Ct_byCt_t10Ct_noNA", ".rds"))
  saveRDS(input_2HU_s5_fromt10Ct_byCt_t10Ct_noNA, file = paste0(input_path, "tmp/input_2HU_s5_fromt10Ct_byCt_t10Ct_noNA", ".rds"))
  
  # T10 by Neuron
  saveRDS(output_1HD_s5_byNeuron_t10Ct_noNA, file = paste0(input_path, "tmp/output_1HD_s5_byNeuron_t10Ct_noNA", ".rds"))
  saveRDS(input_1HU_s5_byNeuron_t10Ct_noNA, file = paste0(input_path, "tmp/input_1HU_s5_byNeuron_t10Ct_noNA", ".rds"))
  # T10 of T10 by Neuron
  saveRDS(output_2HD_s5_fromt10Ct_byNeuron_t10Ct_noNA, file = paste0(input_path, "tmp/output_2HD_s5_fromt10Ct_byNeuron_t10Ct_noNA", ".rds"))
  saveRDS(input_2HU_s5_fromt10Ct_byNeuron_t10Ct_noNA, file = paste0(input_path, "tmp/input_2HU_s5_fromt10Ct_byNeuron_t10Ct_noNA", ".rds"))
}

