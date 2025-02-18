#----02_generate_connections----
#-------------------------------------------------------------------------------
# Run: 01_setup.R
# Creates monosynaptic and disynaptic inputs and outputs for neurons of interest.
#-------------------------------------------------------------------------------
# set variables:----------------------------------------------------------------
nt_threshold <- 0.62 #Greater than or equal to
write_RDS <- TRUE #Save new files or not
#-------------------------------------------------------------------------------
source("scripts/functions/functions-FAFB.R")
#-------------------------------------------------------------------------------
# Create full classifications dataframe
#-------------------------------------------------------------------------------
#Load CSV
classification <- read_csv(paste0(dataset_path,"classification.csv"), 
                           col_types = cols(root_id = col_character(),
                                            flow = col_character()))

#NT Types of neurons
nt_types <- read_csv(paste0(dataset_path,"neurons.csv"),
                     col_types = cols(root_id = col_character()))


#Combine neuropil and nt_type
classification <- left_join(classification, nt_types %>% select(root_id, group, nt_type, nt_type_score), by = "root_id")
rm(nt_types)

# Use consolidated cell types---------------------------------------------------

consolidated_cell_types <- read_csv(paste0(dataset_path, "consolidated_cell_types.csv"),
                                    col_types= cols(root_id = col_character())) %>%
  rename(cell_type = primary_type) %>%
  select(-`additional_type(s)`)

classification <- classification %>%
  rows_update(consolidated_cell_types, by = "root_id")

# Append super class to NA Cell types to help prevent duplicates----------------
classification$cell_type[is.na(classification$cell_type)] <- paste("NA", classification$super_class[is.na(classification$cell_type)],sep = "_")

#Changes NT NA's to Unknown and appends "Uncertain" to thresholds below variable.
classification$nt_type[is.na(classification$nt_type)] <- "Unknown"

classification <- classification %>% mutate(nt_type = ifelse(nt_type_score < nt_threshold & nt_type_score != 0.00, paste0(nt_type, "_(LC)"), nt_type))

# Change remaining NAs to chr
classification[is.na(classification)] <- "NA"

# Make all cell types only 1 super class----------------------------------------
# Check for >1 super class
# classification %>%
# group_by(cell_type) %>%
# filter(n_distinct(super_class) > 1) %>%
# summarise(super_class = paste(unique(super_class), collapse = ", "))

# LC10b optic -> visual_projection
classification <- classification %>%
  mutate(super_class = ifelse(cell_type == "LC10b", "visual_projection", super_class))
# MeMe_e02 optic -> visual_projection
classification <- classification %>%
  mutate(super_class = ifelse(cell_type == "MeMe_e02", "visual_projection", super_class))
# R7 optic -> sensory
classification <- classification %>%
  mutate(super_class = ifelse(cell_type == "R7", "sensory", super_class))



# Personal classifications------------------------------------------------------

if(file.exists(paste0(dataset_path, "fafb_update.csv"))){
  classification_update <- read_csv(paste0(dataset_path, "fafb_update.csv"),
                                      col_types= cols(root_id = col_character()))
  
  classification <- classification %>%
    rows_update(classification_update, by = "root_id")
}

#-------------------------------------------------------------------------------
# Create edges/connections datasets
#-------------------------------------------------------------------------------

connections_v783_noThresh <- read_csv(paste0(dataset_path, "connections_no_threshold.csv"),
                                      col_types= cols(pre_root_id = col_character(),
                                                      post_root_id = col_character()))

connections_prince_noThresh <- read_csv(paste0(dataset_path, "connections_princeton_no_threshold.csv"),
                                        col_types= cols(pre_pt_root_id = col_character(),
                                                        post_pt_root_id = col_character())) %>%
  rename(pre_root_id = pre_pt_root_id,
         post_root_id = post_pt_root_id)

# Change NAs in neuropil and nt_type
connections_prince_noThresh[is.na(connections_prince_noThresh)] <- "NA"


#-------------------------------------------------------------------------------
# Generate Inputs and Outputs
# Appends classifications for each root id as well.
# Currently looking at:
# - v783 >=5 Synapses
# - v783 >=1 Synapses
# - Princeton >=5 Synapses
#-------------------------------------------------------------------------------

# Add annotations for NOIs:-----------------------------------------------------
NOI_data <- classification %>% filter(root_id %in% NOI_IDs)

# Add position for graphing
NOI_data <- NOI_data %>%
  mutate(position = "Origin")

# Add Internal (Reciprocal) to match columns.
NOI_data <- NOI_data %>%
    mutate(internal = "TRUE")

# Convert all to chr for binding to rest of node data
NOI_data <- NOI_data %>%
  mutate(across(everything(), as.character))

#-------------------------------------------------------------------------------
# Filter for connections and append annotations for different versions.
output_1HD <- list(v783_s5 = generate_connectivity(neuron_list$NOI, connections_v783_noThresh, classification, IO = "output", syn = 5, position = "1HD", marker = NOI_IDs),
                   v783_s1 = generate_connectivity(neuron_list$NOI, connections_v783_noThresh, classification, IO = "output", syn = 1, position = "1HD", marker = NOI_IDs),
                   prince_s5 = generate_connectivity(neuron_list$NOI, connections_prince_noThresh, classification, IO = "output", syn = 5, position = "1HD", marker = NOI_IDs))

input_1HU <- list(v783_s5 = generate_connectivity(neuron_list$NOI, connections_v783_noThresh, classification, IO = "input", syn = 5, position = "1HU", marker = NOI_IDs),
                  v783_s1 = generate_connectivity(neuron_list$NOI, connections_v783_noThresh, classification, IO = "input", syn = 1, position = "1HU", marker = NOI_IDs),
                  prince_s5 = generate_connectivity(neuron_list$NOI, connections_prince_noThresh, classification, IO = "input", syn = 5, position = "1HU", marker = NOI_IDs))

#-------------------------------------------------------------------------------
# Get neuron lists of inputs and outputs. Append.
neuron_list <- neuron_list %>% append(list(output_1HD = output_1HD %>% map(~ .x %>% pull(post_root_id) %>% unique())))
neuron_list <- neuron_list %>% append(list(input_1HU = input_1HU %>% map(~ .x %>% pull(pre_root_id) %>% unique())))


#-------------------------------------------------------------------------------
# Filter for connections and append annotations for different versions.
output_2HD <- list(v783_s5 = generate_connectivity(neuron_list$output_1HD$v783_s5, connections_v783_noThresh, classification, IO = "output", syn = 5, position = "2HD", marker = NOI_IDs),
                   v783_s1 = generate_connectivity(neuron_list$output_1HD$v783_s1, connections_v783_noThresh, classification, IO = "output", syn = 1, position = "2HD", marker = NOI_IDs),
                   prince_s5 = generate_connectivity(neuron_list$output_1HD$prince_s5, connections_prince_noThresh, classification, IO = "output", syn = 5, position = "2HD", marker = NOI_IDs))

input_2HU <- list(v783_s5 = generate_connectivity(neuron_list$input_1HU$v783_s5, connections_v783_noThresh, classification, IO = "input", syn = 5, position = "2HU", marker = NOI_IDs),
                  v783_s1 = generate_connectivity(neuron_list$input_1HU$v783_s1, connections_v783_noThresh, classification, IO = "input", syn = 1, position = "2HU", marker = NOI_IDs),
                  prince_s5 = generate_connectivity(neuron_list$input_1HU$prince_s5, connections_prince_noThresh, classification, IO = "input", syn = 5, position = "2HU", marker = NOI_IDs))

#-------------------------------------------------------------------------------
# Get neuron lists of inputs and outputs. Append.
neuron_list <- neuron_list %>% append(list(output_2HD = output_2HD %>% map(~ .x %>% pull(post_root_id) %>% unique())))
neuron_list <- neuron_list %>% append(list(input_2HU = input_2HU %>% map(~ .x %>% pull(pre_root_id) %>% unique())))

#-------------------------------------------------------------------------------
# Save neuron_list and base IO as RDS
#-------------------------------------------------------------------------------
if(write_RDS){
  saveRDS(NOI_data, file = paste0(input_path, "tmp/NOI_data", ".rds"))
  saveRDS(neuron_list, file = paste0(input_path, "tmp/neuron_list", ".rds"))
  saveRDS(output_1HD, file = paste0(input_path, "tmp/output_1HD", ".rds"))
  saveRDS(input_1HU, file = paste0(input_path, "tmp/input_1HU", ".rds"))
  saveRDS(output_2HD, file = paste0(input_path, "tmp/output_2HD", ".rds"))
  saveRDS(input_2HU, file = paste0(input_path, "tmp/input_2HU", ".rds"))
}
