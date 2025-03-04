#----functions-FAFB----
#-------------------------------------------------------------------------------
# Includes functions to transform FAFB data.
#
# generate_connectivity() filters connections at neuron-neuropil resolution and
# applies annotations.
#
# broaden_grouping() increases to cell-type or others resolution.
#
# unique_outputs() and unique_inputs() gets unique "from" or "to" values for
# analyzing individual nodes.
#
# filter_outputs() filters connections by Neurons to the top *n* cell types,
# per super class.
#-------------------------------------------------------------------------------





# START FUNs
#-------------------------------------------------------------------------------
# Generate input or output data. All connectivity of a given synapse threshold
#-------------------------------------------------------------------------------
# query_list: 
# Chr vector of root IDs to query.
#
# connections: 
# Connections file, format: pre_root_id, post_root_id, syn_count, neuropil, nt_type
#
# node_data: 
# Classifications file, format: root_id, ...
#
# IO: 
# "input" or "output
#
# syn: 
# Recommend 5. Synapse threshold per neuron pair.
#
# position: 
# "1HD", "1HU", "2HD", "2HU" hops down/up shorthand recommended
#
# marker: 
# Chr vector of NOIs to check for. Typically set to original NOIs for internal connections.

generate_connectivity <- function (query_list, connections, node_data, IO, syn = 5, position, marker)
{
  
  # dtplyr for speed.
  connections <- connections %>% lazy_dt()
  
  # All outputs or inputs
  if (IO == "input"){
    data <- connections %>% filter(post_root_id %in% query_list)
  } else if (IO == "output"){
    data <- connections %>% filter(pre_root_id %in% query_list)
  } else {
    warning("Please set IO to \"input\" or \"output\".")
  }
  
  # Synapse threshold per neuron pair, greater than or equal to.
  temp <- data %>%
    group_by(pre_root_id, post_root_id) %>%
    summarise(syn_count = sum(syn_count)) %>%
    filter(syn_count >= syn)
  data <- data %>%
    semi_join(temp, by = c("pre_root_id", "post_root_id"))
  
  # Rename columns
  data <- data %>% 
    rename(n_synapses = syn_count)
  
  # Create unique "from"-"to" pairs with neuropil data and rearrange columns
  data <- data %>% 
    mutate(from = paste0(pre_root_id, "_", neuropil),
           to = paste0(post_root_id, "_", neuropil)) %>%
    select(from, to, n_synapses, everything())
  
  # Add Position
  data <- data %>%
    mutate(position = position)
  
  # Add Internal (Reciprocal)
  if (IO == "input"){
    data <- data %>%
      mutate(internal = pre_root_id %in% marker)
  } else if (IO == "output"){
    data <- data %>%
      mutate(internal = post_root_id %in% marker)
  } else {
    error("Please set IO to \"input\" or \"output\".")
  }
  
  # Add pre/post classifications data
  data <- data %>% left_join(node_data %>% rename_with(~ paste0("pre_", .)),
                             by = "pre_root_id")
  data <- data %>% left_join(node_data %>% rename_with(~ paste0("post_", .)),
                             by = "post_root_id")
  
  # Undo dtplyr
  data <- data %>% as_tibble()
  
  return(data)
}


#-------------------------------------------------------------------------------
# Generate input or output data. All connectivity of a given synapse threshold
#-------------------------------------------------------------------------------
#
# Input: 
# Tibble with at least columns pre_root_id, post_root_id, n_synapses, neuropil, pre_cell_type, post_cell_type, pre_side, post_side.
#
# "Broadens resolution." Input the base neuron-neuropil pair connectivity graph.
# Expands to the following:
# Neuron
# Cell Type - Side - Neuropil
# Cell Type - Neuropil
# Cell Type - Side
# Cell Type
# Class
#
# Connection: 
# Feed it the return from generate_output() or generate_input().
# Different versions (v783 vs Princeton) or different synaptic thresholds.
#
# Resolution:
# Neuron
# CtSN (Cell_type-Side-Neuropil)
# CtN (Cell_type-Neuropil)
# CtS (Cell_type-Side)
# Ct (Cell_type)
# Class
#
# CTna.rm:
# Post - removes all rows with NA post cell type
# Pre - removes all rows with NA pre cell type
# Both - removes all rows with NA cell type
# Allow - keeps NA Cell type
#-------------------------------------------------------------------------------
broaden_grouping <- function(connections, resolution, CTna.rm = "Allow"){
  
  # convert all to chr for concatenating with paste(sort(unique))
  connections <- connections %>%
    mutate(across(-n_synapses, as.character))
  
  # Remove connection nt_type, as we are using the averaged neuron nt_type
  connections <- connections %>%
    select(-any_of("nt_type"))
  
  #-----Neuron-level Resolution-------------------------------------------------
  if (resolution == "Neuron"){
    df <- connections %>% group_by(pre_root_id, post_root_id) %>% # Actual Grouping
      summarise(n_synapses = sum(n_synapses),
                across(-c(n_synapses), # Grouping columns are ignored. Drop n_synapses and any other desired columns.
                       ~ ifelse(n() > 1, paste(sort(unique(.x)), collapse = ", "), .x) # Saves all remaining columns by concatenating.
                )
      ) %>%
      mutate(from = pre_root_id,
             to = post_root_id) %>% # Keep "from" "to" for sake of consistency
      select(from, to, n_synapses, everything()) %>% # Arranging columns
      ungroup()
  } 
  #-----Cell type - Side - Neuropil-level Resolution----------------------------
  else if (resolution == "CtSN"){
    df <- connections %>% group_by(pre_cell_type, post_cell_type, pre_side, post_side, neuropil) %>% # Actual Grouping
      summarise(n_synapses = sum(n_synapses),
                across(-c(n_synapses), # Grouping columns are ignored. Drop n_synapses and any other desired columns.
                       ~ ifelse(n() > 1, paste(sort(unique(.x)), collapse = ", "), .x) # Saves all remaining columns by concatenating.
                )
      ) %>%
      mutate(from = paste0(pre_cell_type, "_", pre_side, "_", neuropil),
             to = paste0(post_cell_type, "_", post_side, "_", neuropil)) %>% # Keep "from" "to" for sake of consistency
      select(from, to, n_synapses, everything()) %>% # Arranging columns
      ungroup()
  }
  #-----Cell type - Side-level Resolution---------------------------------------
  else if (resolution == "CtN"){
    df <- connections %>% group_by(pre_cell_type, post_cell_type, neuropil) %>% # Actual Grouping
      summarise(n_synapses = sum(n_synapses),
                across(-c(n_synapses), # Grouping columns are ignored. Drop n_synapses and any other desired columns.
                       ~ ifelse(n() > 1, paste(sort(unique(.x)), collapse = ", "), .x) # Saves all remaining columns by concatenating.
                )
      ) %>%
      mutate(from = paste0(pre_cell_type, "_", neuropil),
             to = paste0(post_cell_type, "_", neuropil)) %>% # Keep "from" "to" for sake of consistency
      select(from, to, n_synapses, everything()) %>% # Arranging columns
      ungroup()
  }  
  #-----Cell type - Side-level Resolution---------------------------------------
  else if (resolution == "CtS"){
    df <- connections %>% group_by(pre_cell_type, post_cell_type, pre_side, post_side) %>% # Actual Grouping
      summarise(n_synapses = sum(n_synapses),
                across(-c(n_synapses), # Grouping columns are ignored. Drop n_synapses and any other desired columns.
                       ~ ifelse(n() > 1, paste(sort(unique(.x)), collapse = ", "), .x) # Saves all remaining columns by concatenating.
                )
      ) %>%
      mutate(from = paste0(pre_cell_type, "_", pre_side),
             to = paste0(post_cell_type, "_", post_side)) %>% # Keep "from" "to" for sake of consistency
      select(from, to, n_synapses, everything()) %>% # Arranging columns
      ungroup()
  }  
  #-----Cell type-level Resolution----------------------------------------------
  else if (resolution == "Ct"){
    df <- connections %>% group_by(pre_cell_type, post_cell_type) %>% # Actual Grouping
      summarise(n_synapses = sum(n_synapses),
                across(-c(n_synapses), # Grouping columns are ignored. Drop n_synapses and any other desired columns.
                       ~ ifelse(n() > 1, paste(sort(unique(.x)), collapse = ", "), .x) # Saves all remaining columns by concatenating.
                )
      ) %>%
      mutate(from = paste0(pre_cell_type),
             to = paste0(post_cell_type)) %>% # Keep "from" "to" for sake of consistency
      select(from, to, n_synapses, everything()) %>% # Arranging columns
      ungroup()
    
  }  
  #-----Class-level Resolution----------------------------------------------
  else if (resolution == "Class"){
    df <- connections %>% group_by(pre_class, post_class) %>% # Actual Grouping
      summarise(n_synapses = sum(n_synapses),
                across(-c(n_synapses), # Grouping columns are ignored. Drop n_synapses and any other desired columns.
                       ~ ifelse(n() > 1, paste(sort(unique(.x)), collapse = ", "), .x) # Saves all remaining columns by concatenating.
                )
      ) %>%
      mutate(from = paste0(pre_class),
             to = paste0(post_class)) %>% # Keep "from" "to" for sake of consistency
      select(from, to, n_synapses, everything()) %>% # Arranging columns
      ungroup()
    
  } else {
    warning("Please select from resolutions: Neuron, CtSN, CtN, CtS, Ct, Class. (Cell type - Side - Neuropil, Cell type - Neuropil, Cell type - Side, Cell type, Class)")
  }
  
  # Remove rows with NA post or pre cell types
  if(CTna.rm == "Post"){
    df <- df %>% filter(!grepl("NA", post_cell_type))# Toss NA cell types when grouping by cell types.
  } else if(CTna.rm == "Pre"){
    df <- df %>% filter(!grepl("NA", pre_cell_type))# Toss NA cell types when grouping by cell types.
  } else if(CTna.rm == "Both"){
    df <- df %>% filter(!grepl("NA", pre_cell_type),
                        !grepl("NA", post_cell_type))# Toss NA cell types when grouping by cell types.
  } else if(CTna.rm == "Allow"){
    # Does nothing.
  } else {
    warning("Please select from 'Pre' or 'Post' cell types to check for NA and remove.")
  }
  
  return(df)
}

#-------------------------------------------------------------------------------
# Makes "from" or "to" unique to analyze individual nodes.
#-------------------------------------------------------------------------------
#
# Input: 
# Tibble with at least either columns:
# to, n_synapses, position, post_super_class, post_cell_type
# from, n_synapses, position, pre_super_class, pre_cell_type
#-------------------------------------------------------------------------------
unique_outputs <- function(connections){
  output <- connections %>%
    lazy_dt() %>%
    group_by(to) %>% # Actual Grouping
    summarise(n_synapses = sum(n_synapses),
              across(-n_synapses, # Grouping columns are ignored. 
                     ~ paste(sort(unique(.x)), collapse = ", ") # Saves all remaining columns by concatenating.
              )
    ) %>%
    select(to, n_synapses, position, post_super_class, post_cell_type, everything()) %>% #Order columns
    #arrange(desc(n_synapses)) %>% #Sort
    ungroup() %>%
    as_tibble()
  return(output)
}

unique_inputs <- function(connections){
  input <- connections %>%
    lazy_dt() %>%
    group_by(from) %>% # Actual Grouping
    summarise(n_synapses = sum(n_synapses),
              across(-n_synapses, # Grouping columns are ignored. 
                     ~ paste(sort(unique(.x)), collapse = ", ") # Saves all remaining columns by concatenating.
              )
    ) %>%
    select(from, n_synapses, position, pre_super_class, pre_cell_type, everything()) %>% #Order columns
    #arrange(desc(n_synapses)) %>% #Sort
    ungroup() %>%
    as_tibble()
  return(input)
}

#-------------------------------------------------------------------------------
# Filters a Neuron-Neuron connectivity table to top *n* cell types, per super class.
#-------------------------------------------------------------------------------
#
# Input: 
# Tibble with at least either columns:
# post_root_id, n_synapses, post_cell_type, post_super_class, pre_cell_type (only for CTna.rm)
# pre_root_id, n_synapses, pre_cell_type, pre_super_class, post_cell_type (only for CTna.rm)
#
# top: 
# Top *n* to slice_max(), without ties. "all" to ignore.
#
# by:
# Ct (Cell Type)
#
# group:
# super_class
#
# CTna.rm:
# Post - removes all rows with NA post cell type
# Pre - removes all rows with NA pre cell type
# Both - removes all rows with NA cell type
# Allow - keeps NA Cell type
#-------------------------------------------------------------------------------
filter_outputs <- function (df, top, by = "Ct", group = "super_class", CTna.rm = "Allow")
{
  filter <- df
  
  # Removes NA Cell Types
  if(CTna.rm == "Post"){
    filter <- filter %>% filter(!grepl("NA", post_cell_type))# Toss NA cell types when grouping by cell types.
  } else if(CTna.rm == "Pre"){
    filter <- filter %>% filter(!grepl("NA", pre_cell_type))# Toss NA cell types when grouping by cell types.
  } else if(CTna.rm == "Both"){
    filter <- filter %>% filter(!grepl("NA", pre_cell_type),
                                !grepl("NA", post_cell_type))# Toss NA cell types when grouping by cell types.
  } else if(CTna.rm == "Allow"){
    # Does nothing.
  } else {
    warning("Please select from 'Pre' or 'Post' cell types to check for NA and remove.")
  }
  
  # Super_class is a superset of Cell type.
  # Groups by cell type to get top n cell types.
  if(group == "super_class"){
    filter <- filter %>% group_by(post_super_class)
  } else{
    warning("Please choose between: 'super_class'")
  }
  if(by == "Ct"){
    filter <- filter %>% group_by(post_cell_type, .add = TRUE)
  } else{
    warning("Please choose between: 'Ct' (Cell Type)")
  }
  
  #Summarises synapses and orders. 
  filter <- filter %>%
    summarise(n_synapses = sum(n_synapses),
              neurons = n_distinct(post_root_id))
  
  #Gets a top X, or returns all rows.
  if(top == "all"){
  filter <- filter %>%
    arrange(desc(n_synapses))
  } else {
  filter <- filter %>%
    slice_max(order_by = n_synapses, n = top, with_ties = FALSE)
  }
  
  filter <- filter %>%
    ungroup() %>% pull(post_cell_type)
  
  df <- df %>% filter(post_cell_type %in% filter)
  
  return(df)
}

filter_inputs <- function (df, top, by = "Ct", group = "super_class", CTna.rm = "Allow")
{
  filter <- df
  
  # Removes NA Cell Types
  if(CTna.rm == "Pre"){
    filter <- filter %>% filter(!grepl("NA", pre_cell_type))# Toss NA cell types when grouping by cell types.
  } else if(CTna.rm == "Post"){
    filter <- filter %>% filter(!grepl("NA", post_cell_type))# Toss NA cell types when grouping by cell types.
  } else if(CTna.rm == "Both"){
    filter <- filter %>% filter(!grepl("NA", post_cell_type),
                                !grepl("NA", pre_cell_type))# Toss NA cell types when grouping by cell types.
  } else if(CTna.rm == "Allow"){
    # Does nothing.
  } else {
    warning("Please select from 'Post' or 'Pre' cell types to check for NA and remove.")
  }
  
  # Super_class is a superset of Cell type.
  # Groups by cell type to get top n cell types.
  if(group == "super_class"){
    filter <- filter %>% group_by(pre_super_class)
  } else{
    warning("Please choose between: 'super_class'")
  }
  if(by == "Ct"){
    filter <- filter %>% group_by(pre_cell_type, .add = TRUE)
  } else{
    warning("Please choose between: 'Ct' (Cell Type)")
  }
  
  #Summarises synapses and orders. 
  filter <- filter %>%
    summarise(n_synapses = sum(n_synapses),
              neurons = n_distinct(pre_root_id))
  
  #Gets a top X, or returns all rows.
  if(top == "all"){
    filter <- filter %>%
      arrange(desc(n_synapses))
  } else {
    filter <- filter %>%
      slice_max(order_by = n_synapses, n = top, with_ties = FALSE)
  }
  
  filter <- filter %>%
    ungroup() %>% pull(pre_cell_type)
  
  df <- df %>% filter(pre_cell_type %in% filter)
  
  return(df)
}
#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------
# END FUNs
#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------


