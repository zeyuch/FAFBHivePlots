#----08_hive_plots-input-all----
#-------------------------------------------------------------------------------
# Run: 01_setup.R
# Creates disynaptic network graph of all 1 hop and major cell types 2 hop in a hive plot
# Modified to work with disynaptic_top10_all-monosyn.R
# 12-16-24 Changed to only focus on v783
#-------------------------------------------------------------------------------
# set variables:----------------------------------------------------------------
sc_colors <- c("ascending" = "#4232A9",
               "central" = "#70B04F",
               "descending" = "#FFC800",
               "endocrine" = "#a78e3f",
               "motor" = "#bf61b8",
               "sensory" = "#3ADEFF",
               "optic" = "#912635",
               "visual_centrifugal" = "#cd5776",
               "visual_projection" = "#cc643d")

nt_colors <- c("ACH" = "#cc5142",
               "GLUT" = "#64ac48",
               "GABA" = "#6980ce", 
               "DA" = "#9a963f",
               "SER" = "#4aac8d",
               "OCT" = "#c75980",
               "Uncertain" = "#b460bd",
               "Multiple" = "#c98542")

write_plots <- TRUE #Save new files or not
read_RDS <- FALSE
#-------------------------------------------------------------------------------

if(read_RDS){
  NOI_data <- readRDS(file = paste0(input_path, "tmp/NOI_data", ".rds"))
  input_1HU_s5_byCt_all_noNA <- readRDS(file = paste0(input_path, "tmp/input_1HU_s5_byCt_all_noNA", ".rds"))
  input_2HU_s5_from_all_byCt_t10Ct_noNA <- readRDS(file = paste0(input_path, "tmp/input_2HU_s5_from_all_byCt_t10Ct_noNA", ".rds"))
}

if(!dir.exists(file.path(paste0(output_path, "hive_plots")))){
  dir.create(file.path(paste0(output_path, "hive_plots")))
}
if(!dir.exists(file.path(paste0(output_path, "hive_plots/svg")))){
  dir.create(file.path(paste0(output_path, "hive_plots/svg")))
}
if(!dir.exists(file.path(paste0(output_path, "hive_plots/subset")))){
  dir.create(file.path(paste0(output_path, "hive_plots/subset")))
}
if(!dir.exists(file.path(paste0(output_path, "hive_plots/subset/svg/")))){
  dir.create(file.path(paste0(output_path, "hive_plots/subset/svg/")))
}

source("functions-FAFB.R")
source("functions-hive_plot.R")

remove_bright <- function(x, from) { # Use with rescaler = remove_bright in colorbrewer
  scales::rescale(x, to = c(0.2, 1))  # Excludes extreme brights that don't show up on white
}
log2_breaks <- function(min_val, max_val) {
  # Powers of 2 for log2 scaled synapse edges
  power_breaks <- 2^(floor(log2(min_val)):ceiling(log2(max_val)))
  # Include min and max explicitly if they aren't powers of 2
  unique(c(min_val, power_breaks[power_breaks > min_val & power_breaks < max_val], max_val))
}
#-------------------------------------------------------------------------------
# Hive Plot prep: inputs
#-------------------------------------------------------------------------------

# Create Node Data
input_1HU_s5_byCt_all_noNA_Nodes <- input_1HU_s5_byCt_all_noNA %>% map(~ unique_inputs(.x))
input_2HU_s5_from_all_byCt_t10Ct_noNA_Nodes <- input_2HU_s5_from_all_byCt_t10Ct_noNA %>% map(~ unique_inputs(.x))

# Assign edges and nodes
input_edges <- map2(input_1HU_s5_byCt_all_noNA, input_2HU_s5_from_all_byCt_t10Ct_noNA, ~ bind_rows(.x, .y))
input_nodes <- map2(input_1HU_s5_byCt_all_noNA_Nodes, input_2HU_s5_from_all_byCt_t10Ct_noNA_Nodes, ~ bind_rows(.x, .y))

# Shaping data for hive plot: --------------------------------------------------

# Condense nt_types to a single value, for those with conflicting NTs
input_edges <- input_edges %>% map(~ .x %>%
                                     mutate(
                                       post_nt_type = case_when(
                                         str_detect(post_nt_type, "(LC)") | str_detect(post_nt_type, "Unknown") ~ "Uncertain",
                                         str_detect(post_nt_type, ",") ~ "Multiple",
                                         TRUE ~ post_nt_type),
                                       pre_nt_type = case_when(
                                         str_detect(pre_nt_type, "(LC)") | str_detect(pre_nt_type, "Unknown") ~ "Uncertain",
                                         str_detect(pre_nt_type, ",") ~ "Multiple",
                                         TRUE ~ pre_nt_type))
)
input_nodes <- input_nodes %>% map(~ .x %>%
                                     mutate(
                                       post_nt_type = case_when(
                                         str_detect(post_nt_type, "(LC)") | str_detect(post_nt_type, "Unknown") ~ "Uncertain",
                                         str_detect(post_nt_type, ",") ~ "Multiple",
                                         TRUE ~ post_nt_type),
                                       pre_nt_type = case_when(
                                         str_detect(pre_nt_type, "(LC)") | str_detect(pre_nt_type, "Unknown") ~ "Uncertain",
                                         str_detect(pre_nt_type, ",") ~ "Multiple",
                                         TRUE ~ pre_nt_type))
)


# Append position to differentiate the same cells so arrows don't go backwards
input_edges <- input_edges %>% map(~ .x %>% 
                                     mutate(to = case_when(
                                       position == "1HU" ~ paste(to, "Origin", sep = "_"),
                                       position == "2HU" ~ paste(to, "1HU", sep = "_")
                                     ),
                                     from = paste(from, position, sep = "_"),
                                     .before = 1))

# Append nodes to match edge names
input_nodes <- input_nodes %>% map(~ .x %>% 
                                     mutate(node = paste(from, position, sep = "_"),
                                            .before = 1))

# Remove post node data and "from" "to" from pre nodes
input_nodes <- input_nodes %>% map(~ .x %>%
                                     select(-starts_with("post_"), -from, -to))

# Rename columns to get rid of "pre_"
input_nodes <- input_nodes %>% map(~ .x %>%
                                     rename_with(
                                       ~ sub("^pre_", "", .x)))

# Appending on NOI annotations: ------------------------------------------------
NOI_data_Ct <- NOI_data %>% group_by(cell_type) %>% # Actual Grouping
  summarise(across(everything(), # Grouping columns are ignored. Picks all columns.
                   ~ ifelse(n() > 1, paste(sort(unique(.x)), collapse = ", "), .x) # Saves all remaining columns by concatenating.
  )
  ) %>%
  mutate(node = paste0(cell_type, "_", position)) %>% # Adding on position to match column names with rest of nodes.
  select(node, everything()) %>% # Arranging columns
  ungroup()

# Append classifications for NOIs
input_nodes <- input_nodes %>%
  map(~ .x %>%
        bind_rows(NOI_data_Ct))

# Set node order to control axis order
input_nodes <- input_nodes %>% map(~ {
  .x$position <- factor(.x$position, levels = c("1HU", "Origin", "2HU"))
  .x
})

input_graph <- input_edges %>% map(~ as_tbl_graph(.x))
input_graph <- map2(input_graph, input_nodes, ~ left_join(.x, .y, join_by("name" == "node")))

synapse_scale <- input_edges %>% map(~ c(min(.x$n_synapses),
                                         mean(c(min(.x$n_synapses), max(.x$n_synapses))), 
                                         max(.x$n_synapses)))
#-------------------------------------------------------------------------------
# Hive Plots: v783 no NA inputs - Synapse Weight
#-------------------------------------------------------------------------------

input_hive <- ggraph(input_graph$v783_s5, "hive", axis = position, divide.by = super_class, sort.by = n_synapses) +
  geom_edge_hive(aes(color = n_synapses), linewidth = 1, alpha = 0.6, arrow = arrow()) +
  geom_axis_hive(size = 2, label = FALSE) +
  geom_node_point(color = "black", shape = 21, aes(fill = super_class), size = 4) +
  
  scale_fill_manual(values = sc_colors) +
  scale_edge_color_distiller(palette = "PuBu", direction = 1, rescaler = remove_bright,
                             guide = guide_colourbar(available_aes = "edge_colour"),
                             breaks = synapse_scale$v783_s5) +
  
  theme(panel.background = element_blank(),
        legend.key.size = unit(1.4, 'cm'),
        legend.title = element_text(size=15), #change legend title font size
        legend.text = element_text(size=11)) +
  scale_x_continuous(expand = expansion(c(.1, .30))) + #so node_text isn't cut off
  coord_fixed()

# preview: Add text later, allows for smaller text for faceted
print(input_hive)

input_hive + 
  geom_node_text(aes(label = cell_type, angle = ifelse(position == "1HU", 0, 300)), size = 5, hjust = 0, nudge_x = 0.01, nudge_y = -0.01, repel = FALSE)
if(write_plots){
  ggsave(paste0(output_path, "/hive_plots/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA.pdf"), width  =  8.1*3.5, height =  7.6*3.5, units  =  "in", limitsize = FALSE)
  ggsave(paste0(output_path, "/hive_plots/svg/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA.svg"), width  =  8.1*3.5, height =  7.6*3.5, units  =  "in", limitsize = FALSE)
}

input_hive +
  facet_edges(~`pre_super_class`) + 
  geom_node_text(aes(label = cell_type, angle = ifelse(position == "1HU", 0, 300)), size = 3, hjust = 0, nudge_x = 0.01, nudge_y = -0.01, repel = FALSE)
if(write_plots){
  ggsave(paste0(output_path, "/hive_plots/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_By-Super-Class.pdf"), width  =  8.1*6, height =  7.6*6, units  =  "in", limitsize = FALSE)
  ggsave(paste0(output_path, "/hive_plots/svg/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_By-Super-Class.svg"), width  =  8.1*6, height =  7.6*6, units  =  "in", limitsize = FALSE)
}

input_hive +
  facet_edges(~`post_super_class`+ `post_cell_type`) + 
  geom_node_text(aes(label = cell_type, angle = ifelse(position == "1HU", 0, 300)), size = 3, hjust = 0, nudge_x = 0.01, nudge_y = -0.01, repel = FALSE)
if(write_plots){
  ggsave(paste0(output_path, "/hive_plots/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_post-Cell-Types.pdf"), width  =  8.1*8, height =  7.6*8, units  =  "in", limitsize = FALSE)
  ggsave(paste0(output_path, "/hive_plots/svg/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_post-Cell-Types.svg"), width  =  8.1*8, height =  7.6*8, units  =  "in", limitsize = FALSE)
}

#-------------------------------------------------------------------------------
# Hive Plots: v783 no NA inputs - Synapse Weight
#-------------------------------------------------------------------------------

input_hive <- ggraph(input_graph$v783_s5, "hive", axis = position, divide.by = super_class, sort.by = n_synapses) +
  geom_edge_hive(aes(color = n_synapses), linewidth = 1, alpha = 0.6, arrow = arrow()) +
  geom_axis_hive(size = 2, label = FALSE) +
  geom_node_point(color = "black", shape = 21, aes(fill = super_class), size = 4) +
  
  scale_fill_manual(values = sc_colors) +
  scale_edge_color_distiller(palette = "PuBu", direction = 1, rescaler = remove_bright,
                             guide = guide_colourbar(available_aes = "edge_colour"),
                             breaks = synapse_scale$v783_s5) +  
  
  theme(panel.background = element_blank(),
        legend.key.size = unit(1.4, 'cm'),
        legend.title = element_text(size=15), #change legend title font size
        legend.text = element_text(size=11)) +
  scale_x_continuous(expand = expansion(c(.1, .30))) + #so node_text isn't cut off
  coord_fixed()

# preview: Add text later, allows for smaller text for faceted
print(input_hive)

input_hive + 
  geom_node_text(aes(label = cell_type, angle = ifelse(position == "1HU", 0, 300)), size = 5, hjust = 0, nudge_x = 0.01, nudge_y = -0.01, repel = FALSE)
if(write_plots){
  ggsave(paste0(output_path, "/hive_plots/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA.pdf"), width  =  8.1*3.5, height =  7.6*3.5, units  =  "in", limitsize = FALSE)
  ggsave(paste0(output_path, "/hive_plots/svg/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA.svg"), width  =  8.1*3.5, height =  7.6*3.5, units  =  "in", limitsize = FALSE)
}

input_hive +
  facet_edges(~`pre_super_class`) +
  geom_node_text(aes(label = cell_type, angle = ifelse(position == "1HU", 0, 300)), size = 3, hjust = 0, nudge_x = 0.01, nudge_y = -0.01, repel = FALSE)
if(write_plots){
  ggsave(paste0(output_path, "/hive_plots/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_By-Super-Class.pdf"), width  =  8.1*8, height =  7.6*8, units  =  "in", limitsize = FALSE)
  ggsave(paste0(output_path, "/hive_plots/svg/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_By-Super-Class.svg"), width  =  8.1*8, height =  7.6*8, units  =  "in", limitsize = FALSE)
}

input_hive +
  facet_edges(~`post_super_class`+ `post_cell_type`) + 
  geom_node_text(aes(label = cell_type, angle = ifelse(position == "1HU", 0, 300)), size = 3, hjust = 0, nudge_x = 0.01, nudge_y = -0.01, repel = FALSE)
if(write_plots){
  ggsave(paste0(output_path, "/hive_plots/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_post-Cell-Types.pdf"), width  =  8.1*12, height =  7.6*12, units  =  "in", limitsize = FALSE)
  ggsave(paste0(output_path, "/hive_plots/svg/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_post-Cell-Types.svg"), width  =  8.1*12, height =  7.6*12, units  =  "in", limitsize = FALSE)
}
#-------------------------------------------------------------------------------
# Hive Plots: v783 no NA inputs - NT Types
#-------------------------------------------------------------------------------

input_hive <- ggraph(input_graph$v783_s5, "hive", axis = position, divide.by = super_class, sort.by = n_synapses) +
  geom_edge_hive(aes(color = pre_nt_type), linewidth = 1, alpha = 0.6, arrow = arrow()) +
  geom_axis_hive(size = 2, label = FALSE) +
  geom_node_point(color = "black", shape = 21, aes(fill = super_class), size = 4) +
  
  scale_fill_manual(values = sc_colors) +
  scale_edge_color_manual(values = nt_colors)+
  
  theme(panel.background = element_blank(),
        legend.key.size = unit(1.4, 'cm'),
        legend.title = element_text(size=15), #change legend title font size
        legend.text = element_text(size=11)) +
  scale_x_continuous(expand = expansion(c(.1, .30))) + #so node_text isn't cut off
  coord_fixed()

# preview: Add text later, allows for smaller text for faceted
print(input_hive)

input_hive + 
  geom_node_text(aes(label = cell_type, angle = ifelse(position == "1HU", 0, 300)), size = 5, hjust = 0, nudge_x = 0.01, nudge_y = -0.01, repel = FALSE)
if(write_plots){
  ggsave(paste0(output_path, "/hive_plots/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA-NTcolors.pdf"), width  =  8.1*3.5, height =  7.6*3.5, units  =  "in", limitsize = FALSE)
  ggsave(paste0(output_path, "/hive_plots/svg/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA-NTcolors.svg"), width  =  8.1*3.5, height =  7.6*3.5, units  =  "in", limitsize = FALSE)
}

input_hive +
  facet_edges(~`pre_super_class`) + 
  geom_node_text(aes(label = cell_type, angle = ifelse(position == "1HU", 0, 300)), size = 3, hjust = 0, nudge_x = 0.01, nudge_y = -0.01, repel = FALSE)
if(write_plots){
  ggsave(paste0(output_path, "/hive_plots/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_By-Super-Class-NTcolors.pdf"), width  =  8.1*6, height =  7.6*6, units  =  "in", limitsize = FALSE)
  ggsave(paste0(output_path, "/hive_plots/svg/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_By-Super-Class-NTcolors.svg"), width  =  8.1*6, height =  7.6*6, units  =  "in", limitsize = FALSE)
}

input_hive +
  facet_edges(~`post_super_class`+ `post_cell_type`) + 
  geom_node_text(aes(label = cell_type, angle = ifelse(position == "1HU", 0, 300)), size = 3, hjust = 0, nudge_x = 0.01, nudge_y = -0.01, repel = FALSE)
if(write_plots){
  ggsave(paste0(output_path, "/hive_plots/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_post-Cell-Types-NTcolors.pdf"), width  =  8.1*8, height =  7.6*8, units  =  "in", limitsize = FALSE)
  ggsave(paste0(output_path, "/hive_plots/svg/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_post-Cell-Types-NTcolors.svg"), width  =  8.1*8, height =  7.6*8, units  =  "in", limitsize = FALSE)
}

#-------------------------------------------------------------------------------
# Hive Plots: v783 no NA inputs - NT Types
#-------------------------------------------------------------------------------

input_hive <- ggraph(input_graph$v783_s5, "hive", axis = position, divide.by = super_class, sort.by = n_synapses) +
  geom_edge_hive(aes(color = pre_nt_type), linewidth = 1, alpha = 0.6, arrow = arrow()) +
  geom_axis_hive(size = 2, label = FALSE) +
  geom_node_point(color = "black", shape = 21, aes(fill = super_class), size = 4) +
  
  scale_fill_manual(values = sc_colors) +
  scale_edge_color_manual(values = nt_colors)+
  
  theme(panel.background = element_blank(),
        legend.key.size = unit(1.4, 'cm'),
        legend.title = element_text(size=15), #change legend title font size
        legend.text = element_text(size=11)) +
  scale_x_continuous(expand = expansion(c(.1, .30))) + #so node_text isn't cut off
  coord_fixed()

# preview: Add text later, allows for smaller text for faceted
print(input_hive)

input_hive + 
  geom_node_text(aes(label = cell_type, angle = ifelse(position == "1HU", 0, 300)), size = 5, hjust = 0, nudge_x = 0.01, nudge_y = -0.01, repel = FALSE)
if(write_plots){
  ggsave(paste0(output_path, "/hive_plots/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA-NTcolors.pdf"), width  =  8.1*3.5, height =  7.6*3.5, units  =  "in", limitsize = FALSE)
  ggsave(paste0(output_path, "/hive_plots/svg/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA-NTcolors.svg"), width  =  8.1*3.5, height =  7.6*3.5, units  =  "in", limitsize = FALSE)
}

input_hive +
  facet_edges(~`pre_super_class`) + 
  geom_node_text(aes(label = cell_type, angle = ifelse(position == "1HU", 0, 300)), size = 3, hjust = 0, nudge_x = 0.01, nudge_y = -0.01, repel = FALSE)
if(write_plots){
  ggsave(paste0(output_path, "/hive_plots/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_By-Super-Class-NTcolors.pdf"), width  =  8.1*8, height =  7.6*8, units  =  "in", limitsize = FALSE)
  ggsave(paste0(output_path, "/hive_plots/svg/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_By-Super-Class-NTcolors.svg"), width  =  8.1*8, height =  7.6*8, units  =  "in", limitsize = FALSE)
}

input_hive +
  facet_edges(~`post_super_class`+ `post_cell_type`) + 
  geom_node_text(aes(label = cell_type, angle = ifelse(position == "1HU", 0, 300)), size = 3, hjust = 0, nudge_x = 0.01, nudge_y = -0.01, repel = FALSE)
if(write_plots){
  ggsave(paste0(output_path, "/hive_plots/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_post-Cell-Types-NTcolors.pdf"), width  =  8.1*12, height =  7.6*12, units  =  "in", limitsize = FALSE)
  ggsave(paste0(output_path, "/hive_plots/svg/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_post-Cell-Types-NTcolors.svg"), width  =  8.1*12, height =  7.6*12, units  =  "in", limitsize = FALSE)
}

#-------------------------------------------------------------------------------
# Hive Plots Subsets: v783 All Existing Super Class Inputs
#-------------------------------------------------------------------------------
for (i in input_edges$v783_s5 %>% pull(pre_super_class) %>% unique()){
  hive_plot_2HU_subset(input_edges$v783_s5, input_nodes$v783_s5, i, "synapse")
  if(write_plots){
    ggsave(paste0(output_path, "/hive_plots/subset/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_", i, ".pdf"),
           width  =  8.1*1.5, height =  7.6*1.5, units  =  "in", limitsize = FALSE)
    ggsave(paste0(output_path, "/hive_plots/subset/svg/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA", i, ".svg"),
           width  =  8.1*1.5, height =  7.6*1.5, units  =  "in", limitsize = FALSE)
  }
  hive_plot_2HU_subset(input_edges$v783_s5, input_nodes$v783_s5, i, "nt")
  if(write_plots){
    ggsave(paste0(output_path, "/hive_plots/subset/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA_", i, "-NT.pdf"),
           width  =  8.1*1.5, height =  7.6*1.5, units  =  "in", limitsize = FALSE)
    ggsave(paste0(output_path, "/hive_plots/subset/svg/", neuron_filename, "_Input_Hive_AllToT10_v783_noNA", i, "-NT.svg"),
           width  =  8.1*1.5, height =  7.6*1.5, units  =  "in", limitsize = FALSE)
  }
}

