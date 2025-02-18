#-------------------------------------------------------------------------------
# Subsets a 2HD Hive Plot Graph by Super Class, with NT or Synaptic Weight
#-------------------------------------------------------------------------------
#
# Input: 
# edges: output_edges from 04_hive_plots-output.R
# nodes: output_nodes from 04_hive_plots-output.R
#
# super_class: any of 9 super_class (ascending, central, visual_projection...)
#
# edge_color: "nt" or "synapse"
#
#-------------------------------------------------------------------------------

remove_bright <- function(x, from) { # Use with rescaler = remove_bright in colorbrewer
  scales::rescale(x, to = c(0.2, 1))  # Excludes extreme brights that don't show up on white
}
log2_breaks <- function(min_val, max_val) {
  # Powers of 2 for log2 scaled synapse edges
  power_breaks <- 2^(floor(log2(min_val)):ceiling(log2(max_val)))
  # Include min and max explicitly if they aren't powers of 2
  unique(c(min_val, power_breaks[power_breaks > min_val & power_breaks < max_val], max_val))
}

hive_plot_2HD_subset <- function(edges, nodes, super_class, edge_color){
  
  # Get list of nodes for disynaptic [super_class] and their inputs (1HD)
  filter_list <- edges %>% filter(position == "2HD" & post_super_class == super_class) %>% select(to, from) %>% unique() %>% unlist() %>% as.character()
  
  # Add "Show" value for only edges to these nodes.
  output_edges_2HD <- edges %>% mutate(show = ifelse(to %in% filter_list, 1, 0))
  # Need to reduce values for un-shown values as to not inflate the scale
  output_edges_2HD <- output_edges_2HD %>% mutate(n_synapses = ifelse(show == 0, min(n_synapses[show == 1]), n_synapses))
  
  # Toss all non-participating super classes.
  # Toss all non-participating 1 HD, without at least one edge in that super class.
  # Toss all other 2HD, by definition we're focusing on one 2HD super class.
  temp_filter <- output_edges_2HD %>% filter(position == "1HD" & show == 1) %>% pull(post_super_class) %>% unique()
  output_edges_2HD <- output_edges_2HD %>% 
    filter(position == "1HD" & post_super_class %in% temp_filter | position == "2HD" & post_super_class == super_class)
  
  # as_tbl_graph
  output_graph <- output_edges_2HD %>% as_tbl_graph()
  output_graph <- left_join(output_graph, nodes, join_by("name" == "node"))
  
  #----
  
  hive <- ggraph(output_graph, "hive", axis = position, divide.by = super_class, sort.by = n_synapses)
  
  if(edge_color == "synapse"){
    hive <- hive + geom_edge_hive(aes(color = n_synapses, linetype = as.factor(show)), linewidth = 1, alpha = 0.6, arrow = arrow()) +
      scale_edge_color_distiller(palette = "PuBu", direction = 1, rescaler = remove_bright,
                                 transform = "log2",
                                 guide = guide_colourbar(available_aes = "edge_colour"),
                                 breaks = log2_breaks(
                                   min(output_edges_2HD$n_synapses),
                                   max(output_edges_2HD$n_synapses)))
  } else if(edge_color == "nt"){
    hive <- hive + geom_edge_hive(aes(color = pre_nt_type, linetype = as.factor(show)), linewidth = 1, alpha = 0.6, arrow = arrow()) +
      scale_edge_color_manual(values = nt_colors)
  } else {
    warning("Please choose \"synapse\" or \"nt\" for edge_color.")
  }
  
  hive <- hive + geom_axis_hive(linewidth = 2, label = FALSE) +
    geom_node_point(color = "black", shape = 21, aes(fill = super_class), size = 4) +
    
    scale_edge_linetype_manual(values = c("blank", "solid")) +
    scale_fill_manual(values = sc_colors) +
    
    theme(panel.background = element_blank(),
          legend.key.size = unit(1.4, 'cm'),
          legend.title = element_text(size=15), #change legend title font size
          legend.text = element_text(size=11)) +
    scale_x_continuous(expand = expansion(c(.1, .30))) + #so node_text isn't cut off
    coord_fixed() +
    
    geom_node_text(aes(label = cell_type, angle = ifelse(position == "1HD", 0, 30)), size = 5, hjust = 1, nudge_x = -0.02, repel = FALSE)
  
  
  print(hive)
}
#-------------------------------------------------------------------------------
hive_plot_2HU_subset <- function(edges, nodes, super_class, edge_color){
  
  # Get list of nodes for disynaptic [super_class] and their outputs (1HU)
  filter_list <- edges %>% filter(position == "2HU" & pre_super_class == super_class) %>% select(to, from) %>% unique() %>% unlist() %>% as.character()
  
  # Add "Show" value for only edges to these nodes.
  input_edges_2HU <- edges %>% mutate(show = ifelse(from %in% filter_list, 1, 0))
  # Need to reduce values for un-shown values as to not inflate the scale
  input_edges_2HU <- input_edges_2HU %>% mutate(n_synapses = ifelse(show == 0, min(n_synapses[show == 1]), n_synapses))
  
  # Toss all non-participating super classes.
  # Toss all non-participating 1 HU, without at least one edge in that super class.
  # Toss all other 2HU, by definition we're focusing on one 2HU super class.
  temp_filter <- input_edges_2HU %>% filter(position == "1HU" & show == 1) %>% pull(pre_super_class) %>% unique()
  input_edges_2HU <- input_edges_2HU %>% 
    filter(position == "1HU" & pre_super_class %in% temp_filter | position == "2HU" & pre_super_class == super_class)
  
  # as_tbl_graph
  input_graph <- input_edges_2HU %>% as_tbl_graph()
  input_graph <- left_join(input_graph, nodes, join_by("name" == "node"))
  
  #----
  
  hive <- ggraph(input_graph, "hive", axis = position, divide.by = super_class, sort.by = n_synapses)
  
  if(edge_color == "synapse"){
    hive <- hive + geom_edge_hive(aes(color = n_synapses, linetype = as.factor(show)), linewidth = 1, alpha = 0.6, arrow = arrow()) +
      scale_edge_color_distiller(palette = "PuBu", direction = 1, rescaler = remove_bright,
                                 transform = "log2",
                                 guide = guide_colourbar(available_aes = "edge_colour"),
                                 breaks = log2_breaks(
                                   min(input_edges_2HU$n_synapses),
                                   max(input_edges_2HU$n_synapses)))
  } else if(edge_color == "nt"){
    hive <- hive + geom_edge_hive(aes(color = pre_nt_type, linetype = as.factor(show)), linewidth = 1, alpha = 0.6, arrow = arrow()) +
      scale_edge_color_manual(values = nt_colors)
  } else {
    warning("Please choose \"synapse\" or \"nt\" for edge_color.")
  }
  
  hive <- hive + geom_axis_hive(linewidth = 2, label = FALSE) +
    geom_node_point(color = "black", shape = 21, aes(fill = super_class), size = 4) +
    
    scale_edge_linetype_manual(values = c("blank", "solid")) +
    scale_fill_manual(values = sc_colors) +
    
    theme(panel.background = element_blank(),
          legend.key.size = unit(1.4, 'cm'),
          legend.title = element_text(size=15), #change legend title font size
          legend.text = element_text(size=11)) +
    scale_x_continuous(expand = expansion(c(.1, .30))) + #so node_text isn't cut off
    coord_fixed() +
    
    geom_node_text(aes(label = cell_type, angle = ifelse(position == "1HU", 0, 300)), size = 5, hjust = 0, nudge_x = 0.01, nudge_y = -0.01, repel = FALSE)
  
  
  print(hive)
}
