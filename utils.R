library(rstatix)
library(dplyr)
library(ggplot2)

get_top_metabolites_consensus <- function(modules, MM, min_MM = 0.7, nSets=3, minSets = nSets) {
  # get all metabolites with at least min_MM membership to specified modules in at least two of the three dataset
  results <- list()
  
  for (module in modules) {
    for (set in 1:nSets) {
      #print(paste0("Working on set ", set))
      
      mm_values <- MM[[set]][,module]
      
      df <- data.frame(
        metabolite = rownames(MM[[set]]),
        module = module,
        MM = mm_values,
        set = set
      )
      
      df_top <- df[abs(df$MM) > min_MM, ]
      
      print(paste0("Found ", nrow(df_top), " metabolites for ", module, " in set ", set))
      idx <- paste0("set", set,".",module)
      results[[idx]] <- df_top
      
    }
  }
  
  final <- do.call(rbind, results)
  
  final_filtered <- final %>%
    group_by(module, metabolite) %>%
    filter(n_distinct(set) >= minSets) %>%
    ungroup()
  
  nMetab <- final_filtered

  return(final_filtered)
}

#=========================================================================================
#=========================================================================================

get_top_metabolites <- function(modules, MM, top_n = 20, min_MM = 0.7) {
  
  results <- list()
  
  for (module in modules) {
    
    #column <- gsub("ME", "MM", module)
    
    mm_values <- MM[, module]
    
    df <- data.frame(
      metabolite = rownames(MM),
      module = module,
      MM = mm_values
    )
    
    # rank by absolute MM
    df_top <- df[abs(df$MM) > min_MM, ]
    
    # keep top N
    #df_top <- head(df, top_n)
    
    results[[module]] <- df_top
  }
  
  return(do.call(rbind, results))
}

#=========================================================================================
#=========================================================================================

map_ion_to_hmdb <- function(ion_ids, excel_path="../data/annotations.xlsx", ion_col = "ionIdx", hmdb_col = "HMDB ids") {
  
  # Read Excel file
  annotation <- readxl::read_excel(excel_path)
  
  # Create named vector for lookup
  mapping <- setNames(annotation[[hmdb_col]], annotation[[ion_col]])
  
  # Map ion IDs to HMDB IDs
  ion_keys <- gsub("Idx_","",ion_ids)
  hmdb_ids <- mapping[ion_keys]
  
  hmdb_list <- str_split(hmdb_ids, ";") |> sapply(function(x) x[1])
  
  # Replace NA for missing matches (optional)
  hmdb_list[is.na(hmdb_list)] <- NA
  
  return(unname(hmdb_list))
}

#=========================================================================================
#=========================================================================================

map_ion_to_label <- function(ion_ids, excel_path="../data/annotations.xlsx", ion_col = "ionIdx", label_col = "label (bona fide)") {
  
  # Read Excel file
  annotation <- readxl::read_excel(excel_path)
  
  # Create named vector for lookup
  mapping <- setNames(annotation[[label_col]], annotation[[ion_col]])
  
  # Map ion IDs to HMDB IDs
  ion_keys <- gsub("Idx_","",ion_ids)
  label_list <- mapping[ion_keys]
  
  # Replace NA for missing matches (optional)
  label_list[is.na(label_list)] <- NA
  
  return(unname(label_list))
}

#=========================================================================================
#=========================================================================================

boxplot_datasets <- function(df_all, signif = TRUE) {

  pvals_brackets <- df_all %>%
    group_by(module, dataset) %>%
    wilcox_test(value ~ group) %>%
    ungroup()
  
  # Multiple testing correction (per module across datasets)
  pvals_brackets <- pvals_brackets %>%
    group_by(module) %>%
    mutate(p.adj = p.adjust(p, method = "BH")) %>%
    ungroup()
  
  # Add group labels (required for stat_pvalue_manual)
  pvals_brackets <- pvals_brackets %>%
    mutate(
      group1 = "Control",
      group2 = "Case"
    )
  
  
  y_base <- df_all %>%
    group_by(module) %>%
    summarise(
      y.base = max(value, na.rm = TRUE) + 
        0.06 * diff(range(value, na.rm = TRUE)),
      .groups = "drop"
    )
  
  pvals_brackets <- pvals_brackets %>%
    group_by(module) %>%
    arrange(dataset) %>%
    mutate(
      rank = row_number()
    ) %>%
    ungroup()
  
  pvals_brackets <- pvals_brackets %>%
    left_join(y_base, by = "module") %>%
    mutate(
      y.position = y.base + (rank - 1) * 0.055
    )
  
  # Define xmin/xmax + dataset offsets (CRITICAL for dodging)
  pvals_brackets <- pvals_brackets %>%
    mutate(
      xmin = 1,
      xmax = 2,
      offset = case_when(
        dataset == "Set 1" ~ -0.25,
        dataset == "Set 2" ~ 0,
        dataset == "Set 3" ~ 0.25
      ),
      xmin = xmin + offset,
      xmax = xmax + offset
    )
  
  # Add significance labels (stars)
  pvals_brackets <- pvals_brackets %>%
    mutate(
      p.adj.signif = case_when(
        p.adj <= 0.001 ~ "***",
        p.adj <= 0.01  ~ "**",
        p.adj <= 0.05  ~ "*",
        TRUE           ~ "ns"
      )
    )
  
  # Define significant modules
  pvals_brackets <- pvals_brackets %>%
    mutate(sig = p.adj <= 0.05)

  
  if (signif) {
    sig_modules <- pvals_brackets %>%
      group_by(module) %>%
      summarise(
        n_sig_datasets = sum(sig),
        .groups = "drop"
      ) %>%
      filter(n_sig_datasets >= 2)
    
    df_filtered <- df_all %>%
      filter(module %in% sig_modules$module)
    
    pvals_filtered <- pvals_brackets %>%
      filter(module %in% sig_modules$module)
  } else {
    df_filtered <- df_all
    pvals_filtered <- pvals_brackets
  }
  
  if (nrow(pvals_filtered)== 0){
    print("!!! No significant association !!!")
    return(pvals_brackets)
  }
  
  p <- ggplot(df_filtered, aes(x = group, y = value, fill = dataset)) +
    
    geom_boxplot(
      position = position_dodge(width = 0.8),
      outlier.shape = NA,
      alpha = 0.8
    ) +
    
    geom_jitter(
      aes(color = dataset),
      position = position_jitterdodge(
        jitter.width = 0.15,
        dodge.width = 0.8
      ),
      size = 0.8,
      alpha = 0.5
    ) +
    
    facet_wrap(~ module) +
    
    coord_cartesian(clip = "off") +
    
    stat_pvalue_manual(
      pvals_filtered,
      label = "p.adj.signif",
      xmin = "xmin",
      xmax = "xmax",
      y.position = "y.position",
      tip.length = 0.01,
      bracket.size = 0.6,
      label.size = 8,
      #step.increase = 0.05,
      hide.ns = TRUE
    ) +
    
    scale_fill_manual(values = c(
      "Set 1" = "#E31A1C",
      "Set 2" = "green4",
      "Set 3" = "dodgerblue2"
    )) +
    
    scale_color_manual(values = c(
      "Set 1" = "#E31A1C",
      "Set 2" = "green4",
      "Set 3" = "dodgerblue2"
    )) +
    
    theme_bw(base_size = 15) +
    theme(
      strip.background = element_rect(fill = "grey90"),
      strip.text = element_text(face = "bold"),
      legend.position = "top",
      panel.grid.minor = element_blank()
    ) +
    
    labs(
      title = "Consensus module eigengene expression across datasets",
      x = "",
      y = "Module eigengene"
    )
  
  p
}



#=========================================================================================
#=========================================================================================

plot_boxplot_facet <- function(
    data,
    stats,
    facet_var,
    y_var       = "value",
    group_var   = "group",
    colors      = c("Control" = "#84E291",
                    "Case" = "#FF6464"),
    scales      = "free_y",
    y_label     = "Normalized metabolite abundance"
) {
  
  formula_name <- function(x) {
    map_ion_to_label(x, label_col = "formula")
  }
  
  ggplot(
    data,
    aes(x = .data[[group_var]], y = .data[[y_var]], fill = .data[[group_var]])
  ) +
    
    geom_boxplot(
      outlier.shape = NA,
      alpha         = 0.8,
      width         = 0.6,
      linewidth     = 0.4
    ) +
    
    geom_jitter(
      aes(color = .data[[group_var]]),
      width = 0.15,
      size  = 1,
      alpha = 0.5
    ) +
    
    scale_fill_manual(values  = colors) +
    scale_color_manual(values = colors) +
    
    facet_wrap(
      ~ .data[[facet_var]],
      scales   = scales,
      labeller = labeller(metabolite = formula_name)
    ) +
    
    geom_text(
      data        = stats,
      aes(x = 1.5, y = y_pos, label = label),
      inherit.aes = FALSE,
      size        = 4
    ) +
    
    theme_classic(base_size = 12) +
    
    theme(
      axis.line    = element_line(linewidth = 0.4, color = "black"),
      axis.ticks   = element_line(linewidth = 0.4, color = "black"),
      axis.text    = element_text(color = "black", size = 10),
      axis.text.x  = element_text(angle = 30, hjust = 1),
      axis.title.y = element_text(size = 11, margin = margin(r = 8)),
      
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold.italic", size = 11, color = "black"),
      
      panel.grid    = element_blank(),
      panel.spacing = unit(1, "lines"),
      
      legend.position = "none"
    ) +
    
    labs(x = "", y = y_label)
}


#=========================================================================================
#=========================================================================================

boxplots_significant <- function(
    metab_data,
    trait,
    metabolites,
    path = "../data/annotations.xlsx",
    trait_col = "case",
    group_labels = c("Control", "Case"),
    p_cutoff = 0.05,
    adjust_method = "BH",
    test_method = "wilcox.test",
    scales = "free_y",
    colors = c("Control" = "#84E291",
               "Case" = "#FF6464") # #FDBF6F , #B2DF8A
) {
  
  
  # -----------------------------
  # Safety check
  # -----------------------------
  if (!all(rownames(metab_data) == rownames(trait))) {
    stop("Row mismatch between metabolomics data and trait data.")
  }
  
  # -----------------------------
  # Build long-format dataframe
  # -----------------------------
  df_plot <- metab_data %>%
    dplyr::select(all_of(metabolites)) %>%
    dplyr::mutate(
      group = factor(
        trait[[trait_col]],
        labels = group_labels
      )
    ) %>%
    tidyr::pivot_longer(
      cols = -group,
      names_to = "metabolite",
      values_to = "value"
    )
  
  # -----------------------------
  # Statistical tests
  # -----------------------------
  stats <- df_plot %>%
    group_by(metabolite) %>%
    wilcox_test(value ~ group) %>%
    ungroup() %>%
    mutate(
      p.adj = p.adjust(p, method = adjust_method),
      signif = case_when(
        p.adj <= 0.001 ~ "***",
        p.adj <= 0.01  ~ "**",
        p.adj <= 0.05  ~ "*",
        TRUE           ~ ""
      )
    )
  
  # -----------------------------
  # Keep only significant metabolites
  # -----------------------------
  sig_metabs <- stats %>%
    filter(p.adj < p_cutoff) %>%
    pull(metabolite)
  
  if (length(sig_metabs) == 0) {
    message("No significant metabolites found.")
    return(NULL)
  }
  
  df_plot_sig <- df_plot %>%
    filter(metabolite %in% sig_metabs)
  
  stats_sig <- stats %>%
    filter(metabolite %in% sig_metabs)
  
  
  
  # -----------------------------
  # Compute y positions
  # -----------------------------
  y_pos <- df_plot_sig %>%
    group_by(metabolite) %>%
    summarise(
      y.position = max(value, na.rm = TRUE) -
        0.08 * diff(range(value, na.rm = TRUE)),
      .groups = "drop"
    )
  
  stats_sig <- stats_sig %>%
    left_join(y_pos, by = "metabolite") %>%
    mutate(
      group1 = group_labels[1],
      group2 = group_labels[2]
    )
  
  group_levels <- levels(factor(df_plot_sig$group))
  
  stats_sig$x <- (
    match(stats_sig$group1, group_levels) +
      match(stats_sig$group2, group_levels)
  ) / 2
  
  # -----------------------------
  # Generate plot
  # -----------------------------
  
  
  formula_name <- function(x) {
    map_ion_to_label(x,excel_path = path, label_col = "formula")
  }
  
  p <- ggplot(
    df_plot_sig,
    aes(x = group, y = value, fill = group)
  ) +
    
    geom_boxplot(
      outlier.shape = NA,
      alpha = 0.8,
      width = 0.6,
      linewidth = 0.4
    ) +
    
    geom_jitter(
      aes(color = group),
      width = 0.15,
      size = 1,
      alpha = 0.5
    ) +
    
    scale_fill_manual(values = colors) +
    scale_color_manual(values = colors) +
    
    facet_wrap(
      ~ metabolite,
      scales = scales,
      labeller = labeller(metabolite = formula_name)
    ) +
    
    geom_text(
      data = stats_sig,
      aes(x = x, y = y.position, label = signif),
      inherit.aes = FALSE,
      size = 8
    ) +
    
    theme_classic(base_size = 12) +
    
    theme(
      # Axes
      axis.line        = element_line(linewidth = 0.4, color = "black"),
      axis.ticks       = element_line(linewidth = 0.4, color = "black"),
      axis.text        = element_text(color = "black", size = 10),
      axis.text.x      = element_text(angle = 30, hjust = 1),
      axis.title.y     = element_text(size = 11, margin = margin(r = 8)),
      
      # Facet labels : texte seul, pas de rectangle
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold.italic", size = 11, color = "black"),
      
      # Pas de grille
      panel.grid       = element_blank(),
      
      # Espacement entre panels
      panel.spacing    = unit(1, "lines"),
      
      # Légende supprimée
      legend.position  = "none"
    ) +
    
    labs(
      x = "",
      y = "Normalized metabolite abundance"
    )
  
  return(list(
    plot = p,
    statistics = stats,
    significant_metabolites = sig_metabs
  ))
}





