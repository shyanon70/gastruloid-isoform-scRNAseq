####functions




summarise_gene_isoforms <- function(
    gene,
    scht_obj,
    transcript_seurat,
    cell_type_vec
) {
  
  iso_mat <- scht_obj$original_results[[gene]]
  if (is.null(iso_mat)) return(NULL)
  
  overlap <- intersect(rownames(iso_mat), rownames(transcript_seurat))
  if (length(overlap) == 0) return(NULL)
  
  mat <- transcript_seurat@assays$RNA$data[overlap, , drop = FALSE]
  mat_unlog <- expm1(mat)
  
  # Per-transcript only first
  transcript_summary <- lapply(seq_len(nrow(mat)), function(i) { #seq_len(nrow(mat)) gives a sequence from 1 to the number of rows in mat, which corresponds to the number of transcripts for the gene. The function inside lapply will be applied to each transcript (row) of the matrix.
    
    tx <- rownames(mat)[i] #get the transcript ID for the current row/iteration (transcript) being processed.
    
    df <- data.frame(
      cell_type   = cell_type_vec[colnames(mat)], #cell_type_vec is a named vector where names are cell IDs and values are cell types. By subsetting it with colnames(mat), we get the cell type for each column (cell) in the mat matrix.
      expr_log    = as.numeric(mat[i, ]), #get expn values for the current transcript (row i) across all cells (columns) and convert it to a numeric vector.
      expr_unlog  = as.numeric(mat_unlog[i, ]) 
    )
    #now grouping by celltype
    df %>%
      group_by(cell_type) %>%
      summarise(
        gene                = gene,
        transcript          = tx,
        n_cells_expressing  = sum(expr_log > 0),
        total_cells         = n(),
        frac_cells          = n_cells_expressing / total_cells,
        mean_expr_log       = mean(expr_log),
        mean_expr_unlog     = mean(expr_unlog),
        .groups = "drop"
      )
  }) %>%
    bind_rows()
  
  # Gene-level proportions (mutate + summarise combined cleanly)
  transcript_summary %>%
    group_by(gene, cell_type) %>%
    mutate(
      prop = mean_expr_unlog / sum(mean_expr_unlog),
      total_expr_cells_ct  = sum(n_cells_expressing),
      total_frac_cells_ct  = total_expr_cells_ct / dplyr::first(total_cells)
    ) %>%
    ungroup()
}




filter_isoform_summary <- function(
    transcript_summary,
    min_expr_cells_ct = 10,
    min_total_frac_ct = 0.02,
    min_dominant_prop = 0.5
) {
  
  transcript_summary %>%
    
    #  Identify dominant isoform per gene × cell type
    group_by(gene, cell_type) %>%
    mutate(
      max_isoform_prop = max(prop),
      is_dominant_ct   = prop == max_isoform_prop
    ) %>%
    ungroup() %>%
    
    #  Cell-type–level validity 
    
    mutate(
      ct_pass = total_expr_cells_ct >= min_expr_cells_ct &
        total_frac_cells_ct >= min_total_frac_ct &
        max_isoform_prop >= min_dominant_prop
    ) %>%
    
    #  Gene-level logic
    group_by(gene) %>%
    
    # Require ≥2 meaningful cell types
    filter(n_distinct(cell_type[ct_pass]) >= 2) %>% #cell_type[ct_pass] means only consider cell types that pass the ct_pass filter
    
    # Require isoform switching (different dominant isoforms)
    filter(
      n_distinct(transcript[ct_pass & is_dominant_ct]) >= 2
    ) %>%
    
    ungroup()
}






summarise_gene_isoforms_scht <- function(
    gene,
    scht_obj,
    cell_type_vec
) {
  
  iso_mat <- scht_obj$original_results[[gene]]
  if (is.null(iso_mat)) return(NULL)
  
  # iso_mat is already transcript × cell matrix
  mat <- iso_mat
  mat_unlog <- expm1(mat)
  
  # Per-transcript × cell-type summary
  transcript_summary <- lapply(seq_len(nrow(mat)), function(i) {
    
    tx <- rownames(mat)[i]
    
    df <- data.frame(
      cell_type   = cell_type_vec[colnames(mat)],
      expr_log    = as.numeric(mat[i, ]),
      expr_unlog  = as.numeric(mat_unlog[i, ])
    )
    
    df %>%
      group_by(cell_type) %>%
      summarise(
        gene                = gene,
        transcript          = tx,
        n_cells_expressing  = sum(expr_log > 0),
        total_cells         = n(),
        frac_cells          = n_cells_expressing / total_cells,
        mean_expr_log       = mean(expr_log),
        mean_expr_unlog     = mean(expr_unlog),
        .groups = "drop"
      )
  }) %>%
    bind_rows()
  
  # Gene-level proportions
  transcript_summary %>%
    group_by(gene, cell_type) %>%
    mutate(
      prop = mean_expr_unlog / sum(mean_expr_unlog),
      expr_cells_ct  = sum(n_cells_expressing),
      prop_cells_ct  = expr_cells_ct / first(total_cells)
    ) %>%
    ungroup()
}


plot_isoform_profile_custom_color <- function(scht_obj, gene, cell_type_order = NULL, 
                                              min_prop = 0.05, colour_palette = NULL) {
  # Check if required packages are available
  required_packages <- c("ggplot2", "RColorBrewer")
  for (pkg in required_packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop(paste0("Package '", pkg, "' is needed for this function. Please install it."))
    }
  }
  
  # Check if gene exists
  if(!gene %in% names(scht_obj$original_results)) {
    stop(paste("Gene", gene, "not found in SCHT object"))
  }
  
  # Get cell types
  if(is.null(cell_type_order)) {
    cell_types <- names(scht_obj$cell_type_matrices)
  } else {
    # Validate provided cell types
    valid_cell_types <- names(scht_obj$cell_type_matrices)
    if(!all(cell_type_order %in% valid_cell_types)) {
      warning("Some cell types in cell_type_order are not found in the SCHT object")
    }
    cell_types <- cell_type_order[cell_type_order %in% valid_cell_types]
  }
  
  # Collect isoform usage proportions for each cell_type
  usage_data <- list()
  for(cell_type in cell_types) {
    if(gene %in% names(scht_obj$cell_type_matrices[[cell_type]])) {
      iso_mat <- scht_obj$cell_type_matrices[[cell_type]][[gene]]
      
      # Skip cell types with insufficient data
      if(nrow(iso_mat) < 1 || ncol(iso_mat) == 0) next
      
      # Calculate average expression for each isoform in this cell type
      iso_means <- rowMeans(iso_mat, na.rm = TRUE)
      total_expr <- sum(iso_means)
      
      # Skip if no expression
      if(total_expr == 0) next
      
      # Calculate proportions
      props <- iso_means / total_expr
      usage_data[[cell_type]] <- props
    }
  }
  
  # Check if we have any data
  if(length(usage_data) == 0) {
    stop(paste("No cell type data found for gene", gene))
  }
  
  # Get all isoforms
  all_isoforms <- unique(unlist(lapply(usage_data, names)))
  
  # Prepare data for plotting
  plot_data <- data.frame(
    cell_type = character(0),
    isoform = character(0),
    proportion = numeric(0),
    stringsAsFactors = FALSE
  )
  
  for(cell_type in names(usage_data)) {
    props <- usage_data[[cell_type]]
    
    # Group minor isoforms as "Other"
    minor_isos <- props[props < min_prop]
    major_isos <- props[props >= min_prop]
    
    if(length(minor_isos) > 0) {
      other_prop <- sum(minor_isos)
      if(other_prop > 0) {
        major_isos <- c(major_isos, setNames(other_prop, paste0("Other (expression < ", min_prop*100, "%)")))
      }
    }
    
    for(iso in names(major_isos)) {
      plot_data <- rbind(plot_data, 
                         data.frame(
                           cell_type = cell_type,
                           isoform = iso,
                           proportion = major_isos[iso],
                           stringsAsFactors = FALSE
                         ))
    }
  }
  
  # Order cell types if provided
  plot_data$cell_type <- factor(plot_data$cell_type, levels = names(usage_data))
  
  isoforms <- unique(plot_data$isoform)
  plot_data$isoform <- factor(plot_data$isoform, levels = isoforms)
  
  # Prepare colours - SAME AS plot_isoform_transitions
  isoforms <- unique(plot_data$isoform)
  n_colours <- length(isoforms)
  
  if(is.null(colour_palette)) {
    if(n_colours <= 8) {
      # Palette for up to 8 colours
      colours <- c(
        "#4878D0",  # Soft blue
        "#EE854A",  # Soft orange
        "#6ACC64",  # Soft green
        "#D65F5F",  # Soft red
        "#956CB4",  # Soft purple
        "#8C613C",  # Soft brown
        "#DC7EC0",  # Soft pink
        "#797979"   # Soft grey
      )[1:min(8, n_colours)]
    } else if(n_colours <= 12) {
      # Extended palette for up to 12 colours
      colours <- c(
        "#4878D0",  # Soft blue
        "#EE854A",  # Soft orange
        "#6ACC64",  # Soft green
        "#D65F5F",  # Soft red
        "#956CB4",  # Soft purple
        "#8C613C",  # Soft brown
        "#DC7EC0",  # Soft pink
        "#797979",  # Soft grey
        "#82C6E2",  # Light blue
        "#FFB481",  # Light orange
        "#ACCF91",  # Light green
        "#B5A5D5"   # Light purple
      )[1:min(12, n_colours)]
    } else {
      # For more colours, use a combination of softer palettes
      base_colours <- c(
        "#4878D0", "#EE854A", "#6ACC64", "#D65F5F", 
        "#956CB4", "#8C613C", "#DC7EC0", "#797979",
        "#82C6E2", "#FFB481", "#ACCF91", "#B5A5D5"
      )
      
      # Add pastel colours
      pastel_colours <- .get_colour_palette(8, "Pastel1")
      
      # Add some colours from Pastel2
      pastel2_colours <- .get_colour_palette(8, "Pastel2")
      
      # For very many colours, add some muted viridis colours
      viridis_muted <- if (requireNamespace("viridis", quietly = TRUE)) {
        viridis::viridis(max(0, n_colours - 28), begin = 0.1, end = 0.9, alpha = 0.7)
      } else {
        colorRampPalette(c("#440154", "#31688e", "#35b779", "#fde725"))(max(0, n_colours - 28))
      }
      
      # Combine and make sure we have enough colours
      colours <- c(base_colours, pastel_colours, pastel2_colours, viridis_muted)
      colours <- colours[1:n_colours]
    }
  } else {
    # Use provided palette
    colours <- colour_palette
    if(length(colours) < n_colours) {
      warning("Provided colour palette has fewer colours than isoforms. Recycling colours.")
      colours <- rep(colours, length.out = n_colours)
    }
  }
  
  # Ensure "Other" is grey if present
  other_name <- paste0("Other (expression < ", min_prop*100, "%)")
  
  if (other_name %in% isoforms) {
    other_idx <- which(isoforms == "Other")
    colours[other_idx] <- "#7F7F7F" 
  }
  
  # Create the stacked bar chart
  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = cell_type, y = proportion, fill = isoform)) +
    ggplot2::geom_bar(stat = "identity", position = "stack", width = 0.7, color = "black", size = 0.2) +
    ggplot2::scale_fill_manual(values = colours) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      axis.line = ggplot2::element_line(colour = "black", linewidth = 0.5),
      axis.ticks = ggplot2::element_line(colour = "black", linewidth = 0.5),
      axis.title = ggplot2::element_text(face = "bold", size = 14),
      plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(size = 14, hjust = 0.5),
      legend.title = ggplot2::element_text(face = "bold", size = 12),
      legend.text = ggplot2::element_text(size = 10),
      legend.position = "right",
      legend.background = ggplot2::element_rect(fill = "white", color = NA),
      legend.key.size = ggplot2::unit(0.8, "cm"),
      axis.text = ggplot2::element_text(colour = "black", size = 12),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
      legend.spacing.y = ggplot2::unit(0.2, "cm"),
      legend.key = ggplot2::element_rect(color = "black", size = 0.2)
    ) +
    ggplot2::guides(fill = ggplot2::guide_legend(byrow = TRUE, ncol = 1, keywidth = ggplot2::unit(0.8, "cm"), 
                                                 keyheight = ggplot2::unit(0.5, "cm"))) +
    ggplot2::labs(title = paste("Isoform Usage Profile for", gene),
                  x = "Cell Type",
                  y = "Proportion",
                  fill = "Isoform")
  
  return(p)
}





plot_isoform_profile_custom <- function(summary_df, gene, min_prop = 0.00) {
  # Filter for the selected gene
  df <- summary_df[summary_df$gene == gene, ]
  
  # Combine minor isoforms into "Other"
  df <- df %>%
    mutate(isoform_group = ifelse(prop < min_prop, 
                                  paste0("Other (<", min_prop*100, "%)"), 
                                  transcript))
  
  #Create color palette 
  isoforms <- unique(df$isoform_group)
  n_colours <- length(isoforms)
  
  
  if (n_colours <= 12) {
    colours <- RColorBrewer::brewer.pal(n_colours, "Set3")
  } else {
    pal1 <- RColorBrewer::brewer.pal(min(12, n_colours), "Paired")
    pal2 <- RColorBrewer::brewer.pal(min(12, max(3, n_colours - 12)), "Set3")
    pal3 <- RColorBrewer::brewer.pal(min(8, max(3, n_colours - 24)), "Set2")
    colours <- c(pal1, pal2, pal3)[1:n_colours]
  }
  
  # Ensure "Other" is grey
  other_name <- paste0("Other (<", min_prop * 100, "%)")
  if (other_name %in% isoforms) {
    colours[which(isoforms == other_name)] <- "grey90"
  }
  
  # ---- Plot ----
  p <- ggplot(df, aes(x = cell_type, y = prop, fill = isoform_group)) +
    geom_bar(stat = "identity", position = "stack",
             width = 0.7, color = "black", size = 0.2) +
    scale_fill_manual(values = colours) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      axis.line = element_line(colour = "black", linewidth = 0.5),
      axis.ticks = element_line(colour = "black", linewidth = 0.5),
      axis.title = element_text(face = "bold", size = 14),
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      legend.title = element_text(face = "bold", size = 12),
      legend.text = element_text(size = 10),
      legend.position = "right",
      legend.background = element_rect(fill = "white", color = NA),
      legend.key.size = unit(0.8, "cm"),
      axis.text = element_text(colour = "black", size = 12),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      legend.spacing.y = unit(0.2, "cm"),
      legend.key = element_rect(color = "black", size = 0.2)
    ) +
    guides(fill = guide_legend(byrow = TRUE, ncol = 1,
                               keywidth = unit(0.8, "cm"),
                               keyheight = unit(0.5, "cm"))) +
    labs(
      title = paste("Isoform Usage Profile for", gene),
      x = "Cell Type",
      y = "mean Expression",
      fill = "Isoform"
    )
  
  return(p)
}
