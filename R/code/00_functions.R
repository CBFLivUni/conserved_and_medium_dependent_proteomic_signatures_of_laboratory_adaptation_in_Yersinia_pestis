library(progress)
library(jsonlite)

## Plotting functions ####
# Custom theme_bw, replacing dark grey with black
theme_bw_black <- function(base_size = 14,
                           base_family = "",
                           base_line_size = base_size / 22,
                           base_rect_size = base_size / 22)
{
  require(ggplot2)
  
  theme_grey(
    base_size = base_size,
    base_family = base_family,
    base_line_size = base_line_size,
    base_rect_size = base_rect_size
  ) +
    theme(
      line = element_line(color = "black"),
      text = element_text(color = "black"),
      #   axis.line = element_line(color = "black"),
      axis.text = element_text(color = "black"),
      axis.ticks = element_line(color = "black"),
      panel.background = element_rect(fill = "white",
                                      colour = NA),
      panel.border = element_rect(fill = NA,
                                  colour = "black"),
      panel.grid = element_line(colour = "grey92"),
      panel.grid.minor = element_line(linewidth = rel(0.5)),
      strip.background = element_rect(fill = "white",
                                      colour = "black"),
      complete = FALSE
    )
}

# Scatterplot function to plot principal components from prcomp object
pca_scatter <-
  function(pca_obj, metadata, group, pc = c(1L, 2L),
           large_palette = FALSE, id = FALSE,
           factor = FALSE) {
    
    if (missing(pca_obj)) {
      stop("PCA object must be supplied")
    }
    if (missing(metadata)) {
      stop("Metadata must be supplied")
    }
    if (missing(group)) {
      stop("Group must be defined")
    }
    
    # Function to detect whole numbers, from examples in ?is.integer
    is.wholenumber <-
      function(x, tol = .Machine$double.eps^0.5)  abs(x - round(x)) < tol
    
    # Check that PCs to plot are integers
    if (any(!is.wholenumber(as.numeric((pc))))) {
      stop("PCs to be plotted must be numeric integers")
    }
    
    pca_raw <- pca_obj
    metadat <- as.data.frame(metadata)
    
    grp <- metadat[, group]
    
    # Define principal components to be plotted
    selected_pc1 <- as.integer(pc[1])
    selected_pc2 <- as.integer(pc[2])
    pc1 <-  pca_raw$x[, selected_pc1]
    pc2 <-  pca_raw$x[, selected_pc2]
    
    if (factor) {
      grp <- as.factor(grp)
    }
    
    # Add ID columns to exported data, if required
    if (any(id != FALSE)) {
      id_label <- metadat[, id]
    } else {
      id_label <- NA_character_
    }
    
    # Prepare data.frame to plot
    data_gg <- data.frame(pc1 = pc1,
                          pc2 = pc2,
                          grp = grp)
    # Add ID columns
    data_gg <- cbind.data.frame(data_gg, id_label)
    
    # Rename ID variable if only one was supplied
    if (length(id) == 1L) {
      colnames(data_gg)[colnames(data_gg) == "id_label"] <- id
    }
    
    # Extract PCA values for plot axis labels
    percent_var <-
      round(100 * (pca_raw$sdev ^ 2 / sum(pca_raw$sdev ^ 2)), 1)
    
    
    # If many categories, use large colour palette
    if (large_palette == TRUE) {
      col_palette <- c(
        '#e6194B',
        '#3cb44b',
        '#ffe119',
        '#4363d8',
        '#f58231',
        '#911eb4',
        '#42d4f4',
        '#f032e6',
        '#bfef45',
        '#fabed4',
        '#469990',
        '#dcbeff',
        '#9A6324',
        '#fffac8',
        '#800000',
        '#aaffc3',
        '#808000',
        '#ffd8b1',
        '#000075',
        '#a9a9a9',
        '#ffffff',
        '#000000'
      )
    } else {
      col_palette <- as.vector(palette.colors()) # Colourblind-friendly
    }
    
    # Manage environment to reduce memory usage with ggplot object
    env <- new.env(parent = globalenv())
    env$data_gg <- data_gg
    env$col_palette <- col_palette
    env$percent_var <- percent_var[pc] # Matches specified PC dimensions
    env$selected_pc1 <- selected_pc1
    env$selected_pc2 <- selected_pc2
    env$label_selected_pc1 <- as.character(pc[1])
    env$label_selected_pc2 <- as.character(pc[2])
    
    # Create scatter plot
    # If group is numeric
    if (is.numeric(grp)) {
      plt <- with(env, {
        ggplot(data = data_gg, aes(pc1, pc2)) +
          geom_point(aes(fill = grp),
                     shape = 21, colour = "black",
                     size = 2.5, alpha = 0.7) +
          xlab(paste0("PC", label_selected_pc1,
                      ", VarExp: ", percent_var[1], "%")) +
          ylab(paste0("PC", label_selected_pc2,
                      ", VarExp: ", percent_var[2], "%")) +
          scale_fill_viridis_c(option = "D") +
          theme_bw_black() +
          theme(plot.title = element_text(hjust = 0.5),
                legend.position = "top") +
          guides(colour = "none")
      }) +
        labs(fill = paste(group))
    } else if (is(grp, "Date")) { # If group is date
      plt <- with(env, {
        ggplot(data = data_gg, aes(pc1, pc2)) +
          geom_point(aes(fill = grp),
                     shape = 21, colour = "black",
                     size = 2.5, alpha = 0.7) +
          xlab(paste0("PC", label_selected_pc1,
                      ", VarExp: ", percent_var[1], "%")) +
          ylab(paste0("PC", label_selected_pc2,
                      ", VarExp: ", percent_var[2], "%")) +
          scale_fill_viridis_c(option = "D", trans = "date") +
          theme_bw_black() +
          theme(plot.title = element_text(hjust = 0.5),
                legend.position = "top") +
          guides(colour = "none")
      }) +
        labs(fill = paste(group))
    } else { # If group is discrete
      plt <- with(env, {
        ggplot(data = data_gg, aes(pc1, pc2)) +
          geom_point(aes(fill = grp),
                     shape = 21, colour = "black",
                     size = 2.5, alpha = 0.7) +
          stat_ellipse(aes(colour = as.factor(grp)),
                       alpha = 0.7,
                       linewidth = 1) +
          xlab(paste0("PC", label_selected_pc1,
                      ", VarExp: ", percent_var[1], "%")) +
          ylab(paste0("PC", label_selected_pc2,
                      ", VarExp: ", percent_var[2], "%")) +
          scale_color_manual(values = col_palette) +
          scale_fill_manual(values = col_palette) +
          theme_bw_black() +
          theme(plot.title = element_text(hjust = 0.5),
                legend.position = "top") +
          guides(colour = "none")
      }) +
        labs(fill = paste(group))
    }
    return(plt)
  }

# function to combine imputed dfs 
combine_imputations <- function(orig_mat, imputed_list) {
  
  # orig_mat original matrix with NAs
  # imputed_list: named list of imputed matrices
  
  combined_df <- lapply(names(imputed_list), function(method_name) {
    
    imputed_mat <- imputed_list[[method_name]]
    
    # convert to long format
    df_long <- imputed_mat |>
      as.data.frame() |>
      tibble::rownames_to_column("protein") |>
      pivot_longer(-protein, names_to = "sample_id", values_to = "value") |>
      mutate(
        imputed = is.na(orig_mat[cbind(protein, sample_id)]),
        method = method_name
      )
    
    return(df_long)
  }) |>
    bind_rows()
  
  return(combined_df)
}

# Volcano plot function
volcano <- function(df, top_n = NULL, size = 1.5) {
  plt <- df |> 
    mutate(pval_under_05 = if_else(adj.P.Val < 0.05, TRUE, FALSE)) |> 
    mutate(highlight = if_else (pval_under_05, "B", "A")) |> 
    ggplot(aes(x = logFC, y = -log10(adj.P.Val))) +
    geom_point(aes(fill = highlight),
               alpha = 0.6,
               shape = 21,
               colour = "white",
               stroke = 0.01,
               size = size
    ) +
    scale_fill_manual(values = c("black", "dodgerblue4")) +
    theme_bw_black() +
    theme(legend.position = "none") +
    labs(x = expression(Log[2]~fold~change),
         y = expression("−"*Log[10]*"(p-value)")
    )
  
  if (!is.null(top_n)) {
    plt <- plt + geom_text_repel(data = df |> 
                                   filter(adj.P.Val < 0.05) |> 
                                   arrange(adj.P.Val) |> 
                                   slice_head(n = top_n),
                                 aes(label = prot_id),
                                 size = 2,
                                 max.overlaps = 20)
  }
  return(plt)
}

## ROC curve functions ####
# Function to calculate statistics from ROC objects
roc_stats <- function(roc_objects) {
  
  # Data frame to append stats
  roc_stats_df <- data.frame()
  
  for (i in seq_along(roc_objects)) {
    roc_stats_df[i, "predictor"] <- names(roc_objects)[i]
    roc_stats_df[i, "auc"] <- roc_objects[[i]]$auc
    roc_stats_df[i, "ci_lower_95"] <- roc_objects[[i]]$ci[1]
    roc_stats_df[i, "ci_upper_95"] <- roc_objects[[i]]$ci[3]
  }
  return(roc_stats_df)
}

##### GO analysis

# --- Function: expand GO ID to ancestors
# Input = Single GO ID
# Output = Vector of all ancestor GO term IDs for the input 
#          c("GO:0005739", "GO:0005740")
get_all_ancestors <- function(go_id) {
  unique(na.omit(
    c(
      unlist(AnnotationDbi::mget(go_id, GOBPANCESTOR, ifnotfound = NA)),
      unlist(AnnotationDbi::mget(go_id, GOMFANCESTOR, ifnotfound = NA)),
      unlist(AnnotationDbi::mget(go_id, GOCCANCESTOR, ifnotfound = NA))
    )
  )) |> setdiff("all")
}


# --- Function: Fetch GO term labels via API
# Input = go_ids = Vector of unique GO accessions 
#         timeout_sec = seconds to allow for api search before timeout (increase for larger requests)
#         pause_sec = how long to pause between queries (bypass any timeouts for larger queries)
# Output = Named list (names = GO ID, variable = GO label)
fetch_go_labels <- function(go_ids, timeout_sec = 15, pause_sec = 0.1) {
  go_labels <- character(length(go_ids))
  pb <- progress_bar$new(total = length(go_ids), 
                         format = "Fetching GO names [:bar] :current/:total (:percent)")
  
  for (i in seq_along(go_ids)) {
    # url encode colon to stop "not found" error 
    gid <- utils::URLencode(go_ids[i], reserved = TRUE)
    url <- paste0("https://api.geneontology.org/api/ontology/term/", gid)
    
    # query the API
    res <- tryCatch(httr::GET(url, httr::timeout(timeout_sec)), error = function(e) NULL)
    
    # parse the result
    if (!is.null(res) && res$status_code == 200) {
      dat <- jsonlite::fromJSON(httr::content(res, as = "text", encoding = "UTF-8"), simplifyVector = FALSE)
      go_labels[i] <- dat$label
    } else {
      go_labels[i] <- NA_character_
    }
    pb$tick()
    Sys.sleep(pause_sec) # small pause to avoid API crashing after 25 ish terms
  }
  names(go_labels) <- go_ids
  go_labels
}
