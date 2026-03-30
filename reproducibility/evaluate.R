evaluate_cluster_predictions <- function(csv_file, mapping_file = NULL, output_dir = NULL) {

  mapping_file <- "all_cell_type_mapping_enriched.csv"

  if (is.null(output_dir)) {
    output_dir <- dirname(csv_file)
  }

  cell_data <- read.csv(csv_file, as.is = TRUE, na.strings = TRUE)

  mapping_df <- NULL
  if (file.exists(mapping_file)) {
    mapping_df <- read.csv(mapping_file, as.is = TRUE)
  }

  cell_data[] <- lapply(cell_data, function(x) if (is.character(x)) gsub("_", " ", x) else x)

  exclude_cols <- c("cell_id", "cellname", "barcode", "cluster", "seurat_clusters")
  all_cols <- setdiff(colnames(cell_data), exclude_cols)

  ref_col <- NULL
  possible_ref_cols <- c("original_celltype", "cell_type", "celltype", "reference", "true_celltype")
  for (col in possible_ref_cols) {
    if (col %in% all_cols) {
      ref_col <- col
      break
    }
  }

  if (is.null(ref_col)) {
    stop("Could not find reference column. Available columns: ", paste(all_cols, collapse=", "))
  }

  model_cols <- setdiff(all_cols, ref_col)

  unique_celltypes <- unique(cell_data[[ref_col]])
  unique_celltypes <- unique_celltypes[!is.na(unique_celltypes) & unique_celltypes != ""]

  normalize_celltype <- function(x) {
    if (is.na(x) || x == "") return(x)
    trimws(sub("cells", "cell", tolower(x)))
  }

  get_standard_info <- function(celltype, mapping) {
    if (is.null(mapping)) return(list(standardized = tolower(normalize_celltype(celltype)), full_path = NA))

    norm_celltype <- normalize_celltype(celltype)
    idx <- which(mapping$original_name == norm_celltype)

    if (length(idx) > 0) {
      return(list(
        standardized = tolower(mapping$standardized_name[idx[1]]),
        full_path = tolower(mapping$full_path[idx[1]])
      ))
    } else {
      return(list(standardized = tolower(norm_celltype), full_path = NA))
    }
  }

  calculate_match_score <- function(true_type, pred_type, mapping_df = NULL) {
    pred_type <- trimws(pred_type)
    pred_type <- gsub("(^\\|+|\\s*\\|*$)", "", pred_type)

    if (is.na(pred_type) || pred_type %in% c("failed", "wrong_cluster_count", "invalid_prediction_format", "", "retry_failed")) {
      return(NA)
    }

    pred_info <- get_standard_info(pred_type, mapping_df)

    if (!is.na(pred_info$standardized) && grepl("\\|", pred_info$standardized)) {
      pred_types <- trimws(unlist(strsplit(pred_info$standardized, "\\|")))

      pred_types <- pred_types[pred_types != ""]
      
      if (length(pred_types) == 0) {
        return(0)
      }

      for (single_pred in pred_types) {
        single_score <- calculate_single_match_score(true_type, single_pred, mapping_df)
        if (!is.na(single_score) && single_score > 0) {
          return(0.5)
        }
      }
      return(0)
    }

    return(calculate_single_match_score(true_type, pred_type, mapping_df))
  }

  calculate_single_match_score <- function(true_type, pred_type, mapping_df = NULL) {
    pred_type <- trimws(pred_type)

    if (is.na(pred_type) || pred_type == "") {
      return(0)
    }

    true_info <- get_standard_info(true_type, mapping_df)
    pred_info <- get_standard_info(pred_type, mapping_df)

    generic_terms <- c(
      "cell", "anatomical structure", "material anatomical entity",
      "anatomical entity", "eukaryotic cell", "native cell", "animal cell",
      "somatic cell", "nucleate cell", "single nucleate cell", "motile cell",
      "precursor cell", "terminally differentiated cell", "hematopoietic cell",
      "mononuclear leukocyte", "connective tissue cell", 
      "neural cell", "electrically responsive cell", "electrically active cell", 
      "phagocyte", "excretory cell"
    )
    
    if (!is.na(pred_info$standardized) && pred_info$standardized %in% generic_terms) {
      return(0)
    }

    if (!is.na(pred_info$standardized) && !is.na(true_info$standardized) && 
        pred_info$standardized == true_info$standardized) {
      return(1.0)
    }

    if (is.na(true_info$full_path) || is.na(pred_info$full_path)) {
      return(0)
    }

    pred_path_lower <- pred_info$full_path
    true_path_lower <- true_info$full_path

    true_term_regex <- paste0("\\b", true_info$standardized, "\\b")
    if (grepl(true_term_regex, pred_path_lower)) {
      return(1.0)
    }

    pred_term_regex <- paste0("\\b", pred_info$standardized, "\\b")
    if (grepl(pred_term_regex, true_path_lower)) {
      return(0.5)
    }

    true_path_terms <- trimws(unlist(strsplit(true_path_lower, " > ")))
    pred_path_terms <- trimws(unlist(strsplit(pred_path_lower, " > ")))
    overlap_terms <- intersect(true_path_terms, pred_path_terms)

    meaningful_overlap <- setdiff(overlap_terms, generic_terms)
    
    if (length(meaningful_overlap) > 0) {
      return(0.5)
    }

    return(0)
  }

  if (!is.null(mapping_df)) {
    mapping_df$original_name <- sapply(mapping_df$original_name, normalize_celltype)
    mapping_df$standardized_name <- sapply(mapping_df$standardized_name, normalize_celltype)
  }

  cluster_results <- data.frame()

  for (celltype in unique_celltypes) {
    celltype_cells <- cell_data[cell_data[[ref_col]] == celltype, ]

    cluster_row <- data.frame(
      celltype = celltype,
      n_cells = nrow(celltype_cells),
      stringsAsFactors = FALSE
    )

    for (model in model_cols) {
      predictions <- celltype_cells[[model]]

      valid_predictions <- predictions[!is.na(predictions) &
                                         !predictions %in% c("failed",
                                                             "wrong_count",
                                                             "invalid_prediction_format",
                                                             "",
                                                             "retry_failed")]

      if (length(valid_predictions) == 0) {
        pred_celltype <- "failed"
      } else {
        pred_counts <- table(valid_predictions)
        pred_celltype <- names(pred_counts)[which.max(pred_counts)]

        consistency <- max(pred_counts) / length(valid_predictions)
      }

      cluster_row[[paste0(model, "_prediction")]] <- pred_celltype

      tryCatch({
        score <- calculate_match_score(celltype, pred_celltype, mapping_df)
        cluster_row[[paste0(model, "_score")]] <- score
      }, error = function(e) {
        cluster_row[[paste0(model, "_score")]] <<- NA
      })
    }

    cluster_results <- rbind(cluster_results, cluster_row)
  }

  model_summary <- data.frame()

  for (model in model_cols) {
    score_col <- paste0(model, "_score")
    pred_col <- paste0(model, "_prediction")

    scores <- cluster_results[[score_col]]
    predictions <- cluster_results[[pred_col]]

    valid_scores <- scores[!is.na(scores)]
    failed_clusters <- sum(is.na(scores))

    if (length(valid_scores) == 0) {
      model_row <- data.frame(
        Model = model,
        Avg_Score = 0,
        Perfect_Matches = 0,
        Partial_Matches = 0,
        No_Matches = 0,
        Failed_Clusters = failed_clusters,
        Total_Clusters = nrow(cluster_results),
        Success_Rate = 0,
        stringsAsFactors = FALSE
      )
    } else {
      model_row <- data.frame(
        Model = model,
        Avg_Score = mean(valid_scores),
        Perfect_Matches = sum(valid_scores == 1),
        Partial_Matches = sum(valid_scores == 0.5),
        No_Matches = sum(valid_scores == 0),
        Failed_Clusters = failed_clusters,
        Total_Clusters = nrow(cluster_results),
        Success_Rate = length(valid_scores) / nrow(cluster_results),
        stringsAsFactors = FALSE
      )
    }

    model_summary <- rbind(model_summary, model_row)
  }

  model_summary <- model_summary[order(-model_summary$Avg_Score), ]

  cluster_results_file <- file.path(output_dir, "cluster_evaluation_results.csv")
  cluster_summary_file <- file.path(output_dir, "cluster_model_performance_summary.csv")

  write.csv(cluster_results, cluster_results_file, row.names = FALSE)
  write.csv(model_summary, cluster_summary_file, row.names = FALSE)

  return(list(
    cluster_results = cluster_results,
    model_summary = model_summary
  ))
}

batch_evaluate_all <- function(base_path = ".") {

  csv_files <- list.files(
    path = base_path,
    pattern = "testing_results\\.csv$",
    recursive = TRUE,
    full.names = TRUE
  )

  for (i in seq_along(csv_files)) {
    try(evaluate_cluster_predictions(csv_files[i]))
  }
}

batch_evaluate_all("Broad Cell type/")
