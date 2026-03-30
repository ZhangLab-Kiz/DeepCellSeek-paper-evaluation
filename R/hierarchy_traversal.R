load_cell_ontology <- function(
  url = "http://purl.obolibrary.org/obo/cl.obo",
  propagate_relationships = "is_a",
  extract_tags = "minimal"
) {
  if (!requireNamespace("ontologyIndex", quietly = TRUE)) {
    stop("Package 'ontologyIndex' is required. Please install it first.")
  }

  ontologyIndex::get_ontology(
    file = url,
    propagate_relationships = propagate_relationships,
    extract_tags = extract_tags
  )
}

get_hierarchy_path <- function(obo_id, ontology, stop_before = "eukaryotic cell") {
  if (is.na(obo_id) || obo_id == "") {
    return(NA_character_)
  }

  if (!obo_id %in% names(ontology$ancestors)) {
    return(paste0(obo_id, " (ID not found)"))
  }

  ancestor_ids <- c(obo_id, ontology$ancestors[[obo_id]])
  ancestor_names <- ontology$name[ancestor_ids]
  path_vector <- rev(trimws(ancestor_names[!is.na(ancestor_names)]))

  stop_index <- which(path_vector == stop_before)
  if (length(stop_index) > 0) {
    path_vector <- path_vector[1:(min(stop_index) - 1)]
  }

  if (length(path_vector) == 0) {
    current_name <- ontology$name[[obo_id]]
    return(ifelse(!is.na(current_name), current_name, obo_id))
  }

  paste(path_vector, collapse = " > ")
}

enrich_mapping_with_hierarchy_final <- function(mapping_df, ontology, stop_before = "eukaryotic cell") {
  required_cols <- c("original_name", "standardized_name", "obo_id")
  missing_cols <- setdiff(required_cols, colnames(mapping_df))
  if (length(missing_cols) > 0) {
    stop("Mapping table missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  full_paths <- sapply(seq_len(nrow(mapping_df)), function(i) {
    id_string <- mapping_df$obo_id[i]

    if (is.na(id_string) || id_string == "") {
      return(mapping_df$standardized_name[i])
    }

    ids <- trimws(unlist(strsplit(id_string, "|", fixed = TRUE)))
    paths <- sapply(ids, function(id) get_hierarchy_path(id, ontology, stop_before = stop_before))
    paste(paths, collapse = " | ")
  })

  mapping_df$full_path <- full_paths
  mapping_df
}

enrich_mapping_with_hierarchy <- enrich_mapping_with_hierarchy_final
