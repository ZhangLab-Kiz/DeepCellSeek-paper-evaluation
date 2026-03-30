library(rols)

create_celltype_mapping <- function(csv_file, mapping_file = NULL) {

  mapping_file <- "all_cell_type_mapping.csv"

  d <- read.csv(csv_file, as.is = TRUE, na.strings = TRUE)

  d[] <- lapply(d, function(x) if (is.character(x)) gsub("_", " ", x) else x)

  exclude_cols <- c("cell_id", "cellname", "barcode", "cluster", "seurat_clusters")
  celltype_cols <- setdiff(colnames(d), exclude_cols)

  all_celltypes <- c()
  for (col in celltype_cols) {
    all_celltypes <- c(all_celltypes, d[[col]])
  }

  normalize_celltype <- function(x) {
    trimws(sub("cells", "cell", tolower(x)))
  }

  ctlist <- sort(unique(normalize_celltype(all_celltypes)))
  ctlist <- ctlist[!is.na(ctlist) & ctlist != ""]

  if (file.exists(mapping_file)) {
    existing_mapping <- read.csv(mapping_file, as.is = TRUE, header = TRUE)
  } else {
    existing_mapping <- data.frame(
      original_name = character(),
      standardized_name = character(),
      obo_id = character(),
      stringsAsFactors = FALSE
    )
  }

  existing_mapping$original_name <- normalize_celltype(existing_mapping$original_name)
  ct_to_map <- ctlist[!ctlist %in% existing_mapping$original_name]

  if (length(ct_to_map) > 0) {
    new_mappings <- t(sapply(ct_to_map, function(i) {
      tryCatch({
        search_result <- as(olsSearch(OlsSearch(q = i, ontology = "cl")), "data.frame")
        cl_results <- search_result[grep("CL:", search_result$obo_id), ]
        if (nrow(cl_results) > 0) {
          return(c(i, cl_results[1, "label"], cl_results[1, "obo_id"]))
        } else {
          return(c(i, i, NA))
        }
      }, error = function(e) {
        return(c(i, i, NA))
      })
    }))

    new_mappings <- as.data.frame(new_mappings, stringsAsFactors = FALSE)
    colnames(new_mappings) <- c("original_name", "standardized_name", "obo_id")

    updated_mapping <- rbind(existing_mapping, new_mappings)

    write.csv(updated_mapping, mapping_file, row.names = FALSE)
  } else {
    updated_mapping <- existing_mapping
  }

  return(updated_mapping)
}

batch_mapping_all <- function(base_path = ".") {

  csv_files <- list.files(
    path = base_path,
    pattern = "testing_results\\.csv$",
    recursive = TRUE,
    full.names = TRUE
  )

  for (i in seq_along(csv_files)) {
    try(create_celltype_mapping(csv_files[i]))
  }
}

batch_mapping_all("Broad Cell type/")