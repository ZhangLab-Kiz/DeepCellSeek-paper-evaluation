library(ontologyIndex)
library(dplyr)
library(stringr)

mapping_file <- "all_cell_type_mapping.csv"
output_file <- "all_cell_type_mapping_enriched.csv"

existing_mapping_df <- read.csv(mapping_file, stringsAsFactors = FALSE)

if (!exists("cl_ontology")) {
  cl_ontology <- get_ontology(
    "http://purl.obolibrary.org/obo/cl.obo",
    propagate_relationships = "is_a",
    extract_tags = "minimal"
  )
}

enrich_mapping_with_hierarchy_final <- function(mapping_df, ontology, stop_before = "eukaryotic cell") {

    if (!"obo_id" %in% colnames(mapping_df)) {
        stop("The mapping file must contain a column named 'obo_id'.")
    }

    full_paths <- sapply(seq_len(nrow(mapping_df)), function(i) {
        id_string <- mapping_df$obo_id[i]
        
        if (is.na(id_string) || id_string == "") {
            return(mapping_df$standardized_name[i])
        }
        ids <- trimws(unlist(strsplit(id_string, "|", fixed = TRUE)))
        
        individual_paths <- sapply(ids, function(id) {
            id <- trimws(id)
            if (id == "" || !id %in% names(ontology$ancestors)) {
                 return(paste0(id, " (ID not found)"))
            }

            ancestor_ids <- c(id, ontology$ancestors[[id]])
            ancestor_names <- ontology$name[ancestor_ids]
            
            path_vector <- rev(trimws(ancestor_names[!is.na(ancestor_names)]))

            stop_index <- which(path_vector == stop_before)
            
            if (length(stop_index) > 0) {
                path_vector <- path_vector[1:(min(stop_index) - 1)]
            }
            
            if (length(path_vector) == 0) {
                current_name <- ontology$name[[id]]
                return(ifelse(!is.na(current_name), current_name, id))
            }
            
            return(paste(path_vector, collapse = " > "))
        })
        
        return(paste(individual_paths, collapse = " | "))
    })
    
    mapping_df$full_path <- full_paths

    return(mapping_df)
}

enriched_table <- enrich_mapping_with_hierarchy_final(existing_mapping_df, cl_ontology)

write.csv(enriched_table, output_file, row.names = FALSE, na = "")
