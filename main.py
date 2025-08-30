# Load required packages
library(affy)
library(GEOquery)
library(dplyr)
library(purrr)
library(stringr)
library(readr)
library(data.table)

# Increase buffer size for large files
Sys.setenv("VROOM_CONNECTION_SIZE" = 262144 * 20)

# Set working directory
setwd("C:/Alex The Great/Project/medai-env/datasets/Microarray Innovations in LEukemia/ALL-lusemi had lanfositi/All")

# ==============================================================================
# Improved ALL subtype extraction function
# ==============================================================================
extract_all_subtype_improved <- function(meta_row) {
  # Convert row to list for easier debugging
  row_list <- as.list(meta_row)
  
  # Check all columns for genetic information
  for(col_name in names(row_list)) {
    if(!is.na(row_list[[col_name]]) && row_list[[col_name]] != "") {
      value <- tolower(as.character(row_list[[col_name]]))
      
      # Debug: show important values
      if(grepl("all|lymphoblastic|karyotype|tel.*aml1|e2a.*pbx1|mll|b.*all|t.*all", value)) {
        cat("Checking column:", col_name, "=", substr(value, 1, 50), "...\n")
      }
      
      # Detect specific subtypes
      if (grepl("tel.*aml1|t\\(12;21\\)", value)) {
        cat("Detected ALL_TEL_AML1 in", col_name, "\n")
        return("ALL_TEL_AML1")
      }
      if (grepl("hyperdiploid|hyperdiploidy", value)) {
        cat("Detected ALL_Hyperdiploid in", col_name, "\n")
        return("ALL_Hyperdiploid")
      }
      if (grepl("e2a.*pbx1|t\\(1;19\\)", value)) {
        cat("Detected ALL_E2A_PBX1 in", col_name, "\n")
        return("ALL_E2A_PBX1")
      }
      if (grepl("ph.*positive|bcr.*abl|t\\(9;22\\)", value)) {
        cat("Detected ALL_Ph_positive in", col_name, "\n")
        return("ALL_Ph_positive")
      }
      if (grepl("mll|mixed.*lineage", value)) {
        cat("Detected ALL_MLL_rearranged in", col_name, "\n")
        return("ALL_MLL_rearranged")
      }
      if (grepl("hypodiploid|hypodiploidy", value)) {
        cat("Detected ALL_Hypodiploid in", col_name, "\n")
        return("ALL_Hypodiploid")
      }
      if (grepl("b.*all|b-cell|cd19.*cd20", value)) {
        cat("Detected B_ALL in", col_name, "\n")
        return("B_ALL")
      }
      if (grepl("t.*all|t-cell|cd3.*cd7", value)) {
        cat("Detected T_ALL in", col_name, "\n")
        return("T_ALL")
      }
    }
  }
  
  # If no specific subtype found, but sample is ALL
  all_text <- paste(na.omit(as.character(row_list)), collapse = " ")
  all_text <- tolower(all_text)
  
  if (grepl("all|acute lymphoblastic", all_text)) {
    cat("General ALL detected, but no specific subtype\n")
    return("ALL_other")
  }
  if (grepl("normal|control", all_text)) {
    cat("Normal sample detected\n")
    return("Normal")
  }
  
  cat("Unknown sample type detected\n")
  return("Unknown")
}

# ==============================================================================
# Function to extract expression from series matrix
# ==============================================================================
extract_expression_from_series_matrix <- function(geo_id) {
  cat("Extracting expression data for", geo_id, "...\n")
  
  pattern <- paste0(geo_id, ".*series_matrix\\.txt\\.gz$")
  series_file <- list.files(pattern = pattern, ignore.case = TRUE)
  
  if (length(series_file) == 0) {
    cat("No series matrix file found for", geo_id, "\n")
    return(NULL)
  }
  
  tryCatch({
    geo_data <- getGEO(filename = series_file[1], GSEMatrix = TRUE, getGPL = FALSE)
    expr_matrix <- exprs(geo_data)
    return(expr_matrix)
  }, error = function(e) {
    cat("Error extracting expression data for", geo_id, ":", e$message, "\n")
    return(NULL)
  })
}

# ==============================================================================
# Function to process each dataset
# ==============================================================================
process_dataset <- function(geo_id) {
  cat("Processing", geo_id, "...\n")
  
  # Find series matrix file
  pattern <- paste0(geo_id, ".*series_matrix\\.txt\\.gz$")
  series_file <- list.files(pattern = pattern, ignore.case = TRUE)
  
  if (length(series_file) == 0) {
    cat("No series matrix file found for", geo_id, "\n")
    return(NULL)
  }
  
  # Read metadata
  geo_data <- getGEO(filename = series_file[1], GSEMatrix = TRUE, getGPL = FALSE)
  meta_data <- pData(phenoData(geo_data))
  
  meta_data$dataset_id <- geo_id
  meta_data$sample_id <- rownames(meta_data)
  
  # Extract CEL file names
  if ("supplementary_file" %in% colnames(meta_data)) {
    meta_data$cel_file <- basename(as.character(meta_data$supplementary_file))
  } else if ("supplementary_file_1" %in% colnames(meta_data)) {
    meta_data$cel_file <- basename(as.character(meta_data$supplementary_file_1))
  } else {
    meta_data$cel_file <- paste0(meta_data$sample_id, ".CEL.gz")
  }
  
  # Extract ALL subtypes with improved function
  cat("Extracting subtypes for", geo_id, "...\n")
  meta_data$subtype <- apply(meta_data, 1, extract_all_subtype_improved)
  
  # Keep only ALL samples
  all_meta <- meta_data[meta_data$subtype != "Unknown", ]
  
  if (nrow(all_meta) == 0) {
    cat("No ALL samples found in", geo_id, "\n")
    return(NULL)
  }
  
  cat("Found", nrow(all_meta), "ALL samples in", geo_id, "\n")
  cat("Subtype distribution:\n")
  print(table(all_meta$subtype))
  
  # Extract expression data
  expr_matrix <- extract_expression_from_series_matrix(geo_id)
  
  if (is.null(expr_matrix)) {
    cat("No expression data found for", geo_id, "\n")
    return(NULL)
  }
  
  return(list(
    expression = expr_matrix,
    metadata = all_meta
  ))
}

# ==============================================================================
# Function to normalize metadata structure
# ==============================================================================
normalize_metadata_structure <- function(metadata) {
  standard_columns <- c(
    "dataset_id", "sample_id", "subtype", "title", "source_name_ch1",
    "characteristics_ch1", "description", "geo_accession"
  )
  
  metadata <- metadata[, intersect(names(metadata), standard_columns)]
  
  for(col in names(metadata)) {
    metadata[[col]] <- as.character(metadata[[col]])
  }
  
  return(metadata)
}

# ==============================================================================
# STEP 1: Load previous results
# ==============================================================================
cat("Loading previous results...\n")

if (file.exists("FINAL_complete_all_expression.csv") && 
    file.exists("FINAL_complete_all_metadata.csv")) {
  
  previous_expr <- as.matrix(read.csv("FINAL_complete_all_expression.csv", row.names = 1))
  previous_meta <- read.csv("FINAL_complete_all_metadata.csv")
  
  previous_meta <- normalize_metadata_structure(previous_meta)
  
  cat("Loaded previous results:", ncol(previous_expr), "samples,", 
      nrow(previous_expr), "genes\n")
  
} else {
  stop("Previous results not found! Please run the full script first.")
}

# ==============================================================================
# STEP 2: Process new datasets
# ==============================================================================
cat("PROCESSING NEW DATASETS ONLY...\n")

new_datasets <- c("GSE135294", "GSE51866", "GSE19475")
new_results <- list()
new_metadata <- list()

for (dataset in new_datasets) {
  result <- process_dataset(dataset)
  if (!is.null(result)) {
    result$metadata <- normalize_metadata_structure(result$metadata)
    
    new_results[[dataset]] <- result$expression
    new_metadata[[dataset]] <- result$metadata
    cat("Added new dataset:", dataset, "\n")
  }
}

# ==============================================================================
# STEP 3: Merge with previous results
# ==============================================================================
cat("Merging new data with previous results...\n")

if (length(new_results) > 0) {
  main_platform <- paste0("Platform_", nrow(previous_expr))
  cat("Main platform from previous results:", main_platform, "\n")
  
  compatible_new_data <- list()
  compatible_new_meta <- list()
  
  for (dataset in names(new_results)) {
    if (nrow(new_results[[dataset]]) == nrow(previous_expr)) {
      compatible_new_data[[dataset]] <- new_results[[dataset]]
      compatible_new_meta[[dataset]] <- new_metadata[[dataset]]
      cat("Compatible dataset:", dataset, "\n")
    } else {
      cat("Incompatible platform in", dataset, ": Expected", 
          nrow(previous_expr), "genes, got", nrow(new_results[[dataset]]), "\n")
    }
  }
  
  if (length(compatible_new_data) > 0) {
    merged_expr <- cbind(previous_expr, do.call(cbind, compatible_new_data))
    
    tryCatch({
      merged_meta <- bind_rows(previous_meta, bind_rows(compatible_new_meta))
      cat("Metadata merged successfully\n")
    }, error = function(e) {
      cat("Error merging metadata:", e$message, "\n")
      cat("Using alternative merging method...\n")
      
      merged_meta <- previous_meta
      for (meta_df in compatible_new_meta) {
        common_cols <- intersect(names(merged_meta), names(meta_df))
        merged_meta <- bind_rows(merged_meta[, common_cols], meta_df[, common_cols])
      }
    })
    
    merged_expr <- merged_expr[, !duplicated(colnames(merged_expr))]
    merged_meta <- merged_meta[!duplicated(merged_meta$sample_id), ]
    
    cat("Successfully merged:", ncol(merged_expr), "total samples (", 
        ncol(previous_expr), "previous +", length(compatible_new_data), "new)\n")
    
  } else {
    cat("No compatible new datasets found. Using previous results.\n")
    merged_expr <- previous_expr
    merged_meta <- previous_meta
  }
  
} else {
  cat("No new datasets processed successfully. Using previous results.\n")
  merged_expr <- previous_expr
  merged_meta <- previous_meta
}

# ==============================================================================
# STEP 4: Create new balanced dataset
# ==============================================================================
cat("Creating NEW balanced dataset...\n")

create_balanced_dataset_improved <- function(metadata) {
  subtype_max_limits <- list(
    "ALL_TEL_AML1" = 40,
    "ALL_Hyperdiploid" = 40,
    "B_ALL" = 30,
    "T_ALL" = 30,
    "ALL_E2A_PBX1" = 25,
    "ALL_other" = 25,
    "ALL_Ph_positive" = 20,
    "ALL_MLL_rearranged" = 20,
    "ALL_Hypodiploid" = 15,
    "Normal" = 30,
    "Unknown" = 15
  )
  
  balanced_samples <- list()
  
  available_subtypes <- unique(metadata$subtype)
  cat("Available subtypes:", toString(available_subtypes), "\n")
  
  for(subtype in names(subtype_max_limits)) {
    if (subtype %in% available_subtypes) {
      subtype_samples <- metadata[metadata$subtype == subtype, ]
      
      if (nrow(subtype_samples) > 0) {
        n_samples <- min(nrow(subtype_samples), subtype_max_limits[[subtype]])
        
        if (n_samples > 0) {
          sampled_indices <- sample(1:nrow(subtype_samples), n_samples, replace = FALSE)
          balanced_samples[[subtype]] <- subtype_samples[sampled_indices, ]
          
          cat("   ", subtype, ": ", nrow(subtype_samples), " samples available, ", 
              n_samples, " samples selected\n", sep = "")
        }
      }
    } else {
      cat("   ", subtype, ": 0 samples available (not in dataset)\n", sep = "")
    }
  }
  
  if (length(balanced_samples) == 0) {
    cat("No samples found for balancing\n")
    return(metadata)
  }
  
  balanced_meta <- do.call(rbind, balanced_samples)
  rownames(balanced_meta) <- NULL
  
  cat("Balanced dataset created with", nrow(balanced_meta), "samples from", 
      length(balanced_samples), "subtypes\n")
  
  return(balanced_meta)
}

balanced_meta <- create_balanced_dataset_improved(merged_meta)

if (nrow(balanced_meta) > 0) {
  balanced_expr <- merged_expr[, balanced_meta$sample_id, drop = FALSE]
  cat("NEW balanced dataset created with", nrow(balanced_meta), "samples\n")
} else {
  balanced_expr <- merged_expr
  cat("No samples left after balancing, using all samples\n")
}

# ==============================================================================
# STEP 5: Save final results
# ==============================================================================
cat("Saving FINAL results...\n")

write.csv(balanced_expr, "FINAL_balanced_all_expression_V2.csv", row.names = TRUE)
write.csv(balanced_meta, "FINAL_balanced_all_metadata_V2.csv", row.names = FALSE)
write.csv(merged_expr, "FINAL_complete_all_expression_V2.csv", row.names = TRUE)
write.csv(merged_meta, "FINAL_complete_all_metadata_V2.csv", row.names = FALSE)

# ==============================================================================
# STEP 6: Final summary
# ==============================================================================
cat("\nUPDATED COMPREHENSIVE ALL DATASET CREATED!\n")
cat("Final expression matrix:", nrow(balanced_expr), "genes x", ncol(balanced_expr), "samples\n")
cat("Final metadata:", nrow(balanced_meta), "samples\n")

cat("\nFinal Subtype Distribution:\n")
print(table(balanced_meta$subtype))

cat("\nDataset Distribution:\n")
print(table(balanced_meta$dataset_id))

cat("\nNEW Files saved:\n")
cat("   - FINAL_balanced_all_expression_V2.csv\n")
cat("   - FINAL_balanced_all_metadata_V2.csv\n")
cat("   - FINAL_complete_all_expression_V2.csv\n")
cat("   - FINAL_complete_all_metadata_V2.csv\n")

cat("\nPROCESS COMPLETED SUCCESSFULLY!\n")