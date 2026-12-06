
# ==============================================================================
# GENERATION OF KAIJU TAXONOMIC COUNT MATRICES
# ==============================================================================
# DESCRIPTION
# Generates taxonomic count matrices from Kaiju classification
# output files obtained through the KBase platform.

# INPUTS
# - Raw Kaiju classification output files.
# - Filtered Kaiju "-longtail" taxonomic report files.

# OUTPUTS
# - Taxonomic count matrices.

## IMPORTANT:
# These analyses were performed after filtering; therefore,
# the files include "filtered" in their names.
# Place all Kaiju "-longtail" output files (class, phylum,
# order, family, genus, species, etc.) in a single folder
# before running this script.
# ==============================================================================

# ==============================================================================
# === # 1. PACKAGE INSTALLATION (Run only the first time) # === #
# ==============================================================================
    install.packages("tidyverse")
# ==============================================================================
# === # 2. LOAD LIBRARIES # === #
# ==============================================================================
    library(tidyverse)
# ==============================================================================
# === # 3. LOCATE KAIJU (LONGTAIL) FILES # === #
# ==============================================================================
# We use the "-longtail" files because they preserve each taxon
# individually, rather than collapsing low-abundance taxa into
# a single "less than 0.1%" entry. This is essential for
# richness-based indices (e.g., Chao1) and rarefaction curves,
# which rely on individual taxon counts rather than aggregated
# values.

{ 
    # Select the folder containing the Kaiju output files
    kaiju_dir <- tcltk::tk_choose.dir(caption = "Select the folder containing the Kaiju longtail files")
    if (is.na(kaiju_dir) || kaiju_dir == "") {
    stop("No folder selected.")}
    
    # Select the output folder
    output_dir <- tcltk::tk_choose.dir(caption = "Select the folder to save the output matrices")
    if (is.na(output_dir) || output_dir == "") {
    stop("No output folder selected.")}
  
    # Locate Kaiju longtail files
    kaiju_files <- list.files(path = kaiju_dir,pattern = "longtail\\.kaijuReport$",full.names = TRUE)
    cat("Files found:", length(kaiju_files), "\n")
    if (length(kaiju_files) == 0) {
    stop("No Kaiju longtail files found in the selected folder.") }

 }
# ==============================================================================
# === # 4. FILE METADATA (taxonomic level and sample identification) # === #
# ==============================================================================
{ 
    file_metadata <- tibble(file_path = kaiju_files) %>%
    mutate(file_name = basename(file_path), taxonomic_level = str_extract(file_name, "(?<=filtered-)[a-z]+"),
    sample_id = file_name %>%
    str_remove("\\.kaijuReport$") %>%
    str_remove("-(class|phylum|order|family|genus|species)-longtail$") %>%
    str_remove("_filtered$") %>%
    str_replace("^AFS_", "SAF_") %>%
    str_replace("^PAS_", "PAST_"))
    print(file_metadata)
}
# ==============================================================================
# === # 5. FILE READING FUNCTION # === #
# ==============================================================================
    # The report contains a "file" column with the path
    # to the raw output (.kaiju), which differs from the report
    # filename itself (used in the join). We rename it to avoid
    # ambiguity.
{ 
    read_kaiju <- function(file_path) {readr::read_tsv(file_path, show_col_types = FALSE) %>%
    dplyr::rename(kaiju_raw_path = file) %>%
    dplyr::mutate(report_file = basename(file_path))}
}
# ==============================================================================
# === # 6. IMPORT KAIJU REPORTS AND JOIN METADATA # === #
# ==============================================================================
{ 
    all_data <- map_dfr(kaiju_files, read_kaiju) %>%
    dplyr::left_join(file_metadata %>%
    dplyr::select(file_name, taxonomic_level, sample_id),by = c("report_file" = "file_name"))
    cat("Rows imported", nrow(all_data), "\n")
}
# ==============================================================================
# === # 7. REMOVE NON-TAXON ROWS # === #
# ==============================================================================
    # Kaiju includes summary rows at the end of each report that
    # do not represent actual taxa:
    #   - "unclassified"
    #   - "cannot be assigned to a (non-viral) <level>"
    #   - "belong to a (non-viral) <level> with less than X% of all reads"
    # These rows have taxon_id = NA. If they are not removed before
    # count matrix generation, they may distort diversity indices
    # and rarefaction curves by being incorrectly treated as taxa.
    # We retain these rows separately for quality control
    # (e.g., percentage of classified reads per sample/taxonomic level).
{ 
    quality_control <- all_data %>%
    filter(is.na(taxon_id)) %>%
    select(sample_id, taxonomic_level, taxon_name, percent, reads)
    all_data_taxa <- all_data %>%
    filter(!is.na(taxon_id))
    cat("\nQuality control summary (non-taxon rows removed):\n")
    print(quality_control)
    write_tsv(quality_control, file.path (output_dir, "Kaiju_quality_control.tsv"))
}
# ==============================================================================
# === # 8. DATA CONSISTENCY CHECKS # === #
# ==============================================================================
{ 
    cat("\nTaxonomic levels found:\n")
    print(table(all_data_taxa$taxonomic_level))
    cat("\nSamples found:\n")
    print(unique(all_data_taxa$sample_id))
    cat("\nNA values in taxonomic_level (indicating failure to extract the level from the filename):\n")
    print(sum(is.na(all_data_taxa$taxonomic_level)))

    # Check expected Sample ID x Taxonomic Level
    # combinations and warn if any file is missing, rather than
    # allowing missing combinations to go unnoticed.
    
    expected_levels <- c("phylum", "class", "order", "family", "genus", "species")
    expected_samples <- unique(file_metadata$sample_id)
    expected_combinations <- expand_grid(sample_id = expected_samples,taxonomic_level  = expected_levels)
    present_combinations <- all_data_taxa %>%
    distinct(sample_id, taxonomic_level)
    missing_combinations <- anti_join(expected_combinations, present_combinations, by = c("sample_id", "taxonomic_level"))
    if (nrow(missing_combinations) > 0) {
    cat("\nWARNING -- missing Sample ID x Taxonomic Level combinations:\n")
    print(missing_combinations)
    } else {cat("\nOK -- all expected Sample ID x Taxonomic Level combinations are present.\n")}
}
# ==============================================================================
# === # 9. GENERATE COUNT MATRICES BY TAXONOMIC LEVEL # === #
# ==============================================================================
{ 
    generate_counts <- function(taxonomic_level) {
    final_table <- all_data_taxa %>%
    filter(.data$taxonomic_level == .env$taxonomic_level) %>%
    select(taxon_name, sample_id, reads) %>%
    group_by(taxon_name, sample_id) %>%
    summarise(reads = sum(reads, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from  = sample_id,values_from = reads,values_fill = 0)
    write_tsv(final_table, file.path (output_dir, paste0("Kaiju_counts_", taxonomic_level, ".tsv")))
    return(final_table)}
    taxonomic_levels <- c("phylum", "class", "order", "family", "genus", "species")
    count_matrices <- map(taxonomic_levels, generate_counts)
    names(count_matrices) <- taxonomic_levels
    cat("\nGenerated files:\n")
    print(list.files(output_dir, pattern = "^Kaiju_counts_.*\\.tsv$"))
  
}
# ==============================================================================
# === # 10. NEXT STEPS # === #
# ==============================================================================
    # The count matrices in 'count_matrices' (one per taxonomic
    # level) are structured as follows: rows = taxa, columns = samples.
