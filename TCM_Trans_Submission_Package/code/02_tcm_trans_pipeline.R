# ==============================================================================
# 02_tcm_trans_pipeline.R
# Reproducible TCM-Trans Cheminformatics Screening Pipeline (R >= 4.2)
# Directly ingests HERB_ingredient_info_v2.txt and paper5_supplementary_v4.xlsx
# ==============================================================================

suppressPackageStartupMessages({
  library(ChemmineR)
  library(data.table)
  library(readxl)
})

# Auto-detect OpenBabel binary (override via Sys.setenv(OBABEL_PATH = "..."))
OBABEL <- Sys.getenv("OBABEL_PATH", unset = Sys.which("obabel"))
if (OBABEL == "" && file.exists("/opt/homebrew/bin/obabel")) {
  OBABEL <- "/opt/homebrew/bin/obabel"
}
if (OBABEL == "" || !file.exists(OBABEL)) {
  stop("OpenBabel (obabel) not found. Install OpenBabel or set OBABEL_PATH.")
}

# ==============================================================================
# STEP 1: REFERENCE DATABASE CURATION & FINGERPRINT PRECOMPUTATION
# ==============================================================================

curate_herb_reference <- function(herb_file = "HERB_ingredient_info_v2.txt") {
  if (!file.exists(herb_file)) {
    stop(paste("Reference file not found:", herb_file))
  }
  ingredients <- fread(herb_file, sep = "\t", data.table = FALSE)
  
  # Filter 1 & 4: Valid non-empty SMILES and valid ingredient names
  valid <- ingredients[
    !is.na(ingredients$Canonical_smiles) & trimws(ingredients$Canonical_smiles) != "" &
    !is.na(ingredients$Ingredient_name) & trimws(ingredients$Ingredient_name) != "",
  ]
  valid$Canonical_smiles <- trimws(valid$Canonical_smiles)
  
  # Filter 2: Small-molecule cutoff (MW < 1,000 Da) if Molecular_weight column exists
  if ("Molecular_weight" %in% names(valid)) {
    mw_num <- suppressWarnings(as.numeric(valid$Molecular_weight))
    valid <- valid[is.na(mw_num) | mw_num < 1000, ]
  }
  
  # Filter 3: Deduplicate identical Canonical_smiles
  valid <- valid[!duplicated(valid$Canonical_smiles), ]
  rownames(valid) <- NULL
  return(valid)
}

precompute_fingerprints <- function(smiles_vector, output_file = "tcm_fps.rds") {
  if (file.exists(output_file)) {
    message("Loading cached TCM fingerprints from: ", output_file)
    return(readRDS(output_file))
  }
  
  message("Precomputing Atom-Pair fingerprints for ", length(smiles_vector), " TCM constituents...")
  smi_tmp <- tempfile(fileext = ".smi")
  sdf_tmp <- tempfile(fileext = ".sdf")
  on.exit(unlink(c(smi_tmp, sdf_tmp)), add = TRUE)
  
  writeLines(smiles_vector, smi_tmp)
  cmd <- sprintf("%s %s -O %s --gen2D", shQuote(OBABEL), shQuote(smi_tmp), shQuote(sdf_tmp))
  system(cmd, ignore.stdout = TRUE, ignore.stderr = TRUE)
  
  sdf_set <- read.SDFset(sdf_tmp)
  ap_set <- sdf2ap(sdf_set)
  saveRDS(ap_set, output_file)
  message("Saved fingerprint cache to: ", output_file)
  return(ap_set)
}

# ==============================================================================
# STEP 2: STRUCTURAL & PHYSICOCHEMICAL SIMILARITY FUNCTIONS
# ==============================================================================

smiles_to_ap_query <- function(smiles) {
  smi_tmp <- tempfile(fileext = ".smi")
  sdf_tmp <- tempfile(fileext = ".sdf")
  on.exit(unlink(c(smi_tmp, sdf_tmp)), add = TRUE)
  
  writeLines(smiles, smi_tmp)
  cmd <- sprintf("%s %s -O %s --gen2D", shQuote(OBABEL), shQuote(smi_tmp), shQuote(sdf_tmp))
  system(cmd, ignore.stdout = TRUE, ignore.stderr = TRUE)
  
  sdf <- read.SDFset(sdf_tmp)
  return(sdf2ap(sdf))
}

calculate_similarities <- function(query_fp, target_fps) {
  n <- length(target_fps)
  sim <- numeric(n)
  for (i in seq_len(n)) {
    sim[i] <- cmp.similarity(query_fp, target_fps[i])
  }
  return(sim)
}

estimate_properties <- function(smiles) {
  c_count <- nchar(gsub("[^Cc]", "", smiles))
  o_count <- nchar(gsub("[^Oo]", "", smiles))
  n_count <- nchar(gsub("[^Nn]", "", smiles))
  logP_est <- (c_count - o_count - n_count) / 10
  
  hbd <- length(gregexpr("O|N", smiles)[[1]])
  if (hbd == 1 && gregexpr("O|N", smiles)[[1]][1] == -1) hbd <- 0
  hba <- o_count + n_count
  
  return(list(logP = round(logP_est, 2), HBD = min(hbd, 10), HBA = min(hba, 10)))
}

estimate_properties_vec <- function(smiles_vec) {
  c_count <- nchar(gsub("[^Cc]", "", smiles_vec))
  o_count <- nchar(gsub("[^Oo]", "", smiles_vec))
  n_count <- nchar(gsub("[^Nn]", "", smiles_vec))
  logP <- round((c_count - o_count - n_count) / 10, 2)
  hbd <- pmin(o_count + n_count, 10)  # Fast vectorized polar-heteroatom proxy; exact RDKit HBD/HBA verified in 01_curate_and_verify_smiles.py
  hba <- pmin(o_count + n_count, 10)
  data.frame(logP = logP, HBD = hbd, HBA = hba)
}

property_similarity_vec <- function(q_props, t_props_df) {
  distance <- sqrt(
    ((q_props$logP - t_props_df$logP) / 5)^2 +
    ((q_props$HBD  - t_props_df$HBD)  / 10)^2 +
    ((q_props$HBA  - t_props_df$HBA)  / 10)^2
  )
  return(1 / (1 + distance))
}

# ==============================================================================
# STEP 3: QUERY DRUG ANALYSIS (WITH SELF-EXCLUSION & MACROMOLECULE FILTER)
# ==============================================================================

analyze_drug <- function(query_smiles, query_name,
                         target_data, target_fps, target_props_df,
                         w_struct = 0.70, w_phys = 0.30,
                         top_n = 15, exclude_self = TRUE  # Exports Top-15 candidate pool (rows 1-10 used for primary consensus; 1-20/30 for stability)) {
  
  start_time <- Sys.time()
  query_props <- estimate_properties(query_smiles)
  query_fp <- smiles_to_ap_query(query_smiles)
  
  struct_sim <- calculate_similarities(query_fp, target_fps)
  prop_sim <- property_similarity_vec(query_props, target_props_df)
  combined <- w_struct * struct_sim + w_phys * prop_sim
  
  # Optional self-exclusion (removes identical SMILES / exact name + salt forms)
  if (exclude_self) {
    q_norm <- tolower(trimws(query_name))
    t_norm <- tolower(trimws(target_data$Ingredient_name))
    is_self <- (target_data$Canonical_smiles == trimws(query_smiles)) |
               (t_norm == q_norm) |
               startsWith(t_norm, paste0(q_norm, " "))
    combined[is_self] <- -Inf
  }
  
  # Check CV > 20% macromolecule dispersion rule across top 10 raw candidates
  raw_top10_idx <- order(combined, decreasing = TRUE)[1:10]
  raw_top10_scores <- combined[raw_top10_idx]
  cv_pct <- (sd(raw_top10_scores) / mean(raw_top10_scores)) * 100
  is_monotonic <- all(diff(raw_top10_scores) <= 0)
  
  if (!is.na(cv_pct) && cv_pct > 20 && is_monotonic && (raw_top10_scores[1] - raw_top10_scores[2]) < 0.25) {
    combined[prop_sim <= 0.60] <- -Inf
  }
  
  top_idx <- order(combined, decreasing = TRUE)[seq_len(top_n)]
  
  results <- data.frame(
    query_drug = query_name,
    rank = seq_len(top_n),
    ingredient_id = if ("Ingredient_id" %in% names(target_data)) target_data$Ingredient_id[top_idx] else top_idx,
    name = target_data$Ingredient_name[top_idx],
    canonical_smiles = target_data$Canonical_smiles[top_idx],
    struct_sim = round(struct_sim[top_idx], 4),
    prop_sim = round(prop_sim[top_idx], 4),
    combined = round(combined[top_idx], 4),
    stringsAsFactors = FALSE
  )
  
  elapsed <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 2)
  message(sprintf("[%s] Completed in %.2f s (Top-1: %s, S_combined = %.4f)",
                  query_name, elapsed, results$name[1], results$combined[1]))
  return(results)
}

# ==============================================================================
# STEP 4: MAIN EXECUTION (BENCHMARKS + ALL 150 DRUGS FROM WORKBOOK)
# ==============================================================================

if (sys.nframe() == 0) {
  dir.create("results_top15", showWarnings = FALSE)
  
  # 1. Load & curate HERB 2.0 reference space
  target_data <- curate_herb_reference("HERB_ingredient_info_v2.txt")
  message("Curated TCM reference constituents: ", nrow(target_data))
  
  # 2. Precompute/load fingerprints and physicochemical matrix
  target_fps <- precompute_fingerprints(target_data$Canonical_smiles, "tcm_fps.rds")
  target_props_df <- estimate_properties_vec(target_data$Canonical_smiles)
  
  # 3. Run benchmark compounds (including Berberine self-excluded positive control)
  benchmarks <- data.frame(
    Drug_Name = c("Metformin", "Warfarin", "Berberine"),
    Canonical_SMILES = c(
      "CN(C)C(=N)NC(=N)N",
      "CC(=O)C(Cc1ccccc1)c1c(O)oc2ccccc2c1=O",
      "COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2"
    ),
    stringsAsFactors = FALSE
  )
  
  for (i in seq_len(nrow(benchmarks))) {
    res <- analyze_drug(benchmarks$Canonical_SMILES[i], benchmarks$Drug_Name[i],
                        target_data, target_fps, target_props_df,
                        top_n = 15, exclude_self = TRUE  # Exports Top-15 candidate pool (rows 1-10 used for primary consensus; 1-20/30 for stability))
    write.csv(res, file.path("results_top15", paste0("benchmark_", tolower(benchmarks$Drug_Name[i]), ".csv")), row.names = FALSE)
  }
  
  # 4. Ingest all 150 drugs directly from paper5_supplementary_v4.xlsx
  drugs_150 <- as.data.frame(read_excel("paper5_supplementary_v4.xlsx",
                                        sheet = "S2_150_Drugs_Profiling",
                                        skip = 3))[1:150, ]
  
  all_results <- vector("list", nrow(drugs_150))
  for (i in seq_len(nrow(drugs_150))) {
    d_name <- trimws(drugs_150$`Drug Name`[i])
    d_smi  <- trimws(drugs_150$`Canonical SMILES`[i])
    safe_name <- gsub("[^A-Za-z0-9_-]", "_", d_name)
    
    res <- analyze_drug(d_smi, d_name, target_data, target_fps, target_props_df,
                        top_n = 15, exclude_self = TRUE  # Exports Top-15 candidate pool (rows 1-10 used for primary consensus; 1-20/30 for stability))
    res$global_id <- drugs_150$`Global ID`[i]
    res$therapeutic_class <- drugs_150$`Therapeutic Class`[i]
    all_results[[i]] <- res
    write.csv(res, file.path("results_top15", paste0(sprintf("%03d_", i), safe_name, ".csv")), row.names = FALSE)
  }
  
  combined_df <- do.call(rbind, all_results)
  write.csv(combined_df, "all_150_drugs_top15_neighbors.csv", row.names = FALSE)
  message("All 150 drugs processed and saved to all_150_drugs_top15_neighbors.csv")
}
