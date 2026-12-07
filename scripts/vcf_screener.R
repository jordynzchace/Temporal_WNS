## ==============================================================================
## Script: vcf_screener.R
## Project: Comparative temporal genomics reveals divergent evolutionary responses to anthropogenic stressors in bats
##
## Description:
##   Filters and prepares ddRADseq VCF data for downstream analyses of genomic
##   diversity. Applies genotype-level quality control, evaluates individual
##   missingness and sequencing depth, and generates filtered datasets for
##   heterozygosity and allelic richness analyses.
##
## Author: Jordyn Chace
## Created: December 2026
##
## Usage:
##   Run after generating the population-level VCF files and corresponding
##   sample metadata. Update the input and output paths in the configuration
##   section before execution.
##
## Outputs:
##   Filtered genotype matrices, sample metadata, and quality-control summaries
##   used by genomic_diversity_analysis.R
##
##   tables/{SPP}_clean_geno_matrix.rds        He-path matrix
##   tables/{SPP}_clean_geno_matrix_AR.rds     AR-path matrix
##   tables/{SPP}_filtering_log.csv
##   tables/{SPP}_best_n_report.csv
##   plots/01–12_*.png
##
##
## Filtering details:
##
##   Prepare clean genotype matrices for genomic_diversity_analysis.R from a Populations VCF.
##   Produces TWO separate matrices per species that diverge before MAC filtering:
##
##     He-path  {SPP}_clean_geno_matrix.rds
##       — quality filtered, allele-balance filtered, MAC=2 applied
##       — used for He / uHe / Ho / pi / Fis in genomic_diversity_analysis.R
##       — genomic_diversity_analysis.R converts to dosage internally for calculation
##
##     AR-path  {SPP}_clean_geno_matrix_AR.rds
##       — quality filtered, NO allele-balance filter, NO MAC filter
##       — stricter missingness thresholds protect hierfstat rarefaction target
##       — used for allelic richness via hierfstat::allelic.richness()
##       — genomic_diversity_analysis.R converts to genind → hierfstat format internally
##
## WHY TWO MATRICES?
##   He:  allele-frequency-based. Allele balance filter removes suspect
##        heterozygotes. MAC=2 removes probable error singletons. Both are
##        appropriate: a miscalled heterozygote biases Ho; a singleton
##        contributes negligibly to He.
##
##   AR:  allele-count-based. Allele balance filter REMOVES heterozygotes
##        with imbalanced reads — but rare-allele heterozygotes have
##        inherently imbalanced reads by chance at low depth, so filtering
##        them would remove the biological signal. MAC=1 singletons ARE the
##        rare alleles that a bottleneck study aims to detect (Slatkin 1985;
##        O'Connor et al. 2015). hierfstat rarefaction sets the target
##        globally from the most constrained locus×population, so stricter
##        per-locus completeness protects the entire dataset's rarefaction depth.
##
## PIPELINE OVERVIEW:
##
##   SHARED (both paths):
##     1a. hard_filter()       depth + GQ quality
##     1b. filter_biallelic()  remove multiallelic sites
##     *** FORK ***
##
##   He path only:             AR path only:
##     1c. filter_allele_balance()    (skipped)
##     1d. missing_by_ind() Pass1 visualize   (same)
##     1e. missing_by_snp() Pass1 visualize   (same)
##     1f. missing_by_ind() remove            (same, same threshold)
##     1g. missing_by_snp() Pass2 remove      (AR: stricter threshold)
##     1h. min_mac()                          (skipped)
##     1i. extract genotype matrix            (same, character format)
##
##   STAGE 2 — Custom screens (on each genotype matrix independently)
##     Screen A. Depth disparity PRE vs POST     diagnostic
##     Screen B. Differential locus missingness  He: 20%, AR: 10%
##     Screen C. Individual missingness recheck  same threshold both
##     AR only:
##     Screen D. Min individuals per group per locus (AR_MIN_IND_PER_GROUP)
##
##   SAVE clean matrices as RDS (character genotype format "0/0","0/1","1/1")
##
##   STAGE 3 — He rarefaction (determines He best_n and best_x)
##     Violin/raincloud distributions at each n (PRE and POST)
##     Plateau detection → He best_n
##     Cumulative mean stability → He best_x
##
##
## NOTE: removed AR rarefaction testing to get best_n because hierfstats internally handles uneven sample sizes


###############################################################################
## LOAD PACKAGES
###############################################################################
library(SNPfiltR)
library(vcfR)
library(adegenet)
library(hierfstat)
library(dplyr)
library(tibble)
library(ggplot2)
library(patchwork)
library(gghalves)
library(tidyr)


###############################################################################
## USER CONFIGURATION — edit these for each species run one at a time
###############################################################################

SPP             <- "MYSE"   # species code, must match popmap pop column prefix
VCF_PATH        <- "/PATH/TO/SPECIES/SPECIFIC/VCF/FILE/MYSE_populations.snps.vcf" # generated in Stacks
POPMAP_PATH     <- "/PATH/TO/SPECIES/SPECIFIC/POPMAP/r70/MYSE_ind_meta.csv" # should be in dartR format
OUT_DIR         <- "/PATH/TO/SPECIES/SPECIFIC/OUTPUT/DIRECTORY/MYSE/" # this will overwrite per species, so ensure new output directory for each


## ---- Shared quality thresholds (both paths) ----
DEPTH_MIN        <- 3      # minimum read depth per genotype call
GQ_MIN           <- 30     # minimum genotype quality per call

## ---- He-path thresholds ----
IND_MISS_CUTOFF  <- 0.80   # max individual missingness — start here, lower if
# you see a clear gap in the distribution plot
LOCUS_MISS_CUTOFF <- 0.30  # max locus missingness after individual removal
# (70% completeness)
MIN_MAC          <- 2      # minimum minor allele count

## ---- He-path custom screen thresholds ----
DIFF_MISS_THRESH <- 0.20   # max PRE vs POST missingness difference per locus

## ---- AR-path thresholds ----
## Individual removal: same as He path — same individuals, same sequencing
AR_IND_MISS_CUTOFF    <- IND_MISS_CUTOFF   # inherit from He path
AR_LOCUS_MISS_CUTOFF  <- 0.10  # 90% completeness — protects rarefaction target
AR_DIFF_MISS_THRESH   <- 0.10  # stricter: rare-allele missingness is unrecoverable
AR_MIN_IND_PER_GROUP  <- 5     # minimum non-missing individuals per group per locus
# For MYSE PRE n=7 use 5; larger species use ~10
# Protects against rarefaction target collapse

## ---- He rarefaction settings ----
RAREFACTION_REPS <- 100    # replicates per n value
BEST_N_OVERRIDE  <- NULL   # set integer after examining plot 08 if needed
BEST_X_OVERRIDE  <- 100   # set integer after examining plot 09 if needed


## ---- Colors ----
SPP_COLORS <- c(
  EPFU_PRE  = "#FF6F61", EPFU_POST  = "#B0413E",
  LABO_PRE  = "#FFA500", LABO_POST  = "#CC8400",
  LACI_PRE  = "#8FBC8F", LACI_POST  = "#5C7A5B",
  MYLU_PRE  = "#4682B4", MYLU_POST  = "#2F4F6F",
  MYSE_PRE  = "#9370DB", MYSE_POST  = "#644F8D"
)

###############################################################################
## SETUP
###############################################################################

dir.create(OUT_DIR,                              recursive = TRUE,  showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "tables"),         recursive = FALSE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "plots"),          recursive = FALSE, showWarnings = FALSE)

## Resolve colors for this species
pre_label  <- paste0(SPP, "_PRE")
post_label <- paste0(SPP, "_POST")
pre_col    <- SPP_COLORS[pre_label]
post_col   <- SPP_COLORS[post_label]
spp_cols   <- setNames(c(pre_col, post_col), c(pre_label, post_label))

## Label-to-time helper
time_from_pop <- function(pop_vec) {
  ifelse(grepl("_PRE$", pop_vec), "PRE", "POST")
}

###############################################################################
## FILTERING LOG HELPER
###############################################################################

filtering_log <- tibble(
  step        = character(),
  path        = character(),
  description = character(),
  n_removed   = integer(),
  n_remaining = integer(),
  notes       = character()
)

log_step <- function(log_df, step, path, description, n_removed, n_remaining,
                     notes = "") {
  bind_rows(log_df,
            tibble(step = step, path = path, description = description,
                   n_removed = as.integer(n_removed),
                   n_remaining = as.integer(n_remaining), notes = notes))
}

filtering_log_path <- file.path(OUT_DIR, "tables",
                                paste0(SPP, "_filtering_log.csv"))

###############################################################################
## GENOTYPE MATRIX HELPER
## vcfR::extract.gt() returns character matrix ("0/0","0/1","1/1", NA)
## Rows = loci, cols = individuals — we transpose to individuals × loci
###############################################################################

extract_gt_matrix <- function(vcfR_obj) {
  gt <- vcfR::extract.gt(vcfR_obj, element = "GT", as.numeric = FALSE)
  ## Standardise phased calls (0|1 → 0/1)
  gt <- gsub("\\|", "/", gt)
  ## Transpose to individuals × loci
  t(gt)
}

###############################################################################
## DOSAGE CONVERSION HELPER (used in Stage 3 He rarefaction)
## Character genotype matrix → integer dosage matrix (0/1/2)
###############################################################################

gt_to_dosage <- function(gt_matrix) {
  out <- matrix(
    dplyr::case_when(
      as.vector(gt_matrix) %in% c("0/0")       ~ 0L,
      as.vector(gt_matrix) %in% c("0/1","1/0") ~ 1L,
      as.vector(gt_matrix) %in% c("1/1")       ~ 2L,
      TRUE                                      ~ NA_integer_
    ),
    nrow = nrow(gt_matrix),
    ncol = ncol(gt_matrix),
    dimnames = dimnames(gt_matrix)
  )
  out
}



###############################################################################
## RAREFACTION HELPERS
###############################################################################

## Generate up to pool_size unique subsets of size n from ind_ids
generate_subset_pool <- function(ind_ids, n, pool_size = 1000) {
  max_combos <- choose(length(ind_ids), n)
  if (pool_size > max_combos) pool_size <- max_combos
  if (max_combos <= pool_size) {
    return(combn(ind_ids, n, simplify = FALSE))
  }
  pool <- list()
  seen <- new.env(hash = TRUE)
  while (length(pool) < pool_size) {
    s   <- sort(sample(ind_ids, n))
    key <- paste(s, collapse = "_")
    if (!exists(key, envir = seen)) {
      pool[[length(pool) + 1]] <- s
      assign(key, TRUE, envir = seen)
    }
  }
  pool
}

## He/uHe per-locus stats from dosage matrix
calc_pop_stats_dosage <- function(dosage_mat, pop_vector) {
  results <- list()
  for (pop in unique(pop_vector)) {
    idx    <- which(pop_vector == pop)
    submat <- dosage_mat[idx, , drop = FALSE]
    n_obs  <- colSums(!is.na(submat))
    Ho     <- colMeans(submat == 1L, na.rm = TRUE)
    tot    <- 2 * n_obs
    p      <- colSums((submat == 0L) * 2L + (submat == 1L), na.rm = TRUE)
    q      <- colSums((submat == 2L) * 2L + (submat == 1L), na.rm = TRUE)
    pi_val <- 1 - ((p*(p-1)/2 + q*(q-1)/2) / (tot*(tot-1)/2))
    He     <- 1 - (p/tot)^2 - (q/tot)^2
    N      <- tot / 2
    uHe    <- He * (2*N) / (2*N - 1)
    Fis_pi  <- (pi_val - Ho) / pi_val; Fis_pi[pi_val == 0] <- NA
    Fis_uHe <- 1 - (Ho / uHe)
    results[[pop]] <- data.frame(
      locus = colnames(dosage_mat),
      Ho, pi = pi_val, He, uHe, Fis_pi, Fis_uHe
    )
  }
  results
}

## Summarise per-locus stats to per-replicate means
summarise_to_means <- function(stats_df) {
  metrics <- c("Ho","pi","He","uHe","Fis_pi","Fis_uHe")
  bind_rows(lapply(metrics, function(m) {
    tibble(metric = m, mean_val = mean(stats_df[[m]], na.rm = TRUE))
  }))
}

## Plateau detection: find n where CV drops below threshold and stays there
detect_plateau <- function(curve_df, metric_col = "mean_val",
                           stability_pct = 0.03, cv_col = "cv_val",
                           cv_threshold = 0.10) {
  ## curve_df has columns: n, mean_val, cv_val
  ## Returns best_n (integer) or NA if not detected
  ns <- sort(unique(curve_df$n))
  if (length(ns) < 3) return(NA_integer_)
  for (i in seq_along(ns)) {
    n_i   <- ns[i]
    row_i <- curve_df[curve_df$n == n_i, ]
    if (nrow(row_i) == 0) next
    ## CV below threshold
    if (!is.na(row_i[[cv_col]]) && row_i[[cv_col]] > cv_threshold) next
    ## Mean change from this n to max_n < stability_pct of mean at n_i
    remaining <- curve_df[curve_df$n >= n_i, ]
    mean_i    <- row_i[[metric_col]]
    if (is.na(mean_i) || mean_i == 0) next
    max_change <- max(abs(remaining[[metric_col]] - mean_i), na.rm = TRUE)
    if (max_change / abs(mean_i) <= stability_pct) return(as.integer(n_i))
  }
  NA_integer_
}

## best_x detection: find x where cumulative mean changes < tol_pct
detect_bestx <- function(cum_df, tol_pct = 0.005) {
  ## cum_df has columns: x, cum_mean
  xs   <- cum_df$x
  vals <- cum_df$cum_mean
  if (length(vals) < 10) return(NA_integer_)
  final_val <- vals[length(vals)]
  if (is.na(final_val) || final_val == 0) return(NA_integer_)
  for (i in seq_along(xs)) {
    tail_change <- max(abs(vals[i:length(vals)] - vals[i]), na.rm = TRUE)
    if (tail_change / abs(final_val) <= tol_pct) return(as.integer(xs[i]))
  }
  NA_integer_
}

###############################################################################
## STAGE 1 — SNPFILTR QUALITY FILTERING
## Both paths start together, fork at allele balance
###############################################################################

cat("\n--- STAGE 1: SNPfiltR quality filtering ---\n\n")

## ---- Load data ----
popmap  <- read.csv(POPMAP_PATH)
vcfR_in <- vcfR::read.vcfR(VCF_PATH)

cat(sprintf("Raw VCF: %d individuals x %d variants\n",
            ncol(vcfR_in@gt) - 1L, nrow(vcfR_in@fix)))

## Confirm label structure
cat("\nPopulation label check:\n")
print(table(popmap$pop))
cat(sprintf("\nPRE label: %s | POST label: %s\n", pre_label, post_label))
stopifnot(pre_label  %in% popmap$pop)
stopifnot(post_label %in% popmap$pop)

## ---- Step 1a: hard_filter (depth + GQ) ---- SHARED ----
cat(sprintf("\nStep 1a: hard_filter (depth >= %d, GQ >= %d)\n",
            DEPTH_MIN, GQ_MIN))
vcfR_filt <- SNPfiltR::hard_filter(vcfR_in, depth = DEPTH_MIN, gq = GQ_MIN)
filtering_log <- log_step(filtering_log, "1a", "both",
                          "hard_filter depth+GQ", 0L, nrow(vcfR_filt@fix),
                          sprintf("depth=%d, gq=%d", DEPTH_MIN, GQ_MIN))

## ---- Step 1b: filter_biallelic ---- SHARED ----
cat("\nStep 1b: filter_biallelic\n")
vcfR_filt <- SNPfiltR::filter_biallelic(vcfR_filt)
filtering_log <- log_step(filtering_log, "1b", "both",
                          "filter_biallelic", 0L, nrow(vcfR_filt@fix), "")

## =====================================================================
## *** FORK: He path vs AR path ***
## vcfR_he  — will receive allele balance filter + MAC
## vcfR_ar  — will NOT receive allele balance filter or MAC
## =====================================================================

vcfR_he <- vcfR_filt   # He path working copy
vcfR_ar <- vcfR_filt   # AR path working copy

cat("\n>> Fork: He path and AR path now diverge <<\n\n")

## =====================================================================
## HE PATH
## =====================================================================

cat("-- He path --\n")

## ---- Step 1c (He): allele balance ----
cat("Step 1c (He): filter_allele_balance\n")
vcfR_he <- SNPfiltR::filter_allele_balance(vcfR_he)
filtering_log <- log_step(filtering_log, "1c", "He",
                          "filter_allele_balance", 0L, nrow(vcfR_he@fix), "He path only")

## ---- Step 1d (He): individual missingness Pass 1 — visualise ----
cat("Step 1d (He): missing_by_ind Pass 1 (visualise)\n")
p_ind_miss_he_v <- SNPfiltR::missing_by_sample(vcfR_he)

ggsave(file.path(OUT_DIR, "plots",
                 paste0(SPP, "_01_He_ind_miss_pass1.png")),
       plot = last_plot(), width = 8, height = 5, dpi = 300)



## ---- Step 1e (He): locus missingness Pass 1 — visualise ----
cat("Step 1e (He): missing_by_snp Pass 1 (visualise)\n")
p_locus_miss_he_v <- SNPfiltR::missing_by_snp(vcfR_he)

ggsave(file.path(OUT_DIR, "plots",
                 paste0(SPP, "_02_He_locus_miss_pass1.png")),
       plot = last_plot(), width = 8, height = 5, dpi = 300)

## ---- Step 1f (He): individual removal ----
# Skipping for MYSE for first pass
cat(sprintf("Step 1f (He): missing_by_ind cutoff = %.2f\n", IND_MISS_CUTOFF))
n_ind_pre_he  <- ncol(vcfR_he@gt) - 1L
vcfR_he       <- SNPfiltR::missing_by_sample(vcfR_he, cutoff = IND_MISS_CUTOFF)
n_ind_post_he <- ncol(vcfR_he@gt) - 1L
filtering_log <- log_step(filtering_log, "1f", "He",
                          "individual removal", n_ind_pre_he - n_ind_post_he, n_ind_post_he,
                          sprintf("cutoff=%.2f", IND_MISS_CUTOFF))

SNPfiltR::missing_by_snp(vcfR_he)

## ---- Step 1g (He): locus missingness Pass 2 — apply cutoff ----
cat(sprintf("Step 1g (He): missing_by_snp cutoff = %.2f\n", LOCUS_MISS_CUTOFF))
n_loci_pre_he  <- nrow(vcfR_he@fix)
vcfR_he        <- SNPfiltR::missing_by_snp(vcfR_he, cutoff = 1 - LOCUS_MISS_CUTOFF)
n_loci_post_he <- nrow(vcfR_he@fix)
filtering_log  <- log_step(filtering_log, "1g", "He",
                           "locus missingness Pass2", n_loci_pre_he - n_loci_post_he, n_loci_post_he,
                           sprintf("max_miss=%.2f", LOCUS_MISS_CUTOFF))

missing_by_sample(vcfR_he)

## ---- Step 1h (He): MAC filter ----
cat(sprintf("Step 1h (He): min_mac MAC >= %d\n", MIN_MAC))
n_loci_pre_mac <- nrow(vcfR_he@fix)
vcfR_he        <- SNPfiltR::min_mac(vcfR_he, min.mac = MIN_MAC)
n_loci_post_mac <- nrow(vcfR_he@fix)
filtering_log  <- log_step(filtering_log, "1h", "He",
                           "MAC filter", n_loci_pre_mac - n_loci_post_mac, n_loci_post_mac,
                           sprintf("min_mac=%d", MIN_MAC))

## MAC filter plot
p_mac <- SNPfiltR::missing_by_snp(vcfR_he)

ggsave(file.path(OUT_DIR, "plots",
                 paste0(SPP, "_03_He_mac_filter.png")),
       plot = last_plot(), width = 8, height = 5, dpi = 300)

missing_by_sample(vcfR_he)

# MANUALLY LOOK TO SEE IF ANY MARGINAL CASES
#For LABO still an individual over 50% missingness it seems
# For LACI all seem ok
#vcfR_he       <- SNPfiltR::missing_by_sample(vcfR_he, cutoff = 0.49)


#n_ind_post_manual <- ncol(vcfR_he@gt) - 1L
#filtering_log  <- log_step(filtering_log, "1h_manual", "He",
#                           "Manual, just below 50% cut off", n_ind_post_he - n_ind_post_manual, n_ind_post_manual,
#                           sprintf("min_mac=%d", MIN_MAC))

SNPfiltR::missing_by_sample(vcfR_he)
SNPfiltR::missing_by_snp(vcfR_he)

## ---- Step 1i (He): extract character genotype matrix ----
cat("Step 1i (He): extract genotype matrix\n")
geno_mat_he <- extract_gt_matrix(vcfR_he)
cat(sprintf("He genotype matrix: %d individuals x %d loci\n",
            nrow(geno_mat_he), ncol(geno_mat_he)))

## Assign pre/post IDs for He path
## Use popmap filtered to individuals remaining in vcfR_he
he_inds    <- colnames(vcfR_he@gt)[-1]
popmap_he  <- popmap[popmap$id %in% he_inds, ]
pre_ids_he <- popmap_he$id[popmap_he$pop == pre_label]
post_ids_he <- popmap_he$id[popmap_he$pop == post_label]
cat(sprintf("He PRE n=%d | POST n=%d\n",
            length(pre_ids_he), length(post_ids_he)))

## =====================================================================
## AR PATH
## =====================================================================

cat("\n-- AR path --\n")
cat("  Allele balance filter: SKIPPED (rare-allele heterozygotes preserved)\n")
cat("  MAC filter:            SKIPPED (singletons are the bottleneck signal)\n\n")

## ---- Step 1c (AR): individual missingness Pass 1 — visualise ----
cat("Step 1c (AR): missing_by_ind Pass 1 (visualise)\n")
p_ind_miss_ar_v <- SNPfiltR::missing_by_sample(vcfR_ar)
ggsave(file.path(OUT_DIR, "plots",
                 paste0(SPP, "_04_AR_ind_miss_pass1.png")),
       plot = last_plot(), width = 8, height = 5, dpi = 300)

## ---- Step 1d (AR): locus missingness Pass 1 — visualise ----
cat("Step 1d (AR): missing_by_snp Pass 1 (visualise)\n")
p_locus_miss_ar_v <- SNPfiltR::missing_by_snp(vcfR_ar)
ggsave(file.path(OUT_DIR, "plots",
                 paste0(SPP, "_05_AR_locus_miss_pass1.png")),
       plot = last_plot(), width = 8, height = 5, dpi = 300)

## ---- Step 1e (AR): individual removal ----
cat(sprintf("Step 1e (AR): missing_by_ind cutoff = %.2f\n", AR_IND_MISS_CUTOFF))
n_ind_pre_ar  <- ncol(vcfR_ar@gt) - 1L
vcfR_ar       <- SNPfiltR::missing_by_sample(vcfR_ar, cutoff = AR_IND_MISS_CUTOFF) # change back to AR_IND_MISS_CUTOFF after LABO (0.75), after LACI (0.70)
n_ind_post_ar <- ncol(vcfR_ar@gt) - 1L
filtering_log <- log_step(filtering_log, "1e", "AR",
                          "individual removal", n_ind_pre_ar - n_ind_post_ar, n_ind_post_ar,
                          sprintf("cutoff=%.2f", AR_IND_MISS_CUTOFF)) # change back to AR_IND_MISS_CUTOFF after LABO (0.75)


pre_loc_filt <- vcfR_ar

## ---- Step 1f (AR): locus missingness Pass 2 — stricter cutoff ----
cat(sprintf("Step 1f (AR): missing_by_snp cutoff = %.2f (90%% completeness)\n",
            AR_LOCUS_MISS_CUTOFF))
n_loci_pre_ar  <- nrow(vcfR_ar@fix)
vcfR_ar        <- SNPfiltR::missing_by_snp(vcfR_ar,
                                           cutoff = 1 - AR_LOCUS_MISS_CUTOFF)
n_loci_post_ar <- nrow(vcfR_ar@fix)
filtering_log  <- log_step(filtering_log, "1f", "AR",
                           "locus missingness Pass2 (strict)", n_loci_pre_ar - n_loci_post_ar,
                           n_loci_post_ar, sprintf("max_miss=%.2f", AR_LOCUS_MISS_CUTOFF))

SNPfiltR::missing_by_sample(vcfR_ar)
SNPfiltR::missing_by_snp(vcfR_ar)


# For LACI there is an option now to remove 219, and possibly 214, I want to see how the missing data for 114 changes when I remove 219
# I ended up removing both



## ---- Step 1g (AR): extract character genotype matrix ----
cat("Step 1g (AR): extract genotype matrix\n")
geno_mat_ar <- extract_gt_matrix(vcfR_ar)
cat(sprintf("AR genotype matrix (pre-Screen): %d individuals x %d loci\n",
            nrow(geno_mat_ar), ncol(geno_mat_ar)))

## Assign pre/post IDs for AR path
ar_inds    <- colnames(vcfR_ar@gt)[-1]
popmap_ar  <- popmap[popmap$id %in% ar_inds, ]
pre_ids_ar <- popmap_ar$id[popmap_ar$pop == pre_label]
post_ids_ar <- popmap_ar$id[popmap_ar$pop == post_label]
cat(sprintf("AR PRE n=%d | POST n=%d\n",
            length(pre_ids_ar), length(post_ids_ar)))

###############################################################################
## STAGE 2 — CUSTOM SCREENS
## Screen A: depth disparity (diagnostic, both paths)
## Screen B: differential locus missingness (removal, different thresholds)
## Screen C: individual recheck (removal, both paths)
## Screen D: AR only — min individuals per group per locus
###############################################################################

cat("\n--- STAGE 2: Custom screens ---\n\n")

## =====================================================================
## SCREEN A — Depth disparity PRE vs POST (diagnostic only)
## Extracts mean depth per individual from the vcfR object
## =====================================================================

screen_a_depth_plot <- function(vcfR_obj, popmap_sub, pre_ids, post_ids,
                                path_label, plot_path) {
  
  dp <- vcfR::extract.gt(vcfR_obj, element = "DP", as.numeric = TRUE)
  ind_depth <- colMeans(dp, na.rm = TRUE)
  
  depth_df <- tibble(
    id    = names(ind_depth),
    depth = ind_depth
  ) %>%
    left_join(popmap_sub, by = "id") %>%
    mutate(time = time_from_pop(pop))
  
  p <- ggplot(depth_df, aes(x = time, y = depth, fill = pop, color = pop)) +
    geom_boxplot(width = 0.4, outlier.shape = NA, alpha = 0.6) +
    geom_jitter(width = 0.1, alpha = 0.5, size = 1.5) +
    scale_fill_manual(values  = spp_cols) +
    scale_color_manual(values = spp_cols) +
    theme_classic() +
    labs(
      title    = paste0(SPP, " (", path_label, "): Mean per-individual depth PRE vs POST"),
      subtitle = "Diagnostic only — large difference may confound diversity comparisons",
      x = "", y = "Mean depth per individual"
    ) +
    theme(legend.position = "none")
  
  ggsave(plot_path, plot = p, width = 6, height = 5, dpi = 300)
  invisible(depth_df)
}

## He path Screen A
screen_a_depth_plot(
  vcfR_he, popmap_he, pre_ids_he, post_ids_he, "He path",
  file.path(OUT_DIR, "plots", paste0(SPP, "_06_He_depth_disparity.png"))
)

## AR path Screen A
screen_a_depth_plot(
  vcfR_ar, popmap_ar, pre_ids_ar, post_ids_ar, "AR path",
  file.path(OUT_DIR, "plots", paste0(SPP, "_07_AR_depth_disparity.png"))
)

## =====================================================================
## SCREEN B — Differential locus missingness PRE vs POST
## Removes loci where one temporal group is systematically missing
## He threshold: DIFF_MISS_THRESH (0.20)
## AR threshold: AR_DIFF_MISS_THRESH (0.10)
## =====================================================================

screen_b_diff_miss <- function(geno_mat, pre_ids, post_ids, threshold,
                               path_label, plot_path) {
  
  pre_mat  <- geno_mat[pre_ids,  , drop = FALSE]
  post_mat <- geno_mat[post_ids, , drop = FALSE]
  
  miss_pre  <- colMeans(is.na(pre_mat))
  miss_post <- colMeans(is.na(post_mat))
  diff      <- abs(miss_pre - miss_post)
  
  flagged <- names(diff)[diff > threshold]
  
  plot_df <- tibble(
    locus     = names(diff),
    miss_pre  = miss_pre,
    miss_post = miss_post,
    diff      = diff,
    flagged   = diff > threshold
  )
  
  p <- ggplot(plot_df, aes(x = miss_pre, y = miss_post, color = flagged)) +
    geom_point(alpha = 0.3, size = 0.6) +
    geom_abline(slope = 1, intercept =  threshold,
                linetype = "dotted", color = "red3", linewidth = 0.7) +
    geom_abline(slope = 1, intercept = -threshold,
                linetype = "dotted", color = "red3", linewidth = 0.7) +
    geom_abline(slope = 1, intercept = 0,
                linetype = "dashed", color = "grey40") +
    scale_color_manual(
      values = c(`FALSE` = "grey60", `TRUE` = "red3"),
      labels = c(`FALSE` = sprintf("Retained (%d)",  sum(!plot_df$flagged)),
                 `TRUE`  = sprintf("Flagged (%d)", sum(plot_df$flagged)))
    ) +
    theme_classic() +
    labs(
      title    = paste0(SPP, " (", path_label,
                        "): Differential missingness PRE vs POST"),
      subtitle = sprintf("Threshold = \u00b1%.0f%% | %d loci removed",
                         threshold * 100, length(flagged)),
      x = "Missingness in PRE", y = "Missingness in POST",
      color = NULL
    )
  
  ggsave(plot_path, plot = p, width = 7, height = 5, dpi = 300)
  
  list(flagged = flagged, plot_df = plot_df)
}

## He path Screen B
cat(sprintf("Screen B (He): differential missingness threshold = %.0f%%\n",
            DIFF_MISS_THRESH * 100))
sb_he <- screen_b_diff_miss(
  geno_mat_he, pre_ids_he, post_ids_he, DIFF_MISS_THRESH, "He path",
  file.path(OUT_DIR, "plots", paste0(SPP, "_08_He_diff_missingness.png"))
)
geno_mat_he <- geno_mat_he[, !colnames(geno_mat_he) %in% sb_he$flagged, drop = FALSE]
cat(sprintf("  Removed %d loci | Remaining: %d\n",
            length(sb_he$flagged), ncol(geno_mat_he)))
filtering_log <- log_step(filtering_log, "2b", "He",
                          "Screen B differential missingness",
                          length(sb_he$flagged), ncol(geno_mat_he),
                          sprintf("threshold=%.2f", DIFF_MISS_THRESH))

## AR path Screen B
cat(sprintf("Screen B (AR): differential missingness threshold = %.0f%%\n",
            AR_DIFF_MISS_THRESH * 100))
sb_ar <- screen_b_diff_miss(
  geno_mat_ar, pre_ids_ar, post_ids_ar, AR_DIFF_MISS_THRESH, "AR path",
  file.path(OUT_DIR, "plots", paste0(SPP, "_09_AR_diff_missingness.png"))
)
geno_mat_ar <- geno_mat_ar[, !colnames(geno_mat_ar) %in% sb_ar$flagged, drop = FALSE]
cat(sprintf("  Removed %d loci | Remaining: %d\n",
            length(sb_ar$flagged), ncol(geno_mat_ar)))
filtering_log <- log_step(filtering_log, "2b", "AR",
                          "Screen B differential missingness (strict)",
                          length(sb_ar$flagged), ncol(geno_mat_ar),
                          sprintf("threshold=%.2f", AR_DIFF_MISS_THRESH))

## =====================================================================
## SCREEN C — Individual missingness recheck after locus removal
## Locus removal can leave some individuals with elevated missingness
## =====================================================================

screen_c_ind_recheck <- function(geno_mat, popmap_sub, path_label, plot_path) {
  
  miss_ind <- rowMeans(is.na(geno_mat))
  
  miss_df <- tibble(
    id      = names(miss_ind),
    missing = miss_ind
  ) %>%
    left_join(popmap_sub, by = "id") %>%
    mutate(time = time_from_pop(pop))
  
  p <- ggplot(miss_df, aes(x = reorder(id, missing), y = missing,
                           fill = pop, color = pop)) +
    geom_col(alpha = 0.7) +
    geom_hline(yintercept = IND_MISS_CUTOFF, linetype = "dashed",
               color = "red3") +
    scale_fill_manual(values  = spp_cols) +
    scale_color_manual(values = spp_cols) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7)) +
    labs(
      title    = paste0(SPP, " (", path_label, "): Individual missingness after locus removal"),
      subtitle = paste0("Dashed line = original cutoff ", IND_MISS_CUTOFF),
      x = "Individual", y = "Proportion missing"
    )
  
  ggsave(plot_path, plot = p, width = 10, height = 5, dpi = 300)
  
  ## Flag any individuals now above the original cutoff
  flagged <- miss_df$id[miss_df$missing > IND_MISS_CUTOFF]
  if (length(flagged) > 0) {
    cat(sprintf("  WARNING (%s): %d individuals now above %.2f missing after locus removal:\n",
                path_label, length(flagged), IND_MISS_CUTOFF))
    cat(paste("   ", flagged, collapse = "\n"), "\n")
    cat("  Consider removing these individuals manually if missingness is severe.\n")
  } else {
    cat(sprintf("  Screen C (%s): all individuals below %.2f threshold. OK.\n",
                path_label, IND_MISS_CUTOFF))
  }
  
  invisible(miss_df)
}

cat("\nScreen C: individual missingness recheck\n")
screen_c_ind_recheck(
  geno_mat_he, popmap_he, "He path",
  file.path(OUT_DIR, "plots", paste0(SPP, "_10_He_ind_recheck.png"))
)
screen_c_ind_recheck(
  geno_mat_ar, popmap_ar, "AR path",
  file.path(OUT_DIR, "plots", paste0(SPP, "_11_AR_ind_recheck.png"))
)

## =====================================================================
## SCREEN D — AR only: minimum individuals per group per locus
## Protects rarefaction target from being dragged down by sparse loci
## =====================================================================

cat(sprintf("\nScreen D (AR only): min %d individuals per group per locus\n",
            AR_MIN_IND_PER_GROUP))

pre_mat_ar  <- geno_mat_ar[pre_ids_ar,  , drop = FALSE]
post_mat_ar <- geno_mat_ar[post_ids_ar, , drop = FALSE]

n_obs_pre  <- colSums(!is.na(pre_mat_ar))
n_obs_post <- colSums(!is.na(post_mat_ar))

flagged_d  <- colnames(geno_mat_ar)[
  n_obs_pre  < AR_MIN_IND_PER_GROUP |
    n_obs_post < AR_MIN_IND_PER_GROUP
]

geno_mat_ar <- geno_mat_ar[
  , !colnames(geno_mat_ar) %in% flagged_d, drop = FALSE]

cat(sprintf("  Removed %d loci | Remaining: %d\n",
            length(flagged_d), ncol(geno_mat_ar)))
filtering_log <- log_step(filtering_log, "2d", "AR",
                          "Screen D min individuals per group",
                          length(flagged_d), ncol(geno_mat_ar),
                          sprintf("min_ind=%d", AR_MIN_IND_PER_GROUP))

## =====================================================================
## SAVE CLEAN MATRICES AND FILTERING LOG
## =====================================================================

cat("\n--- Saving clean matrices ---\n")

he_rds_path <- file.path(OUT_DIR, "tables",
                         paste0(SPP, "_clean_geno_matrix.rds"))
ar_rds_path <- file.path(OUT_DIR, "tables",
                         paste0(SPP, "_clean_geno_matrix_AR.rds"))

saveRDS(geno_mat_he, he_rds_path)
saveRDS(geno_mat_ar, ar_rds_path)

write.csv(filtering_log, filtering_log_path, row.names = FALSE)

cat(sprintf("He matrix saved:        %s\n", he_rds_path))
cat(sprintf("AR matrix saved:        %s\n", ar_rds_path))
cat(sprintf("He: %d ind x %d loci | AR: %d ind x %d loci\n",
            nrow(geno_mat_he), ncol(geno_mat_he),
            nrow(geno_mat_ar), ncol(geno_mat_ar)))

###############################################################################
## STAGE 3 — He RAREFACTION (finds He best_n and best_x)
##
## Shows VIOLIN/RAINCLOUD distributions at each n for PRE and POST.
## The spread of the violin at small n illustrates WHY best_n matters —
## low n produces wide, uncertain distributions that stabilise as n grows.
## Separate panels for He and uHe.
###############################################################################

cat("\n--- STAGE 3: He rarefaction ---\n\n")

## Determine n range
max_n_he <- min(length(pre_ids_he), length(post_ids_he))
if (!is.null(BEST_N_OVERRIDE)) max_n_he <- min(as.integer(BEST_N_OVERRIDE) + 3L,
                                               max_n_he)
n_vals_he <- 2L:max_n_he
cat(sprintf("Testing He n = 2..%d with %d reps\n",
            max_n_he, RAREFACTION_REPS))


## Run He rarefaction — collect all replicate-level mean values per n
start_time <- Sys.time()
cat("Start time:", format(start_time), "\n")

he_reps_all <- bind_rows(lapply(n_vals_he, function(n) {
  
  pool_pre  <- generate_subset_pool(pre_ids_he,  n, RAREFACTION_REPS)
  pool_post <- generate_subset_pool(post_ids_he, n, RAREFACTION_REPS)
  n_reps    <- min(length(pool_pre), length(pool_post), RAREFACTION_REPS)
  
  dosage_he <- gt_to_dosage(geno_mat_he)
  
  bind_rows(lapply(seq_len(n_reps), function(i) {
    ## PRE replicate
    s_pre   <- pool_pre[[i]]
    st_pre  <- calc_pop_stats_dosage(dosage_he[s_pre, , drop = FALSE],
                                     rep(pre_label, n))
    sm_pre  <- summarise_to_means(st_pre[[pre_label]])
    
    ## POST replicate
    s_post  <- pool_post[[i]]
    st_post <- calc_pop_stats_dosage(dosage_he[s_post, , drop = FALSE],
                                     rep(post_label, n))
    sm_post <- summarise_to_means(st_post[[post_label]])
    
    bind_rows(
      sm_pre  %>% mutate(n = n, replicate = i, population = pre_label),
      sm_post %>% mutate(n = n, replicate = i, population = post_label)
    )
  }))
}))

end_time <- Sys.time()
cat("End time:", format(end_time), "\n")

He_rarefaction_runtime <- cat("Total runtime:", difftime(end_time, start_time, units = "mins"), "minutes\n")

## Compute per-n summary for plateau detection (He and uHe)
he_curve <- he_reps_all %>%
  filter(metric %in% c("He","uHe")) %>%
  group_by(metric, population, n) %>%
  summarise(
    mean_val = mean(mean_val, na.rm = TRUE),
    sd_val   = sd(mean_val,   na.rm = TRUE),
    cv_val   = sd(mean_val, na.rm = TRUE) / abs(mean(mean_val, na.rm = TRUE)),
    .groups  = "drop"
  )

## Plateau detection per population (He metric)
plateau_pre_he  <- detect_plateau(
  he_curve %>% filter(metric == "He", population == pre_label))
plateau_post_he <- detect_plateau(
  he_curve %>% filter(metric == "He", population == post_label))

cat(sprintf("He plateau: PRE = %s | POST = %s\n",
            ifelse(is.na(plateau_pre_he),  "NOT DETECTED", plateau_pre_he),
            ifelse(is.na(plateau_post_he), "NOT DETECTED", plateau_post_he)))

## Resolve best_n (use whichever population stabilises later)
if (!is.null(BEST_N_OVERRIDE)) {
  best_n_recommended <- as.integer(BEST_N_OVERRIDE)
  best_n_source      <- "manual override (BEST_N_OVERRIDE)"
  cat(sprintf("Using BEST_N_OVERRIDE = %d\n", best_n_recommended))
} else {
  ns_det <- c(plateau_pre_he, plateau_post_he)
  ns_det <- ns_det[!is.na(ns_det)]
  if (length(ns_det) == 0) {
    cat("\n*** He PLATEAU NOT DETECTED — ACTION REQUIRED ***\n")
    cat("Set BEST_N_OVERRIDE in the configuration block.\n")
    cat("Open plot 12_He_rarefaction.png and choose visually.\n")
    stop("He plateau not detected. Set BEST_N_OVERRIDE and re-run Stage 3.")
  }
  best_n_recommended <- min(max(ns_det), max_n_he)
  best_n_source      <- "algorithm"
}

cat(sprintf("He best_n = %d (%s)\n", best_n_recommended, best_n_source))

## ---- He rarefaction plot: violins at each n ----

build_he_violin_plot <- function(reps_df, metric_name, best_n,
                                 pre_label, post_label, spp_cols) {
  
  df_plot <- reps_df %>%
    filter(metric == metric_name) %>%
    mutate(
      population = factor(population, levels = c(pre_label, post_label)),
      n_fac      = factor(n)
    )
  
  ggplot(df_plot, aes(x = n_fac, y = mean_val)) +
    geom_half_violin(
      data = df_plot %>% filter(population == pre_label),
      aes(fill = population),
      side = "l", alpha = 0.6, trim = FALSE, color = NA
    ) +
    geom_half_violin(
      data = df_plot %>% filter(population == post_label),
      aes(fill = population),
      side = "r", alpha = 0.6, trim = FALSE, color = NA
    ) +
    geom_boxplot(
      aes(fill = population),
      width = 0.25, outlier.shape = NA,
      alpha = 0.9, linewidth = 0.4,
      position = position_dodge(width = 0)
    ) +
    geom_vline(xintercept = which(levels(df_plot$n_fac) == as.character(best_n)),
               linetype = "dashed", color = "grey30", linewidth = 0.8) +
    annotate("text",
             x     = which(levels(df_plot$n_fac) == as.character(best_n)) + 0.3,
             y     = Inf,
             label = paste0("best_n=", best_n),
             hjust = 0, vjust = 1.5, size = 3.2, color = "grey30") +
    scale_fill_manual(values = spp_cols,
                      labels = c(pre_label  = "PRE",
                                 post_label = "POST")) +
    theme_classic() +
    theme(legend.position = "top") +
    labs(
      title = paste0(SPP, " — ", metric_name, " rarefaction (PRE/POST kissing violins)"),
      subtitle = paste0(
        "Each violin = distribution of replicate means at that n | ",
        "Wide = uncertain | Narrow = stable | best_n = ", best_n),
      x = "n (individuals subsampled)",
      y = paste0("Mean ", metric_name, " per replicate"),
      fill = "Population"
    )
}

p_he_violin  <- build_he_violin_plot(he_reps_all, "He",  best_n_recommended,
                                     pre_label, post_label, spp_cols)
p_uhe_violin <- build_he_violin_plot(he_reps_all, "uHe", best_n_recommended,
                                     pre_label, post_label, spp_cols)

p_he_rar_patch <- (p_he_violin / p_uhe_violin) +
  plot_annotation(
    title = paste0(SPP, ": He/uHe rarefaction — best_n = ", best_n_recommended),
    theme = theme(plot.title = element_text(face = "bold", size = 14))
  )

p_he_rar_patch

ggsave(file.path(OUT_DIR, "plots",
                 paste0(SPP, "_12_He_rarefaction.png")),
       plot = p_he_rar_patch, width = 16, height = 10, dpi = 300)

## ---- He best_x: cumulative mean stability ----
cat(sprintf("\nHe best_x determination at n=%d...\n", best_n_recommended))

max_sub_pre  <- choose(length(pre_ids_he),  best_n_recommended)
max_sub_post <- choose(length(post_ids_he), best_n_recommended)
max_x_he     <- min(500L, max_sub_pre, max_sub_post)

dosage_he    <- gt_to_dosage(geno_mat_he)
cum_he_pre   <- numeric(max_x_he)
cum_he_post  <- numeric(max_x_he)
run_pre      <- 0
run_post     <- 0

seen_x <- new.env(hash = TRUE)
x_subs <- list()
while (length(x_subs) < max_x_he) {
  sp <- sort(sample(pre_ids_he,  best_n_recommended))
  sq <- sort(sample(post_ids_he, best_n_recommended))
  key <- paste(c(sp, sq), collapse = "_")
  if (!exists(key, envir = seen_x)) {
    x_subs[[length(x_subs) + 1]] <- list(pre = sp, post = sq)
    assign(key, TRUE, envir = seen_x)
  }
}
#below is pretty quick
for (i in seq_along(x_subs)) {
  st_pre  <- calc_pop_stats_dosage(dosage_he[x_subs[[i]]$pre,  , drop = FALSE],
                                   rep(pre_label,  best_n_recommended))
  st_post <- calc_pop_stats_dosage(dosage_he[x_subs[[i]]$post, , drop = FALSE],
                                   rep(post_label, best_n_recommended))
  run_pre  <- run_pre  + mean(st_pre[[pre_label]]$He,  na.rm = TRUE)
  run_post <- run_post + mean(st_post[[post_label]]$He, na.rm = TRUE)
  cum_he_pre[i]  <- run_pre  / i
  cum_he_post[i] <- run_post / i
}

bestx_pre  <- detect_bestx(tibble(x = seq_len(max_x_he), cum_mean = cum_he_pre))
bestx_post <- detect_bestx(tibble(x = seq_len(max_x_he), cum_mean = cum_he_post))

cat(sprintf("  PRE  He stabilisation at x = %s\n",
            ifelse(is.na(bestx_pre),  "not detected", bestx_pre)))
cat(sprintf("  POST He stabilisation at x = %s\n",
            ifelse(is.na(bestx_post), "not detected", bestx_post)))

if (!is.null(BEST_X_OVERRIDE)) {
  best_x_recommended <- as.integer(BEST_X_OVERRIDE)
  best_x_source      <- "manual override (BEST_X_OVERRIDE)"
} else {
  xs_det <- c(bestx_pre, bestx_post)
  xs_det <- xs_det[!is.na(xs_det)]
  if (length(xs_det) == 0) {
    best_x_recommended <- max_x_he
    best_x_source      <- "maximum available (no convergence detected)"
    cat("  No stabilisation detected — using maximum. Set BEST_X_OVERRIDE.\n")
  } else {
    best_x_recommended <- min(max(xs_det), max_x_he)
    best_x_source      <- "algorithm"
  }
}
cat(sprintf("He best_x = %d (%s)\n", best_x_recommended, best_x_source))

## best_x plot
cum_x_df <- bind_rows(
  tibble(x = seq_len(max_x_he), cum_mean = cum_he_pre,  pop = pre_label),
  tibble(x = seq_len(max_x_he), cum_mean = cum_he_post, pop = post_label)
)

p_he_bestx <- ggplot(cum_x_df, aes(x = x, y = cum_mean, color = pop)) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = best_x_recommended,
             linetype = "dashed", color = "grey30") +
  annotate("text", x = best_x_recommended + max_x_he * 0.02, y = Inf,
           label = paste0("best_x=", best_x_recommended),
           hjust = 0, vjust = 1.5, size = 3.5, color = "grey30") +
  scale_color_manual(values = spp_cols) +
  theme_classic() +
  labs(
    title    = paste0(SPP, ": Cumulative mean He vs x (at best_n=", best_n_recommended, ")"),
    subtitle = "Look for where both lines stop changing",
    x = "x (number of resampling replicates)",
    y = "Cumulative mean He",
    color = "Population"
  )

p_he_bestx

ggsave(file.path(OUT_DIR, "plots",
                 paste0(SPP, "_13_He_best_x.png")),
       plot = p_he_bestx, width = 10, height = 5, dpi = 300)


##### limited plotting range for best x, MYSE can only go up to 

# x_valid_he <- sum(!is.na(cum_he_pre) & !is.na(cum_he_post))
# cum_he_pre_trim  <- cum_he_pre[1:x_valid_he]
# cum_he_post_trim <- cum_he_post[1:x_valid_he]
# best_x_plot <- min(best_x_recommended, x_valid_he)
# p_he_bestx <- ggplot(cum_x_df, aes(x = x, y = cum_mean, color = pop)) +
#   geom_line(linewidth = 1) +
#   geom_point(size = 2) +  # 👈 strongly recommended for small n
#   geom_vline(xintercept = best_x_plot,
#              linetype = "dashed", color = "grey30") +
#   annotate("text",
#            x = best_x_plot + x_valid_he * 0.02,
#            y = Inf,
#            label = paste0("best_x=", best_x_plot),
#            hjust = 0, vjust = 1.5, size = 3.5, color = "grey30") +
#   scale_x_continuous(
#     limits = c(1, x_valid_he),
#     breaks = seq_len(x_valid_he)
#   ) +
#   scale_color_manual(values = spp_cols) +
#   theme_classic() +
#   labs(
#     title    = paste0(SPP, ": Cumulative mean He vs x (at best_n=", best_n_recommended, ")"),
#     subtitle = "Look for where both lines stop changing",
#     x = "x (number of resampling replicates)",
#     y = "Cumulative mean He",
#     color = "Population"
#   )
# 
# p_he_bestx
# 
# ggsave(file.path(OUT_DIR, "plots",
#                  paste0(SPP, "_13_He_best_x_zoomed.png")),
#        plot = p_he_bestx, width = 10, height = 5, dpi = 300)



## ---- Save He best_n report ----
best_n_report <- tibble(
  species              = SPP,
  n_pre_He             = length(pre_ids_he),
  n_post_He            = length(post_ids_he),
  n_loci_He            = ncol(geno_mat_he),
  best_n               = best_n_recommended,
  best_n_source        = best_n_source,
  best_x               = best_x_recommended,
  best_x_source        = best_x_source,
  plateau_PRE_He       = plateau_pre_he,
  plateau_POST_He      = plateau_post_he,
  bestx_PRE            = bestx_pre,
  bestx_POST           = bestx_post,
  locus_miss_cutoff    = LOCUS_MISS_CUTOFF,
  diff_miss_thresh     = DIFF_MISS_THRESH,
  min_mac              = MIN_MAC
)
write.csv(best_n_report,
          file.path(OUT_DIR, "tables", paste0(SPP, "_best_n_report.csv")),
          row.names = FALSE)



###############################################################################
## FINAL SUMMARY
###############################################################################

cat(sprintf("\n=== COMPLETE SCREENING SUMMARY: %s ===\n", SPP))

cat(sprintf("\nHe path:\n"))
cat(sprintf("  %d individuals x %d loci\n", nrow(geno_mat_he), ncol(geno_mat_he)))
cat(sprintf("  PRE n=%d | POST n=%d\n", length(pre_ids_he), length(post_ids_he)))
cat(sprintf("  best_n = %d (%s)\n", best_n_recommended, best_n_source))
cat(sprintf("  best_x = %d (%s)\n", best_x_recommended, best_x_source))
cat(sprintf("  RDS: %s\n", he_rds_path))

cat(sprintf("\nAR path:\n"))
cat(sprintf("  %d individuals x %d loci\n", nrow(geno_mat_ar), ncol(geno_mat_ar)))
cat(sprintf("  PRE n=%d | POST n=%d\n", length(pre_ids_ar), length(post_ids_ar)))
cat(sprintf("  RDS: %s\n", ar_rds_path))

cat(paste0(
  "\nPaste into genomic_diversity_analysis.R species_info table:\n",
  sprintf("  species      = '%s',\n",    SPP),
  sprintf("  ## He path:  best_n=%d, best_x=%d\n",
          best_n_recommended, best_x_recommended),
))

cat(paste0(
  "\nPlot guide:\n",
  "  01_He_ind_miss_pass1.png         He individual missingness (visualise)\n",
  "  02_He_locus_miss_pass1.png       He locus missingness (visualise)\n",
  "  03_He_mac_filter.png             He after MAC filter\n",
  "  04_AR_ind_miss_pass1.png         AR individual missingness (visualise)\n",
  "  05_AR_locus_miss_pass1.png       AR locus missingness (visualise)\n",
  "  06_He_depth_disparity.png        He PRE vs POST sequencing depth\n",
  "  07_AR_depth_disparity.png        AR PRE vs POST sequencing depth\n",
  "  08_He_diff_missingness.png       He Screen B differential missingness\n",
  "  09_AR_diff_missingness.png       AR Screen B differential missingness\n",
  "  10_He_ind_recheck.png            He Screen C individual recheck\n",
  "  11_AR_ind_recheck.png            AR Screen C individual recheck\n",
  "  12_He_rarefaction.png            He/uHe kissing violin rarefaction curves\n",
  "  13_He_best_x.png                 He cumulative mean vs x\n",
  "  14_AR_locus_distribution.png     *** CHECK FIRST *** per-locus AR distribution\n",
  "                                   full dataset, diagnoses over-filtering\n"
))





