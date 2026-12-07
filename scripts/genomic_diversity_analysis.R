## ==============================================================================
## Script: genomic_diversity_analysis.R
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
## 
## Usage:
##   Run after vcf_screener.R generating the population-level VCF files and corresponding
##   sample metadata. Update the input and output paths in the configuration
##   section before execution.
##
## Outputs:
##   plotting_inputs.rds which can be fed into plotting_script.R
##  
##   Phase 1: Observed PRE/POST diversity comparisons and replicate-level
##            estimates for heterozygosity-based metrics and allelic richness.
##
##   Phase 2: Null distributions and statistical inference for temporal
##            changes in genomic diversity.
##
##   Additional outputs: Annualized rates of change, summary CSV tables,
##                       intermediate RDS files, and a consolidated plotting
##                       input bundle (plot_inputs.rds).
##
##   All outputs are written to the directory specified by `out_root`.
## ==============================================================================






###############################################################################
## PHASE 0 — CONFIGURATION
###############################################################################
{
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(gghalves)
  library(patchwork)
  library(purrr)
  library(tidyr)
  library(readxl)
  library(hierfstat)
  library(adegenet)
  library(transport)
  library(parallel)
  
  set.seed(123)
  
  ## ---- SNP strategy ----
  snp_strategy <- "singleSNP"   # "singleSNP" | "allSNPs" (decided earlier in Stacks and filtering)
  
  ## ---- Parallelization ----
  ## Mac: set to number of physical cores (e.g. 4)
  ## Linux 56-core machine: set to 48 (leave headroom)
  ## AR functions use mclapply; falls back to lapply on Windows automatically.
  n_cores <- 4L
  
  ## ---- Directories ----
  screener_base <- "PATH/TO/YOUR/VCF/SCREENER/OUTPUT/DIRECTORY"
  popmap_base   <- "PATH/TO/YOUR/DIRECTORY/WITH/EACH/SPECIES/POPMAP" #popmaps in dartR format
  out_root <- "PATH/TO/OUTPUT/DIRECTORY"
  year_file <- "PATH/TO/METADATA/EXCEL/SHEET/reduced_all_species_by_year.xlsx" # columns are: Species, ID, Year
  
  ## ---- WNS arrival year ----
  WNS_YEAR <- 2013L
  
  ## ---- Species table ----
  ## Manually enter the best n values determined from the vcf screener script and the number of replicates to run (x) for each species. 
  species_info <- tibble::tribble(
    ~species, ~he_best_n, ~he_best_x, ~ar_best_n, ~ar_best_x,
    "EPFU",        11,        100,         14,        100,
    "LABO",        15,        100,         26,        100,
    "LACI",        13,        100,         24,        100,
    "MYLU",         9,        100,         10,         66,
    "MYSE",         6,         28,          6,          7
  )
  
  
  ## ---- Permutation settings ----
  reps_null <- 1000L
  n_pairs   <- 1000L
  
  ## ---- Colour palette ----
  my_colors <- c(
    EPFU_PRE  = "#FF6F61", EPFU_POST  = "#B0413E",
    LABO_PRE  = "#FFA500", LABO_POST  = "#CC8400",
    LACI_PRE  = "#8FBC8F", LACI_POST  = "#5C7A5B",
    MYLU_PRE  = "#4682B4", MYLU_POST  = "#2F4F6F",
    MYSE_PRE  = "#9370DB", MYSE_POST  = "#644F8D"
  )
  
  ## ---- Metrics ----
  he_metrics   <- c("Ho", "He", "uHe", "pi", "Fis_pi", "Fis_uHe")
  plot_metrics <- c("Ho", "He", "uHe", "pi", "Fis_pi")
  
  ## ---- Sampling strategies ----
  sampling_strategies <- tibble::tribble(
    ~strategy,       ~replace,
    "best_n",         FALSE,
    "n_5",            FALSE,
    "max_equal",      FALSE,
    "all_available",  FALSE
  )
  
  ## Strategies included in Phase 2 null inference
  ## max_equal excluded: asymmetric resampling (constrained pop drawn once)
  ## makes null comparison structurally unfair
  phase2_inference_strategies <- c("best_n", "n_5", "all_available")
  
  ## ---- Output directories ----
  dirs_to_create <- c(
    "",
    "tables",
    "tables/ar_phase1",
    "tables/ar_phase2",
    "tables/summary",
    "tables/summary/phase1",
    "tables/summary/phase2",
    file.path("tables/summary/phase1", sampling_strategies$strategy),
    "plots",
    "plots/isolated_violins",
    "plots/metric_violins/unscaled",
    "plots/metric_violins/scaled",
    "plots/species_violins",
    "plots/violin_patch",
    "plots/histograms",
    "plots/indiv_metric_box",
    "plots/best_n_patch",
    "plots/species_metric_patch",
    "plots/year_change",
    file.path("plots/isolated_violins", species_info$species),
    file.path("plots/species_violins",  sampling_strategies$strategy)
  )
  for (d in dirs_to_create)
    dir.create(file.path(out_root, d), recursive = TRUE, showWarnings = FALSE)
  
  
  
  
  ###############################################################################
  ## PHASE 0 — HELPER FUNCTIONS
  ###############################################################################
  
  ## ---- char_to_dosage ----
  ## Converts character genotype matrix ("0/0","0/1","1/1") to integer dosage.
  ## Called once per species at load time for the He matrix.
  char_to_dosage <- function(gt_matrix) {
    matrix(
      dplyr::case_when(
        as.vector(gt_matrix) == "0/0"               ~ 0L,
        as.vector(gt_matrix) %in% c("0/1", "1/0")   ~ 1L,
        as.vector(gt_matrix) == "1/1"               ~ 2L,
        TRUE                                         ~ NA_integer_
      ),
      nrow     = nrow(gt_matrix),
      ncol     = ncol(gt_matrix),
      dimnames = dimnames(gt_matrix)
    )
  }
  
  ## ---- build_hf_df ----
  ## Pre-converts AR character matrix to hierfstat format using the adegenet
  ## round-trip (proven correct in screener v8). Call ONCE per species outside
  ## any loop. Verifies rowname preservation after conversion.
  build_hf_df <- function(gt_matrix, pop_vector) {
    stopifnot(is.character(gt_matrix),
              length(pop_vector) == nrow(gt_matrix))
    
    recode_geno <- function(x) {
      x[x == "0/0"] <- "1/1"
      x[x == "0/1"] <- "1/2"
      x[x == "1/0"] <- "1/2"
      x[x == "1/1"] <- "2/2"
      x
    }
    gt_fixed <- as.data.frame(apply(gt_matrix, 2, recode_geno),
                              stringsAsFactors = FALSE)
    gi <- adegenet::df2genind(X = gt_fixed, sep = "/", pop = pop_vector,
                              ploidy = 2L, NA.char = "NA", type = "codom")
    hf <- hierfstat::genind2hierfstat(gi)
    
    if (nrow(hf) != nrow(gt_matrix))
      stop("build_hf_df: row count changed during conversion")
    rownames(hf) <- rownames(gt_matrix)
    if (!all(rownames(gt_matrix) %in% rownames(hf)))
      stop("build_hf_df: some individual IDs lost during conversion")
    if (length(unique(as.character(hf[, 1]))) != length(unique(pop_vector)))
      warning("build_hf_df: population level count changed during conversion")
    
    message("build_hf_df: ", nrow(hf), " individuals x ", ncol(hf) - 1L,
            " loci | populations: ",
            paste(sort(unique(as.character(hf[, 1]))), collapse = ", "))
    hf
  }
  
  ## ---- generate_subset_pool ----
  ## Generates up to pool_size unique subsets of size n from ind_ids.
  generate_subset_pool <- function(ind_ids, n, pool_size = 1000L) {
    max_combos <- choose(length(ind_ids), n)
    if (pool_size > max_combos) pool_size <- max_combos
    if (max_combos <= pool_size) return(combn(ind_ids, n, simplify = FALSE))
    pool <- list()
    seen <- new.env(hash = TRUE)
    while (length(pool) < pool_size) {
      s   <- sort(sample(ind_ids, n))
      key <- paste(s, collapse = "_")
      if (!exists(key, envir = seen)) {
        pool[[length(pool) + 1L]] <- s
        assign(key, TRUE, envir = seen)
      }
    }
    pool
  }
  
  ## ---- ar_one_rep ----
  ## Computes AR for one paired PRE/POST subset.
  ## Accepts hf_df: pre-built hierfstat data frame from build_hf_df().
  ## Returns per-replicate: mean AR, SD AR, delta mean, delta SD, EMD.
  ## EMD measures distributional shape change across loci beyond the mean.
  ar_one_rep <- function(rep_idx, pre_ids, post_ids, hf_df,
                         pre_label, post_label) {
    sub_hf <- hf_df[c(pre_ids, post_ids), , drop = FALSE]
    
    ## Rebuild pop column with explicit sorted factor levels so
    ## allelic.richness output columns align with pre_ci / post_ci extraction
    sub_hf[, 1] <- factor(
      c(rep(pre_label, length(pre_ids)), rep(post_label, length(post_ids))),
      levels = sort(c(pre_label, post_label))
    )
    
    locus_cols <- seq(2L, ncol(sub_hf))
    
    ## Drop loci all-NA in either group using named row access
    keep <- colSums(!is.na(sub_hf[pre_ids,  locus_cols, drop = FALSE])) > 0L &
      colSums(!is.na(sub_hf[post_ids, locus_cols, drop = FALSE])) > 0L
    sub_hf <- sub_hf[, c(TRUE, keep), drop = FALSE]
    if (ncol(sub_hf) < 3L) return(NULL)
    
    ar_r <- tryCatch(suppressWarnings(hierfstat::allelic.richness(sub_hf)),
                     error = function(e) NULL)
    if (is.null(ar_r)) return(NULL)
    
    pop_levels <- sort(unique(c(pre_label, post_label)))
    pre_ci  <- which(pop_levels == pre_label)
    post_ci <- which(pop_levels == post_label)
    if (pre_ci > ncol(ar_r$Ar) || post_ci > ncol(ar_r$Ar)) return(NULL)
    
    pre_ar_vec  <- ar_r$Ar[, pre_ci];  pre_ar_vec  <- pre_ar_vec[is.finite(pre_ar_vec)]
    post_ar_vec <- ar_r$Ar[, post_ci]; post_ar_vec <- post_ar_vec[is.finite(post_ar_vec)]
    if (length(pre_ar_vec) < 2L || length(post_ar_vec) < 2L) return(NULL)
    
    emd_val <- tryCatch(transport::wasserstein1d(pre_ar_vec, post_ar_vec, p = 1L),
                        error = function(e) NA_real_)
    
    tibble::tibble(
      replicate     = rep_idx,
      mean_AR_PRE   = mean(pre_ar_vec),
      mean_AR_POST  = mean(post_ar_vec),
      delta_mean_AR = mean(post_ar_vec) - mean(pre_ar_vec),
      sd_AR_PRE     = sd(pre_ar_vec),
      sd_AR_POST    = sd(post_ar_vec),
      n_loci_AR_PRE = length(pre_ar_vec),   # ADDED AFTER
      n_loci_AR_POST = length(post_ar_vec),  # ADDED AFTER
      delta_sd_AR   = sd(post_ar_vec) - sd(pre_ar_vec),
      EMD_AR        = emd_val
    )
  }
  
  ## ---- build_ar_observed_table ----
  ## Summarises obs_pre / obs_post long-format mean AR into Phase 1 summary table.
  build_ar_observed_table <- function(obs_pre, obs_post) {
    obs_long <- dplyr::bind_rows(obs_pre, obs_post) %>%
      dplyr::mutate(pop = dplyr::case_when(
        grepl("_PRE$",  population) ~ "PRE",
        grepl("_POST$", population) ~ "POST",
        TRUE                        ~ population
      ))
    obs_long %>%
      dplyr::group_by(metric, pop) %>%
      dplyr::summarise(
        mean_est   = mean(mean,   na.rm = TRUE),
        median_est = median(mean, na.rm = TRUE),
        sd_est     = if (dplyr::n() > 1L) sd(mean, na.rm = TRUE) else NA_real_,
        SE_est     = if (dplyr::n() > 1L) sd(mean, na.rm = TRUE) / sqrt(dplyr::n()) else NA_real_,
        x          = dplyr::n(),
        .groups    = "drop"
      ) %>%
      tidyr::pivot_wider(
        names_from  = pop,
        values_from = c(mean_est, median_est, sd_est, SE_est, x),
        names_sep   = "_"
      ) %>%
      dplyr::rename(
        mean_PRE    = mean_est_PRE,   mean_POST    = mean_est_POST,
        median_PRE  = median_est_PRE, median_POST  = median_est_POST,
        sd_PRE      = sd_est_PRE,     sd_POST      = sd_est_POST,
        SE_PRE      = SE_est_PRE,     SE_POST      = SE_est_POST,
        x_PRE       = x_PRE,          x_POST       = x_POST
      ) %>%
      dplyr::mutate(
        mean_delta   = mean_POST - mean_PRE,
        median_delta = median_POST - median_PRE,
        sd_pooled    = sqrt((sd_PRE^2 + sd_POST^2) / 2),
        SMD          = mean_delta / sd_pooled
      )
  }
  
  ## ---- run_ar_phase1_one ----
  ## Runs AR Phase 1 for ONE species x ONE strategy.
  ## max_equal: samples constrained population once, larger population x times.
  ## all_available: single call on all individuals, no resampling.
  ## Saves result as RDS immediately after completion.
  run_ar_phase1_one <- function(spp,
                                strategy,
                                hf_df,
                                n_reps_test = NULL,
                                save_dir    = file.path(out_root, "tables", "ar_phase1"),
                                cores       = n_cores) {
    valid_strategies <- c("best_n", "n_5", "max_equal", "all_available")
    if (!strategy %in% valid_strategies)
      stop("strategy must be one of: ", paste(valid_strategies, collapse = ", "))
    if (!spp %in% names(species_data))
      stop("spp not found in species_data: ", spp)
    
    t_start    <- Sys.time()
    si         <- species_info %>% dplyr::filter(species == spp)
    pre_label  <- paste0(spp, "_PRE")
    post_label <- paste0(spp, "_POST")
    ar_popmap  <- species_data[[spp]]$ar_popmap
    pre_ids    <- ar_popmap$id[ar_popmap$pop == pre_label]
    post_ids   <- ar_popmap$id[ar_popmap$pop == post_label]
    
    n_pre  <- switch(strategy,
                     best_n        = si$ar_best_n,
                     n_5           = 5L,
                     max_equal     = min(length(pre_ids), length(post_ids)),
                     all_available = length(pre_ids)
    )
    n_post <- switch(strategy,
                     best_n        = si$ar_best_n,
                     n_5           = 5L,
                     max_equal     = min(length(pre_ids), length(post_ids)),
                     all_available = length(post_ids)
    )
    
    x_requested <- if (!is.null(n_reps_test)) as.integer(n_reps_test) else
      if (strategy == "all_available") 1L else si$ar_best_x
    
    message("\n=== AR Phase 1: ", spp, " | strategy: ", strategy, " ===")
    message("  n_pre=", n_pre, "  n_post=", n_post, "  x_requested=", x_requested,
            if (!is.null(n_reps_test)) "  [TEST MODE]" else "  [PRODUCTION]")
    
    if (strategy == "all_available") {
      res <- ar_one_rep(1L, pre_ids, post_ids, hf_df, pre_label, post_label)
      if (is.null(res)) { message("  WARNING: ar_one_rep returned NULL"); return(NULL) }
      obs_pre  <- tibble::tibble(replicate=1L, mean=res$mean_AR_PRE,  metric="AR",
                                 population=pre_label,  n=n_pre,  strategy=strategy,
                                 snp_strategy=snp_strategy)
      obs_post <- tibble::tibble(replicate=1L, mean=res$mean_AR_POST, metric="AR",
                                 population=post_label, n=n_post, strategy=strategy,
                                 snp_strategy=snp_strategy)
      rep_metrics <- res %>% dplyr::mutate(strategy=strategy, snp_strategy=snp_strategy)
      x_actual <- 1L
      
    } else if (strategy == "max_equal") {
      ## max_equal: identify which population is constrained (smaller pool at n)
      ## Sample constrained population once (exhausts its unique subsets at n=N)
      ## Sample larger population x times independently
      ## Pair each larger draw with the single constrained draw
      pre_pool  <- generate_subset_pool(pre_ids,  n_pre,  pool_size = x_requested)
      post_pool <- generate_subset_pool(post_ids, n_post, pool_size = x_requested)
      
      x_pre  <- length(pre_pool)
      x_post <- length(post_pool)
      ## x_actual is the larger of the two (not min — this is intentional for max_equal)
      x_actual <- min(max(x_pre, x_post), x_requested)
      
      ## Replicate the exhausted pool to match x_actual length
      sel_pre  <- if (x_pre  < x_actual) rep(pre_pool,  length.out = x_actual) else
        sample(pre_pool,  x_actual)
      sel_post <- if (x_post < x_actual) rep(post_pool, length.out = x_actual) else
        sample(post_pool, x_actual)
      
      constrained_side <- if (x_pre < x_post) "PRE" else if (x_post < x_pre) "POST" else "neither"
      message("  max_equal: constrained side = ", constrained_side,
              " | x_actual = ", x_actual)
      
      mcfun <- if (.Platform$OS.type == "windows") lapply else
        function(X, FUN, ...) parallel::mclapply(X, FUN, ..., mc.cores = cores)
      message("  Running ", x_actual, " replicates...")
      raw_results <- mcfun(seq_len(x_actual), function(i)
        ar_one_rep(i, sel_pre[[i]], sel_post[[i]], hf_df, pre_label, post_label))
      rep_df <- dplyr::bind_rows(Filter(Negate(is.null), raw_results))
      if (nrow(rep_df) == 0L) { message("  WARNING: all replicates NULL"); return(NULL) }
      n_failed <- x_actual - nrow(rep_df)
      if (n_failed > 0L) message("  NOTE: ", n_failed, " replicate(s) returned NULL")
      
      obs_pre  <- rep_df %>% dplyr::select(replicate, mean=mean_AR_PRE) %>%
        dplyr::mutate(metric="AR", population=pre_label,  n=n_pre,
                      strategy=strategy, snp_strategy=snp_strategy)
      obs_post <- rep_df %>% dplyr::select(replicate, mean=mean_AR_POST) %>%
        dplyr::mutate(metric="AR", population=post_label, n=n_post,
                      strategy=strategy, snp_strategy=snp_strategy)
      rep_metrics <- rep_df %>%
        dplyr::mutate(strategy=strategy, snp_strategy=snp_strategy,
                      constrained_side=constrained_side)
      
    } else {
      ## best_n and n_5: symmetric resampling
      pre_pool  <- generate_subset_pool(pre_ids,  n_pre,  pool_size = x_requested)
      post_pool <- generate_subset_pool(post_ids, n_post, pool_size = x_requested)
      x_actual  <- min(length(pre_pool), length(post_pool), x_requested)
      if (x_actual < x_requested)
        message("  NOTE: pool exhausted — using x_actual=", x_actual)
      sel_pre  <- sample(pre_pool,  x_actual)
      sel_post <- sample(post_pool, x_actual)
      
      mcfun <- if (.Platform$OS.type == "windows") lapply else
        function(X, FUN, ...) parallel::mclapply(X, FUN, ..., mc.cores = cores)
      message("  Running ", x_actual, " replicates on ", cores, " core(s)...")
      raw_results <- mcfun(seq_len(x_actual), function(i)
        ar_one_rep(i, sel_pre[[i]], sel_post[[i]], hf_df, pre_label, post_label))
      rep_df <- dplyr::bind_rows(Filter(Negate(is.null), raw_results))
      if (nrow(rep_df) == 0L) { message("  WARNING: all replicates NULL"); return(NULL) }
      n_failed <- x_actual - nrow(rep_df)
      if (n_failed > 0L) message("  NOTE: ", n_failed, " replicate(s) returned NULL")
      
      obs_pre  <- rep_df %>% dplyr::select(replicate, mean=mean_AR_PRE) %>%
        dplyr::mutate(metric="AR", population=pre_label,  n=n_pre,
                      strategy=strategy, snp_strategy=snp_strategy)
      obs_post <- rep_df %>% dplyr::select(replicate, mean=mean_AR_POST) %>%
        dplyr::mutate(metric="AR", population=post_label, n=n_post,
                      strategy=strategy, snp_strategy=snp_strategy)
      rep_metrics <- rep_df %>%
        dplyr::mutate(strategy=strategy, snp_strategy=snp_strategy)
    }
    
    ar_table <- build_ar_observed_table(obs_pre, obs_post) %>%
      dplyr::mutate(species=spp, strategy=strategy, n_pre=n_pre, n_post=n_post,
                    x_resamples=x_actual, snp_set=snp_strategy)
    
    t_end   <- Sys.time()
    runtime <- as.numeric(difftime(t_end, t_start, units = "secs"))
    run_info <- tibble::tibble(species=spp, strategy=strategy,
                               snp_strategy=snp_strategy, n_pre=n_pre, n_post=n_post,
                               x_actual=x_actual, test_mode=!is.null(n_reps_test),
                               runtime_seconds=round(runtime, 1))
    message("  Done in ", round(runtime,1), "s | ", nrow(rep_metrics),
            " valid reps | mean delta AR: ", round(ar_table$mean_delta, 5))
    
    out <- list(ar_table=ar_table, obs_pre=obs_pre, obs_post=obs_post,
                rep_metrics=rep_metrics, run_info=run_info)
    dir.create(save_dir, recursive=TRUE, showWarnings=FALSE)
    rds_path <- file.path(save_dir, paste0(spp, "_", strategy, "_ar_phase1",
                                           if (!is.null(n_reps_test)) "_TEST" else "", ".rds"))
    saveRDS(out, rds_path)
    message("  Saved: ", rds_path)
    out
  }
  
  ## ---- He helper functions ----
  
  ## This function contains the equations summary statistics. 
  ## Note that  it is calculating Fis both based on pi and based on uHe, both of these are per-locus Fis values, and often not an ideal measure of inbreeding coefficient.  
  ## The ratio-of-means Fis is preffered and is calculated in a separate function below, which averages Ho, pi, and uHe across loci first, then takes the ratio once. 
  calc_pop_stats <- function(dosage_mat, pop_vector) {
    results <- list()
    for (pop in unique(pop_vector)) {
      idx    <- which(pop_vector == pop)
      submat <- dosage_mat[idx, , drop = FALSE]
      n_obs  <- colSums(!is.na(submat))
      Ho     <- colMeans(submat == 1L, na.rm = TRUE)
      tot    <- 2L * n_obs
      p      <- colSums((submat == 0L) * 2L + (submat == 1L), na.rm = TRUE)
      q      <- colSums((submat == 2L) * 2L + (submat == 1L), na.rm = TRUE)
      pi_val <- 1 - ((p*(p-1)/2 + q*(q-1)/2) / (tot*(tot-1)/2))
      He_val <- 1 - (p/tot)^2 - (q/tot)^2
      N      <- tot / 2
      uHe    <- He_val * (2*N) / (2*N - 1)
      Fis_pi  <- (pi_val - Ho) / pi_val; Fis_pi[pi_val == 0] <- NA
      Fis_uHe <- 1 - (Ho / uHe)
      results[[pop]] <- data.frame(locus=colnames(dosage_mat), Ho, pi=pi_val,
                                   He=He_val, uHe, Fis_pi, Fis_uHe)
    }
    results
  }
  
  ## Ratio-of-means Fis: average Ho/pi/uHe across loci first, then take the
  ## ratio once. Avoids Jensen's-inequality bias from averaging per-locus
  ## Fis ratios, which is worse the smaller/more-unbalanced n_pre vs n_post is.
  calc_fis_ratio_of_means <- function(Ho_mean, pi_mean, uHe_mean) {
    Fis_pi  <- (pi_mean - Ho_mean) / pi_mean
    Fis_pi[pi_mean == 0]   <- NA
    Fis_uHe <- 1 - (Ho_mean / uHe_mean)
    Fis_uHe[uHe_mean == 0] <- NA
    list(Fis_pi = Fis_pi, Fis_uHe = Fis_uHe)
  }
  
  
  summarize_pop <- function(df) {
    metrics <- c("Ho", "pi", "He", "uHe", "Fis_pi", "Fis_uHe")
    dplyr::bind_rows(lapply(metrics, function(m)
      tibble::tibble(metric=m, mean=mean(df[[m]], na.rm=TRUE))))
  }
  
  get_observed_distributions <- function(dosage_mat, ind_ids, n, x, pop_label) {
    pool <- generate_subset_pool(ind_ids, n, pool_size = x)
    if (length(pool) < x) x <- length(pool)
    selected <- sample(pool, x)
    out <- vector("list", x)
    for (i in seq_len(x)) {
      ids  <- selected[[i]]
      stat <- calc_pop_stats(dosage_mat[ids, , drop=FALSE], rep(pop_label, length(ids)))
      out[[i]] <- summarize_pop(stat[[1]]) %>%
        dplyr::mutate(replicate=i, population=pop_label, n=n)
    }
    dplyr::bind_rows(out)
  }
  
  get_all_available_obs <- function(dosage_mat, pre_ids, post_ids,
                                    pre_label, post_label) {
    pre_s  <- calc_pop_stats(dosage_mat[pre_ids,  , drop=FALSE],
                             rep(pre_label,  length(pre_ids)))[[1]]
    post_s <- calc_pop_stats(dosage_mat[post_ids, , drop=FALSE],
                             rep(post_label, length(post_ids)))[[1]]
    list(
      obs_pre  = summarize_pop(pre_s)  %>%
        dplyr::mutate(replicate=1L, population=pre_label,  n=length(pre_ids)),
      obs_post = summarize_pop(post_s) %>%
        dplyr::mutate(replicate=1L, population=post_label, n=length(post_ids))
    )
  }
  
  get_observed_deltas_many_to_many <- function(obs_pre, obs_post, n_pairs=1000L) {
    metrics <- intersect(unique(obs_pre$metric), unique(obs_post$metric))
    out <- vector("list", n_pairs)
    for (i in seq_len(n_pairs)) {
      pre_i  <- obs_pre  %>% dplyr::filter(metric %in% metrics) %>%
        dplyr::group_by(metric) %>% dplyr::slice_sample(n=1) %>% dplyr::ungroup()
      post_i <- obs_post %>% dplyr::filter(metric %in% metrics) %>%
        dplyr::group_by(metric) %>% dplyr::slice_sample(n=1) %>% dplyr::ungroup()
      out[[i]] <- dplyr::left_join(post_i, pre_i, by="metric",
                                   suffix=c("_post","_pre")) %>%
        dplyr::mutate(replicate=i, delta_mean=mean_post-mean_pre) %>%
        dplyr::select(replicate, metric, delta_mean)
    }
    dplyr::bind_rows(out)
  }
  
  ## Null generator for best_n / n_5. Produces 8 metrics per rep:
  ## the 6 original (Ho, pi, He, uHe, Fis_pi, Fis_uHe — Fis via the OLD
  ## average-of-ratios formula, kept for audit) plus 2 corrected
  ## (Fis_pi_ratiomeans, Fis_uHe_ratiomeans).
  get_null_deltas_he <- function(dosage_mat, all_ids, n, reps_null = 1000L) {
    delta_list   <- vector("list", reps_null)
    summary_list <- vector("list", reps_null)
    
    for (i in seq_len(reps_null)) {
      perm     <- sample(all_ids)
      pre_ids  <- perm[seq_len(n)]
      post_ids <- perm[(n + 1L):(2L * n)]
      
      pre_s  <- calc_pop_stats(dosage_mat[pre_ids,  , drop = FALSE], rep("PRE",  n))[[1]]
      post_s <- calc_pop_stats(dosage_mat[post_ids, , drop = FALSE], rep("POST", n))[[1]]
      
      Ho_pre  <- mean(pre_s$Ho,  na.rm = TRUE)
      Ho_post <- mean(post_s$Ho, na.rm = TRUE)
      
      pi_pre  <- mean(pre_s$pi,  na.rm = TRUE)
      pi_post <- mean(post_s$pi, na.rm = TRUE)
      
      He_pre  <- mean(pre_s$He,  na.rm = TRUE)
      He_post <- mean(post_s$He, na.rm = TRUE)
      
      uHe_pre  <- mean(pre_s$uHe,  na.rm = TRUE)
      uHe_post <- mean(post_s$uHe, na.rm = TRUE)
      
      Fis_pi_pre  <- mean(pre_s$Fis_pi,  na.rm = TRUE)
      Fis_pi_post <- mean(post_s$Fis_pi, na.rm = TRUE)
      
      Fis_uHe_pre  <- mean(pre_s$Fis_uHe,  na.rm = TRUE)
      Fis_uHe_post <- mean(post_s$Fis_uHe, na.rm = TRUE)
      
      fis_pre  <- calc_fis_ratio_of_means(Ho_pre,  pi_pre,  uHe_pre)
      fis_post <- calc_fis_ratio_of_means(Ho_post, pi_post, uHe_post)
      
      delta_list[[i]] <- tibble::tibble(
        replicate = i,
        metric = c(
          "Ho", "pi", "He", "uHe",
          "Fis_pi", "Fis_uHe",
          "Fis_pi_ratiomeans", "Fis_uHe_ratiomeans"
        ),
        delta_mean = c(
          Ho_post  - Ho_pre,
          pi_post  - pi_pre,
          He_post  - He_pre,
          uHe_post - uHe_pre,
          Fis_pi_post  - Fis_pi_pre,
          Fis_uHe_post - Fis_uHe_pre,
          fis_post$Fis_pi  - fis_pre$Fis_pi,
          fis_post$Fis_uHe - fis_pre$Fis_uHe
        )
      )
      
      summary_list[[i]] <- tibble::tibble(
        replicate = i,
        metric = c(
          "Ho", "pi", "He", "uHe",
          "Fis_pi", "Fis_uHe",
          "Fis_pi_ratiomeans", "Fis_uHe_ratiomeans"
        ),
        pre_mean = c(
          Ho_pre,
          pi_pre,
          He_pre,
          uHe_pre,
          Fis_pi_pre,
          Fis_uHe_pre,
          fis_pre$Fis_pi,
          fis_pre$Fis_uHe
        ),
        post_mean = c(
          Ho_post,
          pi_post,
          He_post,
          uHe_post,
          Fis_pi_post,
          Fis_uHe_post,
          fis_post$Fis_pi,
          fis_post$Fis_uHe
        ),
        delta_mean = c(
          Ho_post  - Ho_pre,
          pi_post  - pi_pre,
          He_post  - He_pre,
          uHe_post - uHe_pre,
          Fis_pi_post  - Fis_pi_pre,
          Fis_uHe_post - Fis_uHe_pre,
          fis_post$Fis_pi  - fis_pre$Fis_pi,
          fis_post$Fis_uHe - fis_pre$Fis_uHe
        )
      )
    }
    
    list(
      null_delta   = dplyr::bind_rows(delta_list),
      null_summary = dplyr::bind_rows(summary_list)
    )
  }
  
  
  
  ## Null generator for best_n / n_5 for AR (fixed n strategies)
  get_null_deltas_ar <- function(hf_df, all_ids, n, reps_null=1000L,
                                 pre_label, post_label, cores=n_cores) {
    mcfun <- if (.Platform$OS.type == "windows") lapply else
      function(X, FUN, ...) parallel::mclapply(X, FUN, ..., mc.cores=cores)
    results <- mcfun(seq_len(reps_null), function(i) {
      perm     <- sample(all_ids)
      pre_ids  <- perm[seq_len(n)]
      post_ids <- perm[(n+1L):(2L*n)]
      res <- ar_one_rep(i, pre_ids, post_ids, hf_df, pre_label, post_label)
      if (is.null(res)) return(NULL)
      tibble::tibble(replicate=i, metric="AR",
                     delta_mean=res$delta_mean_AR, delta_EMD=res$EMD_AR)
    })
    out <- dplyr::bind_rows(Filter(Negate(is.null), results))
    n_failed <- reps_null - nrow(out)
    if (n_failed > 0L)
      message("  get_null_deltas_ar: ", n_failed, " of ", reps_null, " reps returned NULL")
    out
  }
  
  
  
  
  
  ## Null generator for all_available for AR 
  ## Each permutation assigns exactly n_pre individuals to pseudo-PRE
  ## and exactly n_post individuals to pseudo-POST.
  ## All pooled individuals are assigned once per permutation.
  
  get_null_deltas_ar_all_available <- function(
    hf_df,
    all_ids,
    n_pre,
    n_post,
    reps_null = 1000L,
    pre_label,
    post_label,
    cores = n_cores
  ) {
    
    ## ---- Input validation ----
    
    if (length(all_ids) != n_pre + n_post) {
      stop(
        "The pooled ID count does not equal n_pre + n_post. ",
        "Check the input population map."
      )
    }
    
    if (anyDuplicated(all_ids)) {
      stop("Duplicate individual IDs in all_ids.")
    }
    
    if (!all(all_ids %in% rownames(hf_df))) {
      stop("Some pooled individual IDs are absent from hf_df.")
    }
    
    if (n_pre < 2L || n_post < 2L) {
      stop("Both PRE and POST groups must contain at least two individuals.")
    }
    
    if (reps_null < 1L) {
      stop("reps_null must be at least 1.")
    }
    
    ## ---- Generate permutations before parallel processing ----
    
    permutations <- replicate(
      reps_null,
      sample.int(length(all_ids)),
      simplify = FALSE
    )
    
    ## ---- Run AR replicates ----
    
    run_one <- function(i) {
      
      perm <- permutations[[i]]
      
      pre_idx <- perm[seq_len(n_pre)]
      
      post_idx <- perm[
        seq.int(n_pre + 1L, n_pre + n_post)
      ]
      
      pre_ids  <- all_ids[pre_idx]
      post_ids <- all_ids[post_idx]
      
      ## Defensive check: groups must be disjoint and have exact sizes.
      stopifnot(
        length(pre_ids) == n_pre,
        length(post_ids) == n_post,
        length(intersect(pre_ids, post_ids)) == 0L,
        setequal(c(pre_ids, post_ids), all_ids)
      )
      
      res <- ar_one_rep(
        rep_idx = i,
        pre_ids = pre_ids,
        post_ids = post_ids,
        hf_df = hf_df,
        pre_label = pre_label,
        post_label = post_label
      )
      
      if (is.null(res)) {
        return(NULL)
      }
      
      tibble::tibble(
        replicate = i,
        metric = "AR",
        delta_mean = res$delta_mean_AR,
        delta_EMD = res$EMD_AR
      )
    }
    
    ## ---- Parallel execution ----
    
    if (.Platform$OS.type == "windows" || cores <= 1L) {
      
      results <- lapply(
        seq_len(reps_null),
        run_one
      )
      
    } else {
      
      results <- parallel::mclapply(
        seq_len(reps_null),
        run_one,
        mc.cores = cores,
        mc.set.seed = FALSE
      )
      
    }
    
    ## ---- Combine results ----
    
    out <- dplyr::bind_rows(
      Filter(Negate(is.null), results)
    )
    
    n_failed <- reps_null - nrow(out)
    
    if (n_failed > 0L) {
      message(
        "  get_null_deltas_ar_all_available: ",
        n_failed, " of ", reps_null, " reps returned NULL"
      )
    }
    
    out
  }
  
  
  ## ---- Inference table builders ----
  
  build_observed_table <- function(obs_pre, obs_post) {
    obs_long <- dplyr::bind_rows(obs_pre, obs_post) %>%
      dplyr::mutate(pop = dplyr::case_when(
        grepl("_PRE$",  population) ~ "PRE",
        grepl("_POST$", population) ~ "POST",
        TRUE ~ population
      ))
    
    base_tbl <- obs_long %>%
      dplyr::group_by(metric, pop) %>%
      dplyr::summarise(
        mean_est   = mean(mean,   na.rm = TRUE),
        median_est = median(mean, na.rm = TRUE),
        sd_est     = if (dplyr::n() > 1L) sd(mean, na.rm = TRUE) else NA_real_,
        SE_est     = if (dplyr::n() > 1L) sd(mean, na.rm = TRUE) / sqrt(dplyr::n()) else NA_real_,
        x          = dplyr::n(),
        n_val      = dplyr::first(n),
        .groups    = "drop"
      ) %>%
      tidyr::pivot_wider(names_from = pop,
                         values_from = c(mean_est, median_est, sd_est, SE_est, x, n_val),
                         names_sep = "_") %>%
      dplyr::rename(mean_PRE = mean_est_PRE,     mean_POST = mean_est_POST,
                    median_PRE = median_est_PRE, median_POST = median_est_POST,
                    sd_PRE = sd_est_PRE,         sd_POST = sd_est_POST,
                    SE_PRE = SE_est_PRE,         SE_POST = SE_est_POST,
                    x_PRE = x_PRE,               x_POST = x_POST,
                    n_pre = n_val_PRE,           n_post = n_val_POST) %>%
      dplyr::mutate(mean_delta = mean_POST - mean_PRE,
                    median_delta = median_POST - median_PRE,
                    sd_pooled = sqrt((sd_PRE^2 + sd_POST^2) / 2),
                    SMD = mean_delta / sd_pooled)
    
    dist_stats <- obs_long %>%
      dplyr::group_by(metric) %>%
      dplyr::group_modify(~ {
        pre_vals  <- .x$mean[.x$pop == "PRE"]
        post_vals <- .x$mean[.x$pop == "POST"]
        if (length(pre_vals) < 2L || length(post_vals) < 2L) {
          return(tibble::tibble(EMD = NA_real_, prob_superiority = NA_real_, cliffs_delta = NA_real_))
        }
        gt <- sum(outer(post_vals, pre_vals, ">")); lt <- sum(outer(post_vals, pre_vals, "<"))
        denom <- length(post_vals) * length(pre_vals)
        ## NOTE: prob_superiority and cliffs_delta are the same information
        ## (cliffs_delta = 2*prob_superiority - 1 under this tie convention).
        ## Pick one as your primary reported stat; don't cite both as independent evidence.
        tibble::tibble(
          EMD              = transport::wasserstein1d(post_vals, pre_vals, p = 1),
          prob_superiority = gt / denom,
          cliffs_delta     = (gt - lt) / denom
        )
      }) %>%
      dplyr::ungroup()
    
    dplyr::left_join(base_tbl, dist_stats, by = "metric")
  }
  
  build_inference_table <- function(observed_deltas, null_deltas,
                                    two_sided=TRUE, density_n=2048L) {
    metrics <- intersect(unique(observed_deltas$metric), unique(null_deltas$metric))
    dplyr::bind_rows(lapply(metrics, function(m) {
      obs <- observed_deltas %>% dplyr::filter(metric==m) %>% dplyr::pull(delta_mean)
      nul <- null_deltas     %>% dplyr::filter(metric==m) %>% dplyr::pull(delta_mean)
      ps      <- mean(outer(obs, nul, ">"))
      p_upper <- mean(outer(obs, nul, "<"))
      p_lower <- mean(outer(obs, nul, ">"))
      p_value <- if (two_sided) min(1, 2*min(p_upper, p_lower)) else p_upper
      null_sd <- sd(nul)
      ses     <- (mean(obs)-mean(nul))/null_sd
      dens_obs <- density(obs, n=density_n); dens_nul <- density(nul, n=density_n)
      overlap  <- sum(pmin(dens_obs$y, dens_nul$y))*diff(dens_obs$x[1:2])
      emd      <- transport::wasserstein1d(obs, nul, p=1)
      tibble::tibble(metric=m, obs_mean_delta=mean(obs), null_mean_delta=mean(nul),
                     null_sd=null_sd, SES=ses, prob_superiority=ps,
                     distribution_overlap=overlap, EMD=emd, p_value=p_value)
    }))
  }
  
  build_inference_table_all_available <- function(obs_delta_vec, null_deltas,
                                                  spp, strategy="all_available") {
    metrics <- unique(null_deltas$metric)
    dplyr::bind_rows(lapply(metrics, function(m) {
      obs_val <- obs_delta_vec[[m]]
      nul     <- null_deltas %>% dplyr::filter(metric==m) %>% dplyr::pull(delta_mean)
      tibble::tibble(
        metric=m, obs_mean_delta=obs_val,
        null_mean_delta=mean(nul, na.rm=TRUE), null_sd=sd(nul, na.rm=TRUE),
        q95_lower=quantile(nul, 0.025, na.rm=TRUE),
        q95_upper=quantile(nul, 0.975, na.rm=TRUE),
        q99_lower=quantile(nul, 0.005, na.rm=TRUE),
        q99_upper=quantile(nul, 0.995, na.rm=TRUE),
        EMD=transport::wasserstein1d(obs_val, nul, p=1),
        p_value=mean(abs(nul)>=abs(obs_val), na.rm=TRUE),
        species=spp, strategy=strategy
      )
    }))
  }
  
  resolve_strategy <- function(strategy, pre_ids, post_ids, best_n) {
    switch(strategy,
           best_n        = list(n_pre=best_n,                n_post=best_n),
           n_5           = list(n_pre=5L,                    n_post=5L),
           max_equal     = { n <- min(length(pre_ids), length(post_ids))
           list(n_pre=n, n_post=n) },
           all_available = list(n_pre=length(pre_ids),       n_post=length(post_ids)),
           stop("Unknown strategy: ", strategy)
    )
  }
  
  ###############################################################################
  ## PHASE 0 — DATA LOADING
  ###############################################################################
  
  ind_years <- readxl::read_excel(year_file) %>%
    dplyr::rename_with(tolower) %>%
    dplyr::select(species, id, year)
  
  species_data <- lapply(species_info$species, function(spp) {
    message("Loading data for: ", spp)
    spp_dir  <- file.path(screener_base, spp, "tables")
    pop_path <- file.path(popmap_base, paste0(spp, "_ind_meta.csv"))
    
    he_mat_char <- readRDS(file.path(spp_dir, paste0(spp, "_clean_geno_matrix.rds")))
    ar_mat      <- readRDS(file.path(spp_dir, paste0(spp, "_clean_geno_matrix_AR.rds")))
    he_mat      <- char_to_dosage(he_mat_char)
    
    popmap_raw <- read.csv(pop_path)
    het_popmap <- popmap_raw %>% dplyr::filter(id %in% rownames(he_mat))
    ar_popmap  <- popmap_raw %>% dplyr::filter(id %in% rownames(ar_mat))
    
    missing_he <- setdiff(popmap_raw$id, rownames(he_mat))
    missing_ar <- setdiff(popmap_raw$id, rownames(ar_mat))
    if (length(missing_he)>0)
      message(spp," (He): ",length(missing_he)," individuals not in he_mat: ",
              paste(missing_he, collapse=", "))
    if (length(missing_ar)>0)
      message(spp," (AR): ",length(missing_ar)," individuals not in ar_mat: ",
              paste(missing_ar, collapse=", "))
    if (!all(rownames(he_mat) %in% het_popmap$id))
      stop(spp,": mismatch between he_mat rownames and het_popmap IDs")
    if (!all(rownames(ar_mat) %in% ar_popmap$id))
      stop(spp,": mismatch between ar_mat rownames and ar_popmap IDs")
    
    list(he_mat=he_mat, ar_mat=ar_mat, het_popmap=het_popmap, ar_popmap=ar_popmap)
  })
  names(species_data) <- species_info$species
  
  species_run_summary <- purrr::map_dfr(species_info$species, function(spp) {
    sd <- species_data[[spp]]; si <- species_info %>% dplyr::filter(species==spp)
    tibble::tibble(species=spp, snp_strategy=snp_strategy,
                   n_pre_he=sum(sd$het_popmap$pop==paste0(spp,"_PRE")),
                   n_post_he=sum(sd$het_popmap$pop==paste0(spp,"_POST")),
                   n_pre_ar=sum(sd$ar_popmap$pop==paste0(spp,"_PRE")),
                   n_post_ar=sum(sd$ar_popmap$pop==paste0(spp,"_POST")),
                   n_snps_he=ncol(sd$he_mat), n_snps_ar=ncol(sd$ar_mat),
                   he_best_n=si$he_best_n, he_best_x=si$he_best_x,
                   ar_best_n=si$ar_best_n, ar_best_x=si$ar_best_x)
  })
  write.csv(species_run_summary,
            file.path(out_root,"tables","summary","species_run_summary.csv"),
            row.names=FALSE)
  
  
  ## Save to computer if wanted
  saveRDS(species_data, file.path(out_root, "tables", "species_data_he_ar.rds"))
  saveRDS(species_info,  file.path(out_root, "tables", "species_info.rds"))
  
  
  
}


###############################################################################
## PHASE 1 — OBSERVED DISTRIBUTIONS
###############################################################################
{
  
  ## ============================================================
  ## 1a.1 — He metrics
  ## Calculating Fis initially per locus, below will calculate correct ratio means version
  ## ============================================================
  
  run_phase1_he_one_species <- function(spp) {
    message("\n=== PHASE 1 He: ", spp, " ===")
    sd <- species_data[[spp]]; si <- species_info %>% dplyr::filter(species==spp)
    pre_label  <- paste0(spp, "_PRE");  post_label <- paste0(spp, "_POST")
    pre_ids    <- sd$het_popmap$id[sd$het_popmap$pop==pre_label]
    post_ids   <- sd$het_popmap$id[sd$het_popmap$pop==post_label]
    
    he_tables <- list(); obs_pre_all <- list(); obs_post_all <- list()
    
    for (i in seq_len(nrow(sampling_strategies))) {
      strat  <- sampling_strategies$strategy[i]
      res_n  <- resolve_strategy(strat, pre_ids, post_ids, si$he_best_n)
      n_pre  <- res_n$n_pre; n_post <- res_n$n_post
      message("  He strategy: ", strat, " | n_pre=", n_pre, " n_post=", n_post)
      
      if (strat == "all_available") {
        obs <- get_all_available_obs(sd$he_mat, pre_ids, post_ids, pre_label, post_label)
        obs_pre  <- obs$obs_pre  %>% dplyr::mutate(strategy=strat, snp_strategy=snp_strategy)
        obs_post <- obs$obs_post %>% dplyr::mutate(strategy=strat, snp_strategy=snp_strategy)
      } else {
        obs_pre  <- get_observed_distributions(sd$he_mat, pre_ids,  n_pre,  si$he_best_x, pre_label)  %>%
          dplyr::mutate(strategy=strat, snp_strategy=snp_strategy)
        obs_post <- get_observed_distributions(sd$he_mat, post_ids, n_post, si$he_best_x, post_label) %>%
          dplyr::mutate(strategy=strat, snp_strategy=snp_strategy)
      }
      tbl <- build_observed_table(obs_pre, obs_post) %>%
        dplyr::mutate(species=spp, strategy=strat, n_pre=n_pre, n_post=n_post,
                      x_resamples=if(strat=="all_available") 1L else si$he_best_x,
                      snp_set=snp_strategy)
      he_tables[[strat]] <- tbl; obs_pre_all[[strat]] <- obs_pre; obs_post_all[[strat]] <- obs_post
    }
    list(he_table=dplyr::bind_rows(he_tables), obs_pre=dplyr::bind_rows(obs_pre_all),
         obs_post=dplyr::bind_rows(obs_post_all))
  }
  
  PHASE1_he_results_intermediate <- lapply(species_info$species, run_phase1_he_one_species) # includes he_table, obs_pre, obs_post
  names(PHASE1_he_results_intermediate) <- species_info$species
  
  # This pulls out the comparison table from PHASE1_he_results_intermediate
  PHASE1_he_table_intermediate <- dplyr::bind_rows(lapply(PHASE1_he_results_intermediate, `[[`, "he_table"))
  
  # This pulls out the replicates from PHASE1_he_results_intermediate for each species and combines them into a long format with each row as a replicate
  PHASE1_obs_long_intermediate <- dplyr::bind_rows(lapply(PHASE1_he_results_intermediate, function(x)
    dplyr::bind_rows(x$obs_pre, x$obs_post))) %>%
    dplyr::mutate(species=sub("_(PRE|POST)$", "", population))
  
  ## Saving this as an intermediate save file because above is slow to run, and its nice to have this backed up ASAP, but does not yet contain Fis ratio means
  saveRDS(PHASE1_he_table_intermediate, file.path(out_root,"tables","PHASE1_he_table_intermediate.rds"))
  saveRDS(PHASE1_obs_long_intermediate,     file.path(out_root,"tables","PHASE1_obs_long_intermediate.rds"))
  saveRDS(PHASE1_he_results_intermediate,   file.path(out_root,"tables","PHASE1_he_results_intermediate.rds"))
  
  
  ## ============================================================
  ## 1a.2 — He metrics
  ## Now using rep means for Ho, uHe/Pi to calculate correct ratio means version for Fis values
  ## Also adding in additional comparison metrics to explore
  ## ============================================================
  
  fis_ratiomeans_rows <- PHASE1_obs_long_intermediate %>%
    dplyr::filter(metric %in% c("Ho", "pi", "uHe")) %>%
    tidyr::pivot_wider(
      id_cols     = c(species, strategy, snp_strategy, population, replicate, n),
      names_from  = metric,
      values_from = mean
    ) %>%
    dplyr::mutate(
      fis                 = purrr::pmap(list(Ho_mean = Ho, pi_mean = pi, uHe_mean = uHe), calc_fis_ratio_of_means),
      Fis_pi_ratiomeans   = purrr::map_dbl(fis, "Fis_pi"),
      Fis_uHe_ratiomeans  = purrr::map_dbl(fis, "Fis_uHe")
    ) %>%
    dplyr::select(-fis, -Ho, -pi, -uHe) %>%
    tidyr::pivot_longer(
      cols      = c(Fis_pi_ratiomeans, Fis_uHe_ratiomeans),
      names_to  = "metric",
      values_to = "mean"
    )
  
  ## Adding the new rows to the original long table 
  PHASE1_obs_long <- dplyr::bind_rows(PHASE1_obs_long_intermediate, fis_ratiomeans_rows)
  
  ## Rebuiling the table that compares PRE and POST with the additional information added 
  PHASE1_he_table <- PHASE1_obs_long %>%
    dplyr::group_by(species, strategy) %>%
    dplyr::group_modify(~ {
      obs_pre  <- dplyr::filter(.x, grepl("_PRE$",  population))
      obs_post <- dplyr::filter(.x, grepl("_POST$", population))
      build_observed_table(obs_pre, obs_post)   
    }) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(snp_set = snp_strategy)
  
  
  ## Save final tables
  saveRDS(PHASE1_he_table, file.path(out_root,"tables","PHASE1_he_table_w_RM_Fis.rds")) # summarizes PRE v. POST comparisons with means, SDs, medians, SMD, EMD, Prob. of Superiority, Cliff's delta
  saveRDS(PHASE1_obs_long, file.path(out_root,"tables","PHASE1_obs_long_w_RM_Fis.rds")) # includes all replicate-level estimates across species, strategies, and temporal populations (each row is a metric estimate)
  
  
  
  
  ## ============================================================
  ## 1a.3 — He metrics
  ## Calculate SE and SD for all_available strategy for all metrics (no resampling replicates)
  ## ============================================================
  
  ## ---- core: per-locus mean/SD/SE for one population, one strategy=all_available ----
  summarize_pop_with_spread <- function(pop_locus_df) {
    metrics <- c("Ho", "pi", "He", "uHe", "Fis_pi", "Fis_uHe")
    
    dplyr::bind_rows(lapply(metrics, function(m) {
      vals   <- pop_locus_df[[m]]
      vals   <- vals[is.finite(vals)]   # drops NA and any Inf from degenerate loci
      n_loci <- length(vals)
      
      tibble::tibble(
        metric = m,
        mean   = if (n_loci > 0L) mean(vals) else NA_real_,
        sd     = if (n_loci > 1L) sd(vals)   else NA_real_,
        se     = if (n_loci > 1L) sd(vals) / sqrt(n_loci) else NA_real_,
        n_loci = n_loci
      )
    }))
  }
  
  ## ---- run all_available for He metrics, one species, PRE and POST separately ----
  run_all_available_he_with_spread <- function(spp, dosage_mat, het_popmap) {
    pre_label  <- paste0(spp, "_PRE")
    post_label <- paste0(spp, "_POST")
    pre_ids    <- het_popmap$id[het_popmap$pop == pre_label]
    post_ids   <- het_popmap$id[het_popmap$pop == post_label]
    
    pre_locus_df  <- calc_pop_stats(dosage_mat[pre_ids,  , drop = FALSE],
                                    rep(pre_label,  length(pre_ids)))[[1]]
    post_locus_df <- calc_pop_stats(dosage_mat[post_ids, , drop = FALSE],
                                    rep(post_label, length(post_ids)))[[1]]
    
    pre_summary  <- summarize_pop_with_spread(pre_locus_df)  %>%
      dplyr::mutate(population = "PRE",  n_ind = length(pre_ids))
    post_summary <- summarize_pop_with_spread(post_locus_df) %>%
      dplyr::mutate(population = "POST", n_ind = length(post_ids))
    
    ## ---- Ratio-of-means Fis ----
    ## Each population receives one Fis estimate calculated from its mean Ho,
    ## pi, and uHe values. Because this produces a single population-level
    ## estimate rather than a per-locus distribution, locus-based SD and SE
    ## estimates are not applicable and are recorded as NA.
    pre_fis  <- calc_fis_ratio_of_means(
      Ho  = pre_summary$mean[pre_summary$metric == "Ho"],
      pi  = pre_summary$mean[pre_summary$metric == "pi"],
      uHe = pre_summary$mean[pre_summary$metric == "uHe"]
    )
    post_fis <- calc_fis_ratio_of_means(
      Ho  = post_summary$mean[post_summary$metric == "Ho"],
      pi  = post_summary$mean[post_summary$metric == "pi"],
      uHe = post_summary$mean[post_summary$metric == "uHe"]
    )
    
    ratiomeans_rows <- tibble::tribble(
      ~metric,               ~population, ~mean,                  ~sd, ~se, ~n_loci,
      "Fis_pi_ratiomeans",   "PRE",       pre_fis$Fis_pi,          NA_real_, NA_real_, NA_integer_,
      "Fis_uHe_ratiomeans",  "PRE",       pre_fis$Fis_uHe,         NA_real_, NA_real_, NA_integer_,
      "Fis_pi_ratiomeans",   "POST",      post_fis$Fis_pi,         NA_real_, NA_real_, NA_integer_,
      "Fis_uHe_ratiomeans",  "POST",      post_fis$Fis_uHe,        NA_real_, NA_real_, NA_integer_
    ) %>%
      dplyr::mutate(
        n_ind = ifelse(population == "PRE", length(pre_ids), length(post_ids)),
        sd_se_not_applicable = TRUE   ## explicit flag -- these are NOT missing data
      )
    
    dplyr::bind_rows(
      dplyr::bind_rows(pre_summary, post_summary) %>%
        dplyr::mutate(sd_se_not_applicable = FALSE),
      ratiomeans_rows
    ) %>%
      dplyr::mutate(species = spp, strategy = "all_available", snp_strategy = snp_strategy) %>%
      dplyr::select(species, strategy, snp_strategy, metric, population,
                    mean, sd, se, n_loci, n_ind, sd_se_not_applicable)
  }
  
  ## ---- run for all species, wide PRE/POST + delta with PROPAGATED SE of the delta ----
  PHASE1_all_available_spread <- purrr::map_dfr(
    species_info$species,
    function(spp) {
      sd_use <- species_data[[spp]]
      run_all_available_he_with_spread(spp, sd_use$he_mat, sd_use$het_popmap)
    }
  )
  
  ## Wide table: one row per species x metric, PRE/POST mean/sd/se side by side,
  ## plus delta and the propagated SE of the delta (NOT a permutation p-value --
  ## see caveat below).
  PHASE1_all_available_wide <- PHASE1_all_available_spread %>%
    dplyr::select(species, strategy, snp_strategy, metric, population,
                  mean, sd, se, n_loci, n_ind, sd_se_not_applicable) %>%
    tidyr::pivot_wider(
      names_from  = population,
      values_from = c(mean, sd, se, n_loci, n_ind),
      names_sep   = "_"
    ) %>%
    dplyr::mutate(
      delta          = mean_POST - mean_PRE,
      ## Caveat: Propagated SE of the delta -- ONLY valid under independence of PRE and
      ## POST samples (true here: different individuals) AND independence of loci
      ## within each group (the same assumption as SE itself).
      ## This is NOT equivalent to your Phase 2 permutation p-value and should
      ## not be presented as a substitute for it.
      se_delta_propagated = sqrt(se_PRE^2 + se_POST^2)
    ) %>%
    dplyr::arrange(metric, species)
  
  saveRDS(PHASE1_all_available_spread,
          file.path(out_root, "tables", "PHASE1_all_available_spread_long.rds"))
  saveRDS(PHASE1_all_available_wide,
          file.path(out_root, "tables", "PHASE1_all_available_spread_wide.rds"))
  write.csv(PHASE1_all_available_wide,
            file.path(out_root, "tables", "summary",
                      "PHASE1_all_available_SD_SE_summary.csv"),
            row.names = FALSE)
  
  
  
  
  
  ## ============================================================
  ## 1a.4 — He metrics
  ## Calculate EMD for all_available strategy for all metrics except Fis (EMD comparing locus distributions, not resampling distributions)
  ## ============================================================
  
  
  compute_he_emd_all_available <- function(spp, dosage_mat, het_popmap) {
    pre_label  <- paste0(spp, "_PRE")
    post_label <- paste0(spp, "_POST")
    pre_ids    <- het_popmap$id[het_popmap$pop == pre_label]
    post_ids   <- het_popmap$id[het_popmap$pop == post_label]
    
    pre_locus_df  <- calc_pop_stats(dosage_mat[pre_ids,  , drop = FALSE],
                                    rep(pre_label,  length(pre_ids)))[[1]]
    post_locus_df <- calc_pop_stats(dosage_mat[post_ids, , drop = FALSE],
                                    rep(post_label, length(post_ids)))[[1]]
    
    emd_metrics <- c("Ho", "pi", "He", "uHe")   ## Fis_pi/Fis_uHe deliberately excluded for per-locus estimates
    
    dplyr::bind_rows(lapply(emd_metrics, function(m) {
      pre_vals  <- pre_locus_df[[m]];  pre_vals  <- pre_vals[is.finite(pre_vals)]
      post_vals <- post_locus_df[[m]]; post_vals <- post_vals[is.finite(post_vals)]
      
      emd_val <- if (length(pre_vals) >= 2L && length(post_vals) >= 2L) {
        tryCatch(transport::wasserstein1d(pre_vals, post_vals, p = 1L),
                 error = function(e) NA_real_)
      } else NA_real_
      
      tibble::tibble(
        species = spp, strategy = "all_available", snp_strategy = snp_strategy,
        metric = m, EMD_locus_distribution = emd_val,
        n_loci_PRE = length(pre_vals), n_loci_POST = length(post_vals)
      )
    }))
  }
  
  PHASE1_all_available_emd <- purrr::map_dfr(
    species_info$species,
    function(spp) {
      sd_use <- species_data[[spp]]
      compute_he_emd_all_available(spp, sd_use$he_mat, sd_use$het_popmap)
    }
  )
  
  saveRDS(PHASE1_all_available_emd,
          file.path(out_root, "tables", "PHASE1_all_available_EMD.rds"))
  
  
  
  ## ============================================================
  ## 1b — AR metrics
  ## Build hierfstat objects once, then run one species x strategy at a time.
  ## Inspect results between runs. Recover from RDS if a run crashes.
  ## ============================================================
  
  EPFU_ar_hier <- build_hf_df(species_data$EPFU$ar_mat, species_data$EPFU$ar_popmap$pop)
  LABO_ar_hier <- build_hf_df(species_data$LABO$ar_mat, species_data$LABO$ar_popmap$pop)
  LACI_ar_hier <- build_hf_df(species_data$LACI$ar_mat, species_data$LACI$ar_popmap$pop)
  MYLU_ar_hier <- build_hf_df(species_data$MYLU$ar_mat, species_data$MYLU$ar_popmap$pop)
  MYSE_ar_hier <- build_hf_df(species_data$MYSE$ar_mat, species_data$MYSE$ar_popmap$pop)
  
  ## Verify rowname preservation after conversion
  stopifnot(all(rownames(EPFU_ar_hier) == rownames(species_data$EPFU$ar_mat)))
  stopifnot(all(rownames(LABO_ar_hier) == rownames(species_data$LABO$ar_mat)))
  stopifnot(all(rownames(LACI_ar_hier) == rownames(species_data$LACI$ar_mat)))
  stopifnot(all(rownames(MYLU_ar_hier) == rownames(species_data$MYLU$ar_mat)))
  stopifnot(all(rownames(MYSE_ar_hier) == rownames(species_data$MYSE$ar_mat)))
  
  ## Production runs — inspect ar_table after each before continuing to other species
  EPFU_best_n  <- run_ar_phase1_one("EPFU", "best_n",        EPFU_ar_hier)
  EPFU_n5      <- run_ar_phase1_one("EPFU", "n_5",           EPFU_ar_hier)
  EPFU_maxeq   <- run_ar_phase1_one("EPFU", "max_equal",     EPFU_ar_hier)
  EPFU_allav   <- run_ar_phase1_one("EPFU", "all_available", EPFU_ar_hier) 
  
  
  # save as a csvv and inspect
  # write.csv(EPFU_allav,
  #   file = file.path(out_root, "tables", "ar_phase1", "EPFU_all_available_ar_with_SE.csv"),
  #   row.names = FALSE)
  
  
  LABO_best_n  <- run_ar_phase1_one("LABO", "best_n",        LABO_ar_hier)
  LABO_n5      <- run_ar_phase1_one("LABO", "n_5",           LABO_ar_hier)
  LABO_maxeq   <- run_ar_phase1_one("LABO", "max_equal",     LABO_ar_hier)
  LABO_allav   <- run_ar_phase1_one("LABO", "all_available", LABO_ar_hier) 
  
  
  LACI_best_n  <- run_ar_phase1_one("LACI", "best_n",        LACI_ar_hier)
  LACI_n5      <- run_ar_phase1_one("LACI", "n_5",           LACI_ar_hier)
  LACI_maxeq   <- run_ar_phase1_one("LACI", "max_equal",     LACI_ar_hier)
  LACI_allav   <- run_ar_phase1_one("LACI", "all_available", LACI_ar_hier)
  
  
  
  MYLU_best_n  <- run_ar_phase1_one("MYLU", "best_n",        MYLU_ar_hier)
  MYLU_n5      <- run_ar_phase1_one("MYLU", "n_5",           MYLU_ar_hier)
  MYLU_maxeq   <- run_ar_phase1_one("MYLU", "max_equal",     MYLU_ar_hier)
  MYLU_allav   <- run_ar_phase1_one("MYLU", "all_available", MYLU_ar_hier)
  
  
  
  MYSE_best_n  <- run_ar_phase1_one("MYSE", "best_n",        MYSE_ar_hier)
  MYSE_n5      <- run_ar_phase1_one("MYSE", "n_5",           MYSE_ar_hier)
  MYSE_maxeq   <- run_ar_phase1_one("MYSE", "max_equal",     MYSE_ar_hier)
  MYSE_allav   <- run_ar_phase1_one("MYSE", "all_available", MYSE_ar_hier)
  
  
  
  ## Merge all AR Phase 1 results
  ar_phase1_list <- list(
    EPFU = list(best_n=EPFU_best_n, n_5=EPFU_n5, max_equal=EPFU_maxeq, all_available=EPFU_allav),
    LABO = list(best_n=LABO_best_n, n_5=LABO_n5, max_equal=LABO_maxeq, all_available=LABO_allav),
    LACI = list(best_n=LACI_best_n, n_5=LACI_n5, max_equal=LACI_maxeq, all_available=LACI_allav),
    MYLU = list(best_n=MYLU_best_n, n_5=MYLU_n5, max_equal=MYLU_maxeq, all_available=MYLU_allav),
    MYSE = list(best_n=MYSE_best_n, n_5=MYSE_n5, max_equal=MYSE_maxeq, all_available=MYSE_allav)
  )
  
  PHASE1_ar_table_all <- dplyr::bind_rows(lapply(ar_phase1_list, function(spp_list)
    dplyr::bind_rows(lapply(spp_list, `[[`, "ar_table"))))
  
  PHASE1_ar_long <- dplyr::bind_rows(lapply(ar_phase1_list, function(spp_list)
    dplyr::bind_rows(lapply(spp_list, function(x) dplyr::bind_rows(x$obs_pre, x$obs_post)))
  )) %>% dplyr::mutate(species=sub("_(PRE|POST)$","",population))
  
  PHASE1_ar_rep_metrics <- dplyr::bind_rows(lapply(names(ar_phase1_list), function(spp)
    dplyr::bind_rows(lapply(ar_phase1_list[[spp]], `[[`, "rep_metrics")) %>%
      dplyr::mutate(species=spp)))
  
  saveRDS(PHASE1_ar_table_all,   file.path(out_root,"tables","PHASE1_ar_table.rds"))
  saveRDS(PHASE1_ar_long,        file.path(out_root,"tables","PHASE1_ar_long.rds"))
  saveRDS(PHASE1_ar_rep_metrics, file.path(out_root,"tables","PHASE1_ar_rep_metrics.rds"))
  write.csv(PHASE1_ar_rep_metrics,
            file.path(out_root,"tables","summary","PHASE1_AR_rep_metrics.csv"),
            row.names=FALSE)
  
  ## ============================================================
  ## 1c — Phase 1 summary CSVs
  ## ============================================================
  
  ## Save summary metrics for each temporal population and their comparisons to eachother 
  for (strat in unique(PHASE1_he_table$strategy)) {
    out_path <- file.path(out_root,"tables","summary","phase1",strat)
    dir.create(out_path, showWarnings=FALSE, recursive = TRUE)
    tbl <- PHASE1_he_table %>%
      dplyr::filter(strategy==strat) %>%
      dplyr::mutate(
        PRE=sprintf("%.4f (%.4f)",mean_PRE,sd_PRE),
        POST=sprintf("%.4f (%.4f)",mean_POST,sd_POST)) %>%
      dplyr::select(species,metric,PRE,POST,SE_PRE,SE_POST,mean_delta,median_PRE,median_POST,median_delta,x_PRE,x_POST,n_pre,n_post,SMD,EMD,prob_superiority,cliffs_delta,snp_set) %>%
      dplyr::arrange(metric,species)
    write.csv(tbl, file.path(out_path,paste0("Phase1_He_",strat,"_summary_updated.csv")), row.names=FALSE)
    write.csv(tbl %>% dplyr::mutate(mean_delta=round(mean_delta,4),
                                    SMD=round(SMD,3)),
              file.path(out_path,paste0("Phase1_He_",strat,"_summary_rounded_updatedFis_extraMetrics.csv")), row.names=FALSE)
  }
  
  
  
  
  
  for (strat in unique(PHASE1_ar_table_all$strategy)) {
    out_path <- file.path(out_root,"tables","summary","phase1",strat)
    dir.create(out_path, showWarnings=FALSE, recursive = TRUE)
    tbl <- PHASE1_ar_table_all %>%
      dplyr::filter(strategy==strat) %>%
      dplyr::mutate(percent_change=100*mean_delta/mean_PRE) %>%
      dplyr::select(species,metric,mean_PRE,sd_PRE,mean_POST,sd_POST,
                    mean_delta,percent_change,SMD,n_pre) %>%
      dplyr::arrange(species)
    write.csv(tbl, file.path(out_path,paste0("Phase1_AR_",strat,"_summary.csv")), row.names=FALSE)
  }
  
  
}



###############################################################################
## PHASE 2 — NULL DISTRIBUTIONS AND INFERENCE
###############################################################################
## max_equal is EXCLUDED from Phase 2 inference for both He and AR.
## Reason: max_equal draws the constrained population once (fully exhausted
## at n=min sample size) and the larger population x times. A symmetric
## null permutation cannot mirror this asymmetric observed sampling, making
## the comparison structurally unfair.
###############################################################################



## ============================================================
## 2a.2 — He Phase 2 (best_n, n_5, all_available)
## The version below calculates this with the corrected Fis calculation that uses ratio means 
## ============================================================
###############################################################################
## PHASE 2 (He) — REBUILD FROM DISK
## Loads Phase 1's already-corrected observed distributions (no redraw),
## draws a fresh corrected null per strategy, saves under NEW filenames.

## Will save to computer after each species/strategy run
## Will also save the actual means, not just the deltas now
###############################################################################

## ---- 0. Load required inputs ---- skip if continuing from global env
PHASE1_obs_long <- readRDS(file.path(out_root, "tables", "PHASE1_obs_long_w_RM_Fis.rds"))
PHASE1_he_table <- readRDS(file.path(out_root, "tables", "PHASE1_he_table_w_RM_Fis.rds"))
species_data        <- readRDS(file.path(out_root, "tables", "species_data_he_ar.rds"))
species_info        <- readRDS(file.path(out_root, "tables", "species_info.rds"))



reps_null    <- 1000L   ## How many pairs of PRE and POST do you want to make for the null (each is a single rep, rather than making pairs and then connecting them, they are drawn at same time)? 
n_pairs      <- 1000L   ## How many pairs of observed PRE and POST do you want to match up with eachother to get the observed deltas?



## Make intermediate dir
dir.create(
  file.path(out_root, "tables", "phase2_checkpoints"),
  recursive = TRUE,
  showWarnings = FALSE
)

## ---- 1. Helpers ----

## Pull one species/strategy's augmented obs_pre/obs_post out of Phase 1.
## No resampling happens here — this is a read, not a draw.
get_phase1_obs_for_strategy <- function(phase1_obs_long, spp, strat) {
  d <- phase1_obs_long %>% dplyr::filter(species == spp, strategy == strat)
  list(
    obs_pre  = dplyr::filter(d, grepl("_PRE$",  population)),
    obs_post = dplyr::filter(d, grepl("_POST$", population))
  )
}




## best_n / n_5 wrapper: observed comes from Phase 1 (no redraw); null is fresh.
run_phase2_fixed_n_he <- function(spp, phase1_obs_long, dosage_mat, het_popmap,
                                  n, n_pairs, reps_null, strategy_label, snp_strategy) {
  obs <- get_phase1_obs_for_strategy(phase1_obs_long, spp, strategy_label)
  obs_pre  <- obs$obs_pre
  obs_post <- obs$obs_post
  stopifnot(nrow(obs_pre) > 0, nrow(obs_post) > 0)   ## fail here, not three functions downstream
  
  pre_label  <- paste0(spp, "_PRE")
  post_label <- paste0(spp, "_POST")
  pre_ids    <- het_popmap$id[het_popmap$pop == pre_label]
  post_ids   <- het_popmap$id[het_popmap$pop == post_label]
  
  obs_deltas <- get_observed_deltas_many_to_many(obs_pre, obs_post, n_pairs)
  
  null_res <- get_null_deltas_he(
    dosage_mat,
    c(pre_ids, post_ids),
    n,
    reps_null
  )
  
  null_deltas  <- null_res$null_delta
  null_summary <- null_res$null_summary
  
  stopifnot(setequal(unique(obs_deltas$metric), unique(null_deltas$metric)))
  
  inference <- build_inference_table(obs_deltas, null_deltas) %>%
    dplyr::mutate(
      species = spp,
      strategy = strategy_label,
      snp_strategy = snp_strategy
    )
  
  list(
    inference      = inference,
    observed_delta = obs_deltas,
    null_delta     = null_deltas,
    null_summary   = null_summary
  )
}




## all_available wrapper: observed pulled from the augmented Phase 1 summary
## table (already has both old and ratiomeans Fis as native rows); null fresh.
run_phase2_all_available_he <- function(spp, dosage_mat, het_popmap,
                                        PHASE1_he_table, reps_null, snp_strategy) {
  pre_label <- paste0(spp, "_PRE")
  post_label <- paste0(spp, "_POST")
  
  pre_ids  <- het_popmap$id[het_popmap$pop == pre_label]
  post_ids <- het_popmap$id[het_popmap$pop == post_label]
  
  all_ids <- c(pre_ids, post_ids)
  
  n_pre  <- length(pre_ids)
  n_post <- length(post_ids)
  
  obs_row <- PHASE1_he_table %>%
    dplyr::filter(species == spp, strategy == "all_available")
  
  if (nrow(obs_row) == 0)
    stop("No Phase 1 all_available row for ", spp)
  
  obs_delta_vec <- setNames(obs_row$mean_delta, obs_row$metric)
  
  delta_list   <- vector("list", reps_null)
  summary_list <- vector("list", reps_null)
  
  for (i in seq_len(reps_null)) {
    
    perm <- sample(all_ids)
    
    p_pre  <- perm[seq_len(n_pre)]
    p_post <- perm[(n_pre + 1L):(n_pre + n_post)]
    
    pre_s  <- calc_pop_stats(dosage_mat[p_pre,  , drop = FALSE],
                             rep("PRE",  n_pre))[[1]]
    
    post_s <- calc_pop_stats(dosage_mat[p_post, , drop = FALSE],
                             rep("POST", n_post))[[1]]
    
    Ho_pre  <- mean(pre_s$Ho,  na.rm = TRUE)
    Ho_post <- mean(post_s$Ho, na.rm = TRUE)
    
    pi_pre  <- mean(pre_s$pi,  na.rm = TRUE)
    pi_post <- mean(post_s$pi, na.rm = TRUE)
    
    He_pre  <- mean(pre_s$He,  na.rm = TRUE)
    He_post <- mean(post_s$He, na.rm = TRUE)
    
    uHe_pre  <- mean(pre_s$uHe,  na.rm = TRUE)
    uHe_post <- mean(post_s$uHe, na.rm = TRUE)
    
    Fis_pi_pre  <- mean(pre_s$Fis_pi,  na.rm = TRUE)
    Fis_pi_post <- mean(post_s$Fis_pi, na.rm = TRUE)
    
    Fis_uHe_pre  <- mean(pre_s$Fis_uHe,  na.rm = TRUE)
    Fis_uHe_post <- mean(post_s$Fis_uHe, na.rm = TRUE)
    
    fis_pre  <- calc_fis_ratio_of_means(Ho_pre,  pi_pre,  uHe_pre)
    fis_post <- calc_fis_ratio_of_means(Ho_post, pi_post, uHe_post)
    
    delta_list[[i]] <- tibble::tibble(
      replicate = i,
      metric = c(
        "Ho", "pi", "He", "uHe",
        "Fis_pi", "Fis_uHe",
        "Fis_pi_ratiomeans", "Fis_uHe_ratiomeans"
      ),
      delta_mean = c(
        Ho_post  - Ho_pre,
        pi_post  - pi_pre,
        He_post  - He_pre,
        uHe_post - uHe_pre,
        Fis_pi_post  - Fis_pi_pre,
        Fis_uHe_post - Fis_uHe_pre,
        fis_post$Fis_pi  - fis_pre$Fis_pi,
        fis_post$Fis_uHe - fis_pre$Fis_uHe
      )
    )
    
    summary_list[[i]] <- tibble::tibble(
      replicate = i,
      metric = c(
        "Ho", "pi", "He", "uHe",
        "Fis_pi", "Fis_uHe",
        "Fis_pi_ratiomeans", "Fis_uHe_ratiomeans"
      ),
      pre_mean = c(
        Ho_pre,
        pi_pre,
        He_pre,
        uHe_pre,
        Fis_pi_pre,
        Fis_uHe_pre,
        fis_pre$Fis_pi,
        fis_pre$Fis_uHe
      ),
      post_mean = c(
        Ho_post,
        pi_post,
        He_post,
        uHe_post,
        Fis_pi_post,
        Fis_uHe_post,
        fis_post$Fis_pi,
        fis_post$Fis_uHe
      ),
      delta_mean = c(
        Ho_post  - Ho_pre,
        pi_post  - pi_pre,
        He_post  - He_pre,
        uHe_post - uHe_pre,
        Fis_pi_post  - Fis_pi_pre,
        Fis_uHe_post - Fis_uHe_pre,
        fis_post$Fis_pi  - fis_pre$Fis_pi,
        fis_post$Fis_uHe - fis_pre$Fis_uHe
      )
    )
  }
  
  null_deltas  <- dplyr::bind_rows(delta_list)
  null_summary <- dplyr::bind_rows(summary_list)
  
  stopifnot(all(unique(null_deltas$metric) %in% names(obs_delta_vec)))
  
  inference <-
    build_inference_table_all_available(
      obs_delta_vec,
      null_deltas,
      spp,
      "all_available"
    ) %>%
    dplyr::mutate(snp_strategy = snp_strategy)
  
  list(
    inference    = inference,
    observed     = obs_delta_vec,
    null_delta   = null_deltas,
    null_summary = null_summary
  )
}

## ---- 2. Run for all species ----
PHASE2_he_results <- list()

for (spp in species_info$species) {
  
  outfile <- file.path(
    out_root,
    "tables", "phase2_checkpoints",
    paste0("PHASE2_he_results_", spp, ".rds")
  )
  
  if (file.exists(outfile)) {
    
    message(sprintf("[%s] Skipping %s (already completed)",
                    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                    spp))
    
    PHASE2_he_results[[spp]] <- readRDS(outfile)
    
  } else {
    
    sd <- species_data[[spp]]
    si <- species_info %>% dplyr::filter(species == spp)
    
    message(sprintf("[%s] Starting %s : best_n",
                    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                    spp))
    
    r_bestn <- run_phase2_fixed_n_he(
      spp,
      PHASE1_obs_long,
      sd$he_mat,
      sd$het_popmap,
      si$he_best_n,
      n_pairs,
      reps_null,
      "best_n",
      snp_strategy
    )
    
    message(sprintf("[%s] Starting %s : n_5",
                    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                    spp))
    
    r_n5 <- run_phase2_fixed_n_he(
      spp,
      PHASE1_obs_long,
      sd$he_mat,
      sd$het_popmap,
      5L,
      n_pairs,
      reps_null,
      "n_5",
      snp_strategy
    )
    
    message(sprintf("[%s] Starting %s : all_available",
                    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                    spp))
    
    r_allav <- run_phase2_all_available_he(
      spp,
      sd$he_mat,
      sd$het_popmap,
      PHASE1_he_table,
      reps_null,
      snp_strategy
    )
    
    PHASE2_he_results[[spp]] <- list(
      bestn   = r_bestn,
      n5      = r_n5,
      allavail = r_allav
    )
    
    saveRDS(
      PHASE2_he_results[[spp]],
      outfile
    )
    
    message(sprintf("[%s] Finished %s",
                    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                    spp))
  }
}

## Rebuild in the canonical order
PHASE2_he_results <- lapply(species_info$species, function(spp) {
  readRDS(
    file.path(
      out_root,
      "tables", "phase2_checkpoints",
      paste0("PHASE2_he_results_", spp, ".rds")
    )
  )
})

names(PHASE2_he_results) <- species_info$species

## ---- 3. Merge and save under new filenames — nothing old gets touched ----
PHASE2_he_inference <- dplyr::bind_rows(lapply(species_info$species, function(spp) {
  r <- PHASE2_he_results[[spp]]
  dplyr::bind_rows(r$bestn$inference, r$n5$inference, r$allavail$inference)
}))



## above 2-sided p-value for all_available was calculated without Phipson and Smyth (2010) correction
## calculating now to compare and add to tables if changed

## Phipson & Smyth (2010) permutation p-value
calc_phipsmyth <- function(obs, nul) {
  nul <- nul[is.finite(nul)]
  if (length(nul) == 0L || !is.finite(obs)) return(NA_real_)
  
  b <- sum(abs(nul) >= abs(obs))
  (b + 1) / (length(nul) + 1)
}



## New column
PHASE2_he_inference$PhipSmyth_p <- NA_real_

## Loop over species
for (sp in names(PHASE2_he_results)) {
  
  ## Grab the all_available results
  res <- PHASE2_he_results[[sp]]$allavail
  
  ## Loop over each metric
  for (met in names(res$observed)) {
    
    ## Observed value
    obs <- res$observed[[met]]
    
    ## Null distribution for this metric
    nul <- res$null_delta %>%
      filter(metric == met) %>%
      pull(delta_mean)
    
    ## Corrected p-value
    ps_p <- calc_phipsmyth(obs, nul)
    
    ## Store it in the inference table
    PHASE2_he_inference$PhipSmyth_p[
      PHASE2_he_inference$species == sp &
        PHASE2_he_inference$strategy == "all_available" &
        PHASE2_he_inference$metric == met
    ] <- ps_p
    
  }
}


## checking how different it is from original --> not very but good/standard practice, so keep 
PHASE2_he_inference %>%
  filter(strategy == "all_available") %>%
  arrange(species, metric) %>%
  mutate(delta_p = PhipSmyth_p - p_value) %>%
  select(species, metric, p_value, PhipSmyth_p, delta_p)



## saving with corrected p-values added:
saveRDS(PHASE2_he_results,
        file.path(out_root, "tables", "PHASE2_he_results.rds"))
saveRDS(PHASE2_he_inference,
        file.path(out_root, "tables", "PHASE2_he_inference.rds"))
write.csv(PHASE2_he_inference %>% dplyr::mutate(dplyr::across(where(is.numeric), ~round(., 4))),
          file.path(out_root, "tables", "summary", "phase2", "Phase2_He_summary_rounded.csv"),
          row.names = FALSE)




## ============================================================
## 2b — AR Phase 2
## Runs one species x one strategy at a time (same pattern as Phase 1 AR).
## max_equal excluded from inference — included in Phase 1 only.
## ============================================================





run_ar_phase2_one <- function(
    spp,
    strategy,
    hf_df,
    reps_null_use = reps_null,
    save_dir = file.path(out_root, "tables", "ar_phase2"),
    cores = n_cores
) {
  
  ## ---- Validate inputs ----
  
  if (!strategy %in% phase2_inference_strategies)
    stop("Invalid Phase 2 strategy: ", strategy)
  
  if (!spp %in% names(species_data))
    stop("Species not found in species_data: ", spp)
  
  strategy_use <- strategy
  
  t_start <- Sys.time()
  
  si <- species_info %>%
    dplyr::filter(species == spp)
  
  if (nrow(si) != 1L)
    stop("Expected exactly one species_info row for: ", spp)
  
  pre_label  <- paste0(spp, "_PRE")
  post_label <- paste0(spp, "_POST")
  
  ar_popmap <- species_data[[spp]]$ar_popmap
  
  pre_ids  <- ar_popmap$id[ar_popmap$pop == pre_label]
  post_ids <- ar_popmap$id[ar_popmap$pop == post_label]
  
  all_ids <- c(pre_ids, post_ids)
  
  ## look for duplications in AR popmaps before making null distribution
  if (anyDuplicated(all_ids)) {
    stop("Duplicate individual IDs in pooled AR population map for: ", spp)
  }
  
  if (!all(all_ids %in% rownames(hf_df))) {
    stop("Some pooled individual IDs are absent from hf_df for: ", spp)
  }
  ## Sample sizes for each strategy
  n_pre <- switch(
    strategy_use,
    best_n = si$ar_best_n,
    n_5 = 5L,
    all_available = length(pre_ids)
  )
  
  n_post <- switch(
    strategy_use,
    best_n = si$ar_best_n,
    n_5 = 5L,
    all_available = length(post_ids)
  )
  
  message(
    "\n=== AR Phase 2: ", spp,
    " | ", strategy_use, " ==="
  )
  message(
    "  n_pre = ", n_pre,
    " | n_post = ", n_post,
    " | reps_null = ", reps_null_use
  )
  
  ## ---- Retrieve observed Phase 1 results ----
  
  obs_phase1 <- PHASE1_ar_table_all %>%
    dplyr::filter(
      species == spp,
      strategy == .env$strategy_use,
      metric == "AR"
    )
  
  if (nrow(obs_phase1) != 1L)
    stop("Expected exactly one Phase 1 summary row for: ",
         spp, " / ", strategy_use)
  
  obs_rep <- PHASE1_ar_rep_metrics %>%
    dplyr::filter(
      species == spp,
      strategy == .env$strategy_use
    )
  
  
  if (anyDuplicated(obs_rep$replicate))
    stop("Duplicate observed replicate IDs for: ",
         spp, " / ", strategy_use)
  
  if (nrow(obs_rep) == 0L)
    stop("No Phase 1 replicate metrics for: ",
         spp, " / ", strategy_use)
  
  ## ---- Generate null distributions ----
  
  message("  Generating null distributions...")
  
  if (strategy_use == "all_available") {
    
    null_deltas <- get_null_deltas_ar_all_available(
      hf_df = hf_df,
      all_ids = all_ids,
      n_pre = n_pre,
      n_post = n_post,
      reps_null = reps_null_use,
      pre_label = pre_label,
      post_label = post_label,
      cores = cores
    )
    
  } else {
    
    ## best_n and n_5 retain the original fixed-n generator
    null_deltas <- get_null_deltas_ar(
      hf_df = hf_df,
      all_ids = all_ids,
      n = n_pre,
      reps_null = reps_null_use,
      pre_label = pre_label,
      post_label = post_label,
      cores = cores
    )
    
  }
  
  if (is.null(null_deltas) || nrow(null_deltas) == 0L)
    stop("No valid null permutations for: ",
         spp, " / ", strategy_use)
  
  ## ---- Mean-delta inference ----
  
  if (strategy_use == "all_available") {
    
    ## Single observed estimate vs. null distribution
    obs_mean_val <- obs_phase1$mean_delta[[1L]]
    
    inference_mean <- tibble::tibble(
      metric = "AR",
      obs_mean_delta = obs_mean_val,
      null_mean_delta = mean(null_deltas$delta_mean, na.rm = TRUE),
      null_sd = sd(null_deltas$delta_mean, na.rm = TRUE),
      q95_lower = quantile(null_deltas$delta_mean, 0.025, na.rm = TRUE),
      q95_upper = quantile(null_deltas$delta_mean, 0.975, na.rm = TRUE),
      q99_lower = quantile(null_deltas$delta_mean, 0.005, na.rm = TRUE),
      q99_upper = quantile(null_deltas$delta_mean, 0.995, na.rm = TRUE),
      EMD = transport::wasserstein1d(
        obs_mean_val, null_deltas$delta_mean, p = 1L
      ),
      p_value = mean(
        abs(null_deltas$delta_mean) >= abs(obs_mean_val),
        na.rm = TRUE
      ),
      PhipSmyth_p = calc_phipsmyth(
        obs_mean_val, null_deltas$delta_mean
      ),
      species = spp,
      strategy = strategy_use,
      snp_strategy = snp_strategy,
      inference_type = "point_vs_distribution"
    )
    
  } else {
    
    ## Distribution vs. distribution
    obs_deltas_df <- obs_rep %>%
      dplyr::select(
        replicate,
        delta_mean = delta_mean_AR
      ) %>%
      dplyr::mutate(metric = "AR")
    
    inference_mean <- build_inference_table(
      obs_deltas_df,
      null_deltas
    ) %>%
      dplyr::mutate(
        species = spp,
        strategy = strategy_use,
        snp_strategy = snp_strategy,
        inference_type = "distribution_vs_distribution"
      )
  }
  
  ## ---- EMD inference ----
  
  obs_emd_vec <- obs_rep$EMD_AR[
    is.finite(obs_rep$EMD_AR)
  ]
  
  null_emd_vec <- null_deltas$delta_EMD[
    is.finite(null_deltas$delta_EMD)
  ]
  
  emd_inference <- if (
    length(obs_emd_vec) >= 1L &&
    length(null_emd_vec) > 1L
  ) {
    
    obs_emd_mean <- mean(obs_emd_vec)
    
    tibble::tibble(
      species = spp,
      strategy = strategy_use,
      snp_strategy = snp_strategy,
      metric = "AR_EMD",
      obs_mean_EMD = obs_emd_mean,
      obs_sd_EMD = if (length(obs_emd_vec) > 1L) {
        sd(obs_emd_vec)
      } else {
        NA_real_
      },
      null_mean_EMD = mean(null_emd_vec),
      null_sd_EMD = sd(null_emd_vec),
      p_value_EMD = mean(null_emd_vec >= obs_emd_mean),
      n_obs_reps = length(obs_emd_vec),
      n_null_reps = length(null_emd_vec)
    )
    
  } else {
    message("  WARNING: insufficient EMD values")
    NULL
  }
  
  ## ---- Runtime and output ----
  
  runtime <- as.numeric(
    difftime(Sys.time(), t_start, units = "secs")
  )
  
  message("  Completed in ", round(runtime, 1), " seconds")
  
  out <- list(
    inference = inference_mean,
    emd_inference = emd_inference,
    null_delta = null_deltas,
    run_info = tibble::tibble(
      species = spp,
      strategy = strategy_use,
      snp_strategy = snp_strategy,
      n_null_reps = nrow(null_deltas),
      runtime_seconds = round(runtime, 1)
    )
  )
  
  dir.create(
    save_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  rds_path <- file.path(
    save_dir,
    paste0(spp, "_", strategy_use, "_ar_phase2.rds")
  )
  
  saveRDS(out, rds_path)
  
  message("  Saved: ", rds_path)
  
  out
}



## AR Phase 2 runs — one species x one strategy at a time
## Inspect between runs. max_equal intentionally omitted.
EPFU_ar_p2_best_n  <- run_ar_phase2_one("EPFU", "best_n",        EPFU_ar_hier)
EPFU_ar_p2_n5      <- run_ar_phase2_one("EPFU", "n_5",           EPFU_ar_hier)
EPFU_ar_p2_allav   <- run_ar_phase2_one("EPFU", "all_available", EPFU_ar_hier)

LABO_ar_p2_best_n  <- run_ar_phase2_one("LABO", "best_n",        LABO_ar_hier)
LABO_ar_p2_n5      <- run_ar_phase2_one("LABO", "n_5",           LABO_ar_hier)
LABO_ar_p2_allav   <- run_ar_phase2_one("LABO", "all_available", LABO_ar_hier)

LACI_ar_p2_best_n  <- run_ar_phase2_one("LACI", "best_n",        LACI_ar_hier)
LACI_ar_p2_n5      <- run_ar_phase2_one("LACI", "n_5",           LACI_ar_hier)
LACI_ar_p2_allav   <- run_ar_phase2_one("LACI", "all_available", LACI_ar_hier)

MYLU_ar_p2_best_n  <- run_ar_phase2_one("MYLU", "best_n",        MYLU_ar_hier)
MYLU_ar_p2_n5      <- run_ar_phase2_one("MYLU", "n_5",           MYLU_ar_hier)
MYLU_ar_p2_allav   <- run_ar_phase2_one("MYLU", "all_available", MYLU_ar_hier)

MYSE_ar_p2_best_n  <- run_ar_phase2_one("MYSE", "best_n",        MYSE_ar_hier)
MYSE_ar_p2_n5      <- run_ar_phase2_one("MYSE", "n_5",           MYSE_ar_hier)
MYSE_ar_p2_allav   <- run_ar_phase2_one("MYSE", "all_available", MYSE_ar_hier)

ar_phase2_list <- list(
  EPFU = list(best_n=EPFU_ar_p2_best_n, n_5=EPFU_ar_p2_n5, all_available=EPFU_ar_p2_allav),
  LABO = list(best_n=LABO_ar_p2_best_n, n_5=LABO_ar_p2_n5, all_available=LABO_ar_p2_allav),
  LACI = list(best_n=LACI_ar_p2_best_n, n_5=LACI_ar_p2_n5, all_available=LACI_ar_p2_allav),
  MYLU = list(best_n=MYLU_ar_p2_best_n, n_5=MYLU_ar_p2_n5, all_available=MYLU_ar_p2_allav),
  MYSE = list(best_n=MYSE_ar_p2_best_n, n_5=MYSE_ar_p2_n5, all_available=MYSE_ar_p2_allav)
)



## ============================================================
## 2c — Merge and save Phase 2
## ============================================================


PHASE2_ar_inference <- dplyr::bind_rows(lapply(species_info$species, function(spp)
  dplyr::bind_rows(lapply(ar_phase2_list[[spp]], function(x) if(is.null(x)) NULL else x$inference))))

PHASE2_ar_emd_inference <- dplyr::bind_rows(lapply(species_info$species, function(spp)
  dplyr::bind_rows(lapply(ar_phase2_list[[spp]], function(x)
    if(is.null(x)||is.null(x$emd_inference)) NULL else x$emd_inference))))

## AR observed deltas from rep_metrics (for histogram plots)
ar_obs_delta_long <- PHASE1_ar_rep_metrics %>%
  dplyr::filter(strategy %in% phase2_inference_strategies) %>%
  dplyr::select(species, strategy, snp_strategy, replicate, delta_mean=delta_mean_AR) %>%
  dplyr::mutate(metric="AR", type="Observed")

## AR null deltas
ar_null_delta_long <- dplyr::bind_rows(lapply(species_info$species, function(spp)
  dplyr::bind_rows(lapply(names(ar_phase2_list[[spp]]), function(strat) {
    x <- ar_phase2_list[[spp]][[strat]]
    if (is.null(x)||is.null(x$null_delta)||nrow(x$null_delta)==0) return(NULL)
    x$null_delta %>% dplyr::mutate(species=spp, strategy=strat,
                                   snp_strategy=snp_strategy, type="Null")
  }))))

ar_null_delta_long_std <- ar_null_delta_long %>%
  dplyr::select(replicate, metric, delta_mean, type, species, strategy, snp_strategy)

## He delta long
he_delta_long <- dplyr::bind_rows(lapply(species_info$species, function(spp) {
  r <- PHASE2_he_results[[spp]]
  dplyr::bind_rows(
    r$bestn$observed_delta %>% dplyr::mutate(type="Observed",species=spp,strategy="best_n",snp_strategy=snp_strategy),
    r$bestn$null_delta     %>% dplyr::mutate(type="Null",    species=spp,strategy="best_n",snp_strategy=snp_strategy),
    r$n5$observed_delta    %>% dplyr::mutate(type="Observed",species=spp,strategy="n_5",   snp_strategy=snp_strategy),
    r$n5$null_delta        %>% dplyr::mutate(type="Null",    species=spp,strategy="n_5",   snp_strategy=snp_strategy),
    r$allavail$null_delta  %>% dplyr::mutate(type="Null",    species=spp,strategy="all_available",snp_strategy=snp_strategy)
  )
}))

PHASE2_delta_long <- dplyr::bind_rows(he_delta_long,
                                      ar_obs_delta_long %>% dplyr::select(replicate,metric,delta_mean,type,species,strategy,snp_strategy),
                                      ar_null_delta_long_std)

## Sanity check
missing_m <- setdiff(
  c(
    "Ho", "pi", "He", "uHe",
    "Fis_pi", "Fis_uHe",
    "Fis_pi_ratiomeans", "Fis_uHe_ratiomeans",
    "AR"
  ),
  unique(PHASE2_delta_long$metric)
)
if (length(missing_m)>0) warning("PHASE2_delta_long missing metrics: ", paste(missing_m,collapse=","))


saveRDS(PHASE2_ar_inference,  file.path(out_root,"tables","PHASE2_ar_inference.rds"))
saveRDS(PHASE2_ar_emd_inference,  file.path(out_root,"tables","PHASE2_ar_emd_inference.rds"))
saveRDS(PHASE2_delta_long,        file.path(out_root,"tables","PHASE2_delta_long.rds"))


write.csv(PHASE2_ar_inference %>% dplyr::mutate(dplyr::across(where(is.numeric),~round(.,4))),
          file.path(out_root,"tables","summary","phase2","Phase2_AR_summary_rounded.csv"), row.names=FALSE)
write.csv(PHASE2_ar_emd_inference %>% dplyr::mutate(dplyr::across(where(is.numeric),~round(.,4))),
          file.path(out_root,"tables","summary","phase2","Phase2_AR_EMD_inference.csv"), row.names=FALSE)

for (strat in unique(PHASE2_he_inference$strategy))
  write.csv(PHASE2_he_inference %>% dplyr::filter(strategy==strat) %>%
              dplyr::mutate(dplyr::across(where(is.numeric),~round(.,4))),
            file.path(out_root,"tables","summary","phase2",
                      paste0("Phase2_He_",strat,"_rounded.csv")), row.names=FALSE)

for (strat in unique(PHASE2_ar_inference$strategy))
  write.csv(PHASE2_ar_inference %>% dplyr::filter(strategy==strat) %>%
              dplyr::mutate(dplyr::across(where(is.numeric),~round(.,4))),
            file.path(out_root,"tables","summary","phase2",
                      paste0("Phase2_AR_",strat,"_rounded.csv")), row.names=FALSE)





## ============================================================
## 2e — Rate of change table
## ============================================================

## He collection years: use het_popmap for PRE/POST assignment
het_time_df <- dplyr::bind_rows(lapply(names(species_data), function(spp) {
  species_data[[spp]]$het_popmap %>%
    dplyr::mutate(species = spp,
                  time    = ifelse(grepl("_PRE$", pop), "PRE", "POST")) %>%
    dplyr::select(id, species, time)
}))

## AR collection years: use ar_popmap for PRE/POST assignment
ar_time_df <- dplyr::bind_rows(lapply(names(species_data), function(spp) {
  species_data[[spp]]$ar_popmap %>%
    dplyr::mutate(species = spp,
                  time    = ifelse(grepl("_PRE$", pop), "PRE", "POST")) %>%
    dplyr::select(id, species, time)
}))

## Mean collection years per species x PRE/POST for He
rate_years_het <- ind_years %>%
  dplyr::inner_join(het_time_df, by = c("id", "species")) %>%
  dplyr::group_by(species, time) %>%
  dplyr::summarise(mean_year = mean(year, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = time, values_from = mean_year) %>%
  dplyr::mutate(years_elapsed = POST - PRE)

## Mean collection years per species x PRE/POST for AR
rate_years_ar <- ind_years %>%
  dplyr::inner_join(ar_time_df, by = c("id", "species")) %>%
  dplyr::group_by(species, time) %>%
  dplyr::summarise(mean_year = mean(year, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = time, values_from = mean_year) %>%
  dplyr::mutate(years_elapsed = POST - PRE)

## He rate of change
rate_he <- PHASE2_he_inference %>%
  dplyr::filter(strategy == "best_n") %>%
  dplyr::select(species, metric, obs_mean_delta, snp_strategy) %>%
  dplyr::left_join(rate_years_het %>% dplyr::select(species, years_elapsed),
                   by = "species") %>%
  dplyr::mutate(delta_per_year         = obs_mean_delta / years_elapsed,
                delta_per_year_rounded = round(delta_per_year, 6)) %>%
  dplyr::arrange(metric, species)



## AR rate of change
rate_ar <- PHASE2_ar_inference %>%
  dplyr::filter(strategy == "best_n", metric == "AR") %>%
  dplyr::select(species, metric, obs_mean_delta, snp_strategy) %>%
  dplyr::left_join(rate_years_ar %>% dplyr::select(species, years_elapsed),
                   by = "species") %>%
  dplyr::mutate(delta_per_year         = obs_mean_delta / years_elapsed,
                delta_per_year_rounded = round(delta_per_year, 6)) %>%
  dplyr::arrange(species)

write.csv(dplyr::bind_rows(rate_he, rate_ar),
          file.path(out_root, "tables", "summary", "rate_of_change_best_n.csv"),
          row.names = FALSE)

## Also save separately for inspection
write.csv(rate_years_het,
          file.path(out_root, "tables", "summary", "mean_collection_years_het.csv"),
          row.names = FALSE)
write.csv(rate_years_ar,
          file.path(out_root, "tables", "summary", "mean_collection_years_ar.csv"),
          row.names = FALSE)





###############################################################################
# Plotting-input bundle
# Phew, thats done. Now we can save the files needed for plotting script up next. 
# This creates one self-contained RDS file for the standalone plotting script.
###############################################################################

# Confirm that every object needed by the plotting script exists before saving.
required_plot_objects <- c(
  "species_info",
  "PHASE1_ar_long",
  "ind_years",
  "het_time_df",
  "ar_time_df",
  "PHASE1_obs_long",
  "PHASE2_delta_long",
  "PHASE2_he_inference",
  "PHASE2_ar_inference"
)

missing_plot_objects <- required_plot_objects[
  !vapply(required_plot_objects, exists, logical(1), inherits = TRUE)
]
if (length(missing_plot_objects) > 0) {
  stop(
    "Cannot create plotting bundle; missing object(s): ",
    paste(missing_plot_objects, collapse = ", ")
  )
}

# Collect the exact objects used by the plotting script into a named list.
# The names must match the required_bundle_objects vector in that script.
plotting_inputs <- list(
  species_info = species_info,
  PHASE1_ar_long = PHASE1_ar_long,
  ind_years = ind_years,
  het_time_df = het_time_df,
  ar_time_df = ar_time_df,
  PHASE1_obs_long = PHASE1_obs_long,
  PHASE2_he_inference = PHASE2_he_inference,
  PHASE2_delta_long = PHASE2_delta_long,
  PHASE2_ar_inference = PHASE2_ar_inference
)

# Use the genomic_diversity_analysis.R's existing out_root variable so the bundle is saved beside
# the other analysis tables. Change out_root here only if your genomic_diversity_analysis.R uses
# a different name for its output directory.
plot_bundle_dir <- file.path(out_root, "tables")
dir.create(plot_bundle_dir, recursive = TRUE, showWarnings = FALSE)

plot_bundle_path <- file.path(plot_bundle_dir, "plotting_inputs.rds")
saveRDS(plot_inputs, plot_bundle_path)

message("Saved standalone plotting inputs to: ", plot_bundle_path)

