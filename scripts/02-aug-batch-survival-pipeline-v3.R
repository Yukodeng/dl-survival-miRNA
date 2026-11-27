############################################################################# #
# Date      Note
# 24FEB2026 Run for new augmented data (300000) with 15 batches and partial constant BE
# 05MAR2026 Move survival simulation to separate script and generate all at once per asso type
#           Change to partition samples per train size and iter id to ensure non-overlap
#           Save results per experiment condition per iteration by appending to file
# 17AUG2026 Commented out lasso analysis to test on oracle models behavior 
#           i.e., ~0.5 test c-index for stratified models when non-linear associations
# 21AUG2026 Fixed stratified oracle model train set transformation function and reran results 
# 25SEP2026 Decided to discard nl-sine conditions d/t lack of real-world representation
############################################################################# #
library(ggsurvfit)
library(survival)
library(glmnet)
library(edgeR)
library(dplyr)
library(pec)
library(ggplot2)
library(cli)
library(nanoparquet)
library(preprocessCore)
options(preprocessCore.nthreads = 1)
options(stringsAsFactors = F)
Sys.setenv("RCPP_PARALLEL_BACKEND" = "single")

# Set working directory and load functions ----------------------------------
setwd("~/dl-survival-miRNA/")
set.seed(1234)

# ---- Load Raw Augmented Gene Counts --------------------------------------------
# [NOTE] First time: make sure to run script for simulating survial outcome
# source("scripts/simulate-survival-outcome.R")
sim.data = read_parquet(file.path("data", "simGeneExp_full_preprocessed.parquet"))  # raw data
g.names = read.csv("data/augmentation_miRNA_names_538.csv")$gene # gene names


# ---- Helper functions -------------------------------------------------
source(here::here("scripts", "utils", "norm.R"))
source(here::here("scripts", "utils", "utils.R"))


# -----------------------------------------------------------------------
# ---- Main function ----------------------------------------------------
# -----------------------------------------------------------------------
# N = 20000
# P = 538
# n_batch = 15
# test_size = 1000
# max_train_size = 10000
# train_sizes = c(100, 200, 500, 1000, 5000)
# splits_per_size = c(3, 5, 5, 5, 10)
# n_iter = 20
# sim.dataType = "nl-interaction"
# p = 30
# he_train = 0
# he_test = 0
# beta_sort_train = 0
# beta_sort_test = 0
# norm_type = 0
# rho_cutoff = 0.9
# plot_km = T
# save_surv_data = F
# save_gene_data = F
# run_analysis = T
# stratify = 1
# theta = 5
# save_beta = F
# save_results = F
# surv_folder = "sim_surv"
# results_file = "nl-interaction-oracle-rerun"
# date = NULL
sim.survdata <- function(
  sim.data,
  N = 20000, P = 538, n_batch = 15,
  test_size = 1000,
  max_train_size = 10000,
  train_sizes = c(100, 200, 500, 1000, 5000, 10000),
  splits_per_size = c(3, 5, 5, 5, 10, 10),
  n_iter = 20,
  sim.dataType = NULL, # "linear", "nl-quadratic"
  p = NULL,            # "5-2x", 5, 10, 30, "30-2x"
  he_train = 0,
  he_test = 0,
  beta_sort_train = 0,
  beta_sort_test = 0,
  norm_type = 0,
  rho_cutoff = 0.9,
  plot_km = F,
  save_surv_data = T,
  save_gene_data = T,
  run_analysis = T,
  stratify = 1,
  theta = 5,
  save_beta = T,
  save_results = T,
  surv_folder = "sim_surv",
  results_file = NULL,
  date = NULL
) {
  # get fixed chunk len per batch per iteration (max needed)
  max_train_per_batch <- ceiling(max_train_size / n_batch)

  # Check normalization type ---
  nm <- norm_map[[as.character(norm_type)]]
  if (is.null(nm)) stop("Unsupported norm_type: ", norm_type)

  # Code scenario name ---
  # e.g., "BE11Asso00_normTC" ({batchType}_norm{normType})
  convert_num_to_indicator <- function(x) case_when(x > 0 ~ 1, x == 0 ~ 0, x < 0 ~ -1)

  sort_train = convert_num_to_indicator(beta_sort_train)
  sort_test = convert_num_to_indicator(beta_sort_test)
  batchNormType <- glue::glue(
    "BE{he_train}{he_test}Asso{sort_train}{sort_test}_norm{nm$name}"
  )
  
  # Initialize results df and output directory
  sim.dataType.p <- glue::glue("{sim.dataType}-p{p}")

  results <- metric_log_init()
  if (run_analysis) {
    results.dir <- file.path("results", "models", batchNormType, sim.dataType.p, "cox")
    if (!save_results) out_dir <- NULL
    else {
      dir.create(results.dir, showWarnings = F, recursive = T)

      if (is.null(results_file)) {
        out_dir <- file.path(results.dir, glue::glue("model_results_all_{date}.csv"))
      } else {
        out_dir <- file.path(results.dir, results_file)
      }
    }
  }

  # Start Loop ----------------------------------------------------
  message(glue::glue("Starting simulation for {batchNormType}-{sim.dataType} (p={p})"))

  for (train_size in train_sizes) {
  # train_size = 200
    n_splits <- splits_per_size[which(train_sizes == train_size)]

    for (iter_i in seq_len(n_iter)) {
  # iter_i = 1
      message(paste0("Train size: ", train_size, " (Iteration ", iter_i, ")\n"))

      ## 1. Prepare data split ------------------------------------

      split <- extract_split_ids(train_size, test_size, iter_i, max_train_per_batch, n_batch, N)
      train.ids <- split[['train_idx']]
      test.ids <- split[['test_idx']]
      train_counts <- split[['train_counts']]
      test_counts <- split[['test_counts']]

      # Separate clean and batch-contaminated data
      ## [NOTE] latest attempt has clean data first, dirty data second!
      xtrue.train <- sim.data[train.ids, 1:P]
      xtrue.test <- sim.data[test.ids, 1:P]
      batch.train <- sim.data[train.ids, (P + 1):(2 * P)]
      batch.test <- sim.data[test.ids, (P + 1):(2 * P)]

      # Align marker ids in clean and BE data
      colnames(xtrue.train) <- colnames(xtrue.test) <- 
        colnames(batch.train) <- colnames(batch.test) <- g.names

      ## 2. Get simulated survival outcome ----------------------------

      surv.file <- file.path("data", surv_folder, glue::glue("simSurv_{sim.dataType.p}_full.csv"))
      surv.out <- read.csv(surv.file)

      t.train = surv.out[as.character(train.ids), 'time']
      t.test = surv.out[as.character(test.ids), 'time']
      status.train = surv.out[as.character(train.ids), 'status']
      status.test = surv.out[as.character(test.ids), 'status']

      # 3. Insert batch effects ----------------------------------------------

      batch.id.train = rep(1:n_batch, times = train_counts)
      batch.id.test = rep(1:n_batch, times = test_counts)
      batch.id.unique = seq_len(n_batch)
      # reset index
      rownames(xtrue.train) = rownames(batch.train) = 1:train_size #names(t.train) = names(status.train) = 1:train_size
      rownames(xtrue.test) = rownames(batch.test) = 1:test_size #names(t.test) = names(status.test ) = 1:test_size

      ### HE Train ------------
      id = id.new = seq_len(train_size)

      if (he_train == 0) {
        x.train.count = xtrue.train
        x.train = log(x.train.count + 0.5)
      } else {
        ### NOTE: extract batch on the natural log scale
        xtrue.train.log = log(xtrue.train + 0.5)
        batch.train.log = log(batch.train + 0.5)
        ### [update 7/16] scale batch effects by 1/2
        ### [update 2/24/26] changed to normal scale
        batch.obs = (batch.train.log - xtrue.train.log)

        ### [Per Andy 7/21/2025]
        ### The batch effects should be sorted for all genes
        ### at the same time to preserve the correlation structure of the batch effects across genes.
        ### You can calculate the median of the median batch effects across genes in each batch
        ### and then simply “hard” sort the medians across batches. There is no need for partial sorting at this stage.

        ## get per batch median
        batch.obs$batch_id = batch.id.train
        batch.order = cbind(
          Median = apply(
            batch.obs %>%
              group_by(batch_id) %>%
              summarise(across(everything(), median)) %>%
              select(-batch_id),
            1, median),
          batch_id = seq(1, n_batch)
        ) %>%
          as.data.frame() %>%
          arrange(desc(Median)) %>%
          pull(batch_id)

        batch.obs$batch_id = factor(batch.obs$batch_id, levels = batch.order)
        batch.obs.sorted = batch.obs[order(batch.obs$batch_id), ] %>%
          select(-batch_id)

        ## sort batch by survival time
        if (beta_sort_train != 0) {
          temp = exp(beta_sort_train * log(t.train))
          id2 = seq_len(train_size)
          id.new = rep(NA, train_size)

          for (i in 1:(train_size - 1)) {
            probs = temp / sum(temp)
            sel = rmultinom(1, 1, probs)
            id.new[i] = id2[sel == 1]
            id2 = id2[sel != 1]
            temp = temp[sel != 1]
          }
          id.new[train_size] = id[!(id %in% id.new)]

          # Sort batch effect
          ### [Per Andy 7/21/2025]
          ### Should be “batch.train.log = batch.obs.sorted+ xtrue.train.log[id.new,]”,
          ### i.e. it is the xtrue.train.log that needs to be partially sorted by id.new, but batch.obs.sorted.
          ### This is because in line 618 you sort t.train by id.new.
          batch.train.log = xtrue.train.log[id.new, ] + batch.obs.sorted
          batch.train = exp(as.data.frame(lapply(
            batch.train.log,
            cap_and_add_noise,
            cap = 19
          )))
        }

        # Final train data
        x.train.count = batch.train
        x.train = log(x.train.count + 0.5) # on natural log scale
      }

      ### HE Test -------------
      id.test = id.new.test = seq_len(test_size)

      if (he_test == 0) {
        x.test.count = xtrue.test
        x.test = log(x.test.count + 0.5)
      } else {
        xtrue.test.log = log(xtrue.test + 0.5)
        batch.test.log = log(batch.test + 0.5)
        batch.obs = (batch.test.log - xtrue.test.log)

        ## per batch median
        batch.obs$batch_id = batch.id.test
        batch.order = cbind(
          Median = apply(
            batch.obs %>%
              group_by(batch_id) %>%
              summarise(across(everything(), median)) %>%
              select(-batch_id),
            1, median),
          batch_id = seq(1, n_batch)
        ) %>%
          as.data.frame() %>%
          arrange(desc(Median)) %>%
          pull(batch_id)

        batch.obs$batch_id = factor(batch.obs$batch_id, levels = batch.order)
        batch.obs.sorted = batch.obs[order(batch.obs$batch_id), ] %>%
          select(-batch_id)

        ## Sort batch by survival time
        if (beta_sort_test != 0) {
          temp = exp(beta_sort_test * log(t.test))
          id2 = seq_len(test_size)
          id.new.test = rep(NA, test_size)

          for (i in 1:(test_size - 1)) {
            probs = temp / sum(temp)
            sel = rmultinom(1, 1, probs)
            id.new.test[i] = id2[sel == 1]
            id2 = id2[sel != 1]
            temp = temp[sel != 1]
          }
          id.new.test[test_size] = id.test[!(id.test %in% id.new.test)]

          # Sort batch effect
          batch.test.log = xtrue.test.log[id.new.test, ] + batch.obs.sorted
          batch.test = exp(as.data.frame(lapply(
            batch.test.log,
            cap_and_add_noise,
            cap = 19
          )))
        }

        # Final test data
        x.test.count = batch.test
        x.test = log(x.test.count + 0.5)
      }

      # 4. Normalization ---------------------------
      
      if (!nm$name %in% c('None', 'Quantile')) {
        train_fit <- nm$fun(raw = t(round(x.train.count)))
        test_fit <- nm$fun(raw = t(round(x.test.count)))

        sf_train <- train_fit$scalingFactor
        sf_test <- test_fit$scalingFactor

        x.train <- apply_sf_then_log(x.train.count, sf_train)
        x.test <- apply_sf_then_log(x.test.count, sf_test)
      } 
      if (nm$name == "Quantile") {
        # Quantile normalization
        x.train = t(preprocessCore::normalize.quantiles(t(x.train)))
        x_quantile = sort(x.train[1, ])

        x.test = t(apply(x.test, 1, function(u) {
          x_quantile[rank(u)]
        }))
      }
      colnames(x.train) <- colnames(x.test) <- g.names

      # 5. Save data ------------------------------

      ## ---- Final train and test data ----
      sim.train <- data.frame(
        batch_id = factor(batch.id.train),
        sample_idx = train.ids, # <-- save the selected indices used to generate this row
        time = t.train[id.new],
        status = status.train[id.new],
        # x.train,
        check.names = FALSE
      )
      sim.test <- data.frame(
        batch_id = factor(batch.id.test),
        sample_idx = test.ids, # <-- save test indices too
        time = t.test[id.new.test],
        status = status.test[id.new.test],
        # x.test,
        check.names = FALSE
      )
      tr_ev_rate <- sum(status.train) / train_size
      te_ev_rate <- sum(status.test) / test_size
      message(paste("Train event rate:", tr_ev_rate, " | ", "Test event rate:", te_ev_rate))

      ## ---- K-M plot of simulated train/test survival outcome ----
      if (plot_km) {
        plot_KM(df = rbind(
            sim.train %>% dplyr::mutate(type = 'Train'),
            sim.test %>% dplyr::mutate(type = 'Test')
        ))
      }

      ## ---- Save survival + batch id + sample id  ----
      if (save_surv_data) {
        # output directory        
        surv_dir <- file.path(
          "data", batchNormType, sim.dataType.p, paste0("train", train_size))
        dir.create(surv_dir, showWarnings = FALSE, recursive = TRUE) 

        # consistent file stem for this experiment
        file_stem <- glue::glue(
          "{batchNormType}_{sim.dataType.p}_train{train_size}_iter{iter_i}"
        ) 
        write.csv(
          sim.train |> dplyr::select(-batch_id),
          file.path(surv_dir, glue::glue("simSurv_train_{file_stem}.csv")),
          row.names = FALSE
        )
        write.csv(
          sim.test |> dplyr::select(-batch_id),
          file.path(surv_dir, glue::glue("simSurv_test_{file_stem}.csv")),
          row.names = FALSE
        )
      }
      ## ---- Save partitioned + normalized gene expression ----
      if (save_gene_data) {
        # output director
        gene_tr_dir = file.path('data', "gene_exp", batchNormType, glue::glue("train{train_size}"))
        gene_te_dir = file.path('data', "gene_exp", batchNormType)
        dir.create(gene_tr_dir, showWarnings = F, recursive = T)

        x_train_file = glue::glue("simGeneExp_train_{batchNormType}_train{train_size}_iter{iter_i}.parquet")
        x_test_file = glue::glue("simGeneExp_test_{batchNormType}_iter{iter_i}.parquet")
        x_train_file_path = file.path(gene_tr_dir, x_train_file)
        x_test_file_path = file.path(gene_te_dir, x_test_file)

        if (!file.exists(x_train_file_path)) {
          write_parquet(
            as.data.frame(cbind(x.train, batch_id = batch.id.train)),
            x_train_file_path)
        }
        if (!file.exists(x_test_file_path)) {
          write_parquet(
            as.data.frame(cbind(x.test, batch_id = batch.id.test)), 
            x_test_file_path)
        }
      }

      ## 6. Analysis --------------------------------------------------
      
      if (run_analysis) { 

        ## * ---- Pre-screen -------------------------------------
        means_train=colMeans(x.train)
        xcorr_train=cor(x.train)
        exclude_train=c()
        for(i in 1:ncol(x.train)){
          for(j in i:ncol(x.train)){
            if (is.na(xcorr_train[i,j])) next
            if(xcorr_train[i,j] > rho_cutoff & xcorr_train[i,j]!=1){
              exclude_train_1=ifelse(means_train[g.names==rownames(xcorr_train)[i]]>=means_train[g.names==colnames(xcorr_train)[j]],
                            colnames(xcorr_train)[j], rownames(xcorr_train)[i])
              exclude_train=c(exclude_train, exclude_train_1)
            }
          }
        }
        # [ADD 3/5/26] remove 0 variance markers (corr=NA)
        sd0 <- names(which(apply(x.train, 2, sd, na.rm=TRUE) == 0))
        if (length(sd0)!=0) {exclude_train=c(exclude_train, sd0)}
        if(length(unique(exclude_train))==0){
          x_train=x.train
        }else{
          x_train=x.train[,!(colnames(x.train) %in% unique(exclude_train))]
        }

        x_test = x.test

        # select true markers for oracle analysis (read from presaved beta values)
        beta.file <- if (grepl("main", sim.dataType))  {
          file.path("data", surv_folder, glue::glue("beta0-main-p{p}.csv"))
        } else {
          file.path("data", surv_folder, glue::glue("beta0-p{p}.csv"))
        }
        beta.terms <- read.csv(beta.file)[, 1]
        selected.geneid <- if (p!=0) unique(sub("_x_.*", "", beta.terms)) else c()
        interact.gene <- if (any(grepl("_x_", beta.terms))) {
          sub(".*_x_", "", grep("_x_", beta.terms, value = TRUE)[1])
        } else NULL

        exclude_true <- intersect(unique(exclude_train), selected.geneid)
        message(paste("\texcluded", length(unique(exclude_train)), "markers with corr >", rho_cutoff))
        # message(paste(unique(exclude_train), collapse = ", "))
        message(paste("\texcluded",length(exclude_true),"true markers:\n", paste(exclude_true, collapse = ", ")))

        x0_train = x.train[, selected.geneid]
        x0_test  = x.test[, selected.geneid]
        y_train  = sim.train[,c('time', 'status','batch_id')]
        y_test   = sim.test[ ,c('time', 'status', 'batch_id')]

        if (p != 0) {

          ## * ---- Oracle linear (non-strat) ----------------------            
          formula.str <- paste("Surv(time, status) ~", paste(colnames(x0_train), collapse = "+"))
          formula <- as.formula(formula.str)
          formula_s <- as.formula(paste(formula.str, "+ strata(batch_id)"))
          
          ### non-stratified train scores
          coxfit_o <- fit_coxph_safe(formula, x0_train, y_train)
          metrics_o_tr <- cox_metrics(x0_train, y_train, coxfit_o)

          ### non-stratified test scores
          beta_o <- summary(coxfit_o)$coefficient[, 1]
          coxfit_o_test <- fit_coxph_safe(formula, x0_test, y_test, beta_init = beta_o)
          metrics_o_te <- cox_metrics(x0_test, y_test, coxfit_o_test)

          ### [NEW 6/2026] stratified c-index
          coxfit_o_test_s <- fit_coxph_safe(formula_s, x0_test, y_test, beta_init = beta_o, stratify = 1)
          metrics_o_te_s <- cox_metrics(x0_test, y_test, coxfit_o_test_s, stratify = 1)

          ## * ---- Oracle nonlinear (optional) --------------------
          metrics_nl_tr   <- metrics_o_tr
          metrics_nl_te   <- metrics_o_te
          metrics_nl_te_s <- metrics_o_te_s
          beta_nl         <- beta_o

          if (!grepl("linear", sim.dataType)) {

            if (grepl('nl-interaction', sim.dataType)) {
              interact.gene <- switch(as.character(p),
                '5'    = 'hsa.miR.598.1',
                '5-2x' = 'hsa.miR.598.1',
                '10'   = 'hsa.miR.887.1',
                '30'   = 'hsa.miR.3117.1',
                '30-2x'= 'hsa.miR.3117.1'
              )
            }
            x0_t_train <- x0_transform(sim.dataType, x0_train, interact.gene)
            x0_t_test  <- x0_transform(sim.dataType, x0_test, interact.gene)

            ### non-strat train scores
            coxph_nl <- fit_coxph_safe(formula, x0_t_train, y_train)
            metrics_nl_tr <- cox_metrics(x0_t_train, y_train, coxph_nl)

            ### non-strat test scores
            beta_nl <- summary(coxph_nl)$coefficient[, 1]
            coxph_nl_test <- fit_coxph_safe(formula, x0_t_test, y_test, beta_init = beta_nl)
            metrics_nl_te <- cox_metrics(x0_t_test, y_test, coxph_nl_test)

            ### [NEW 6/2026] stratified test scores
            coxfit_nl_test_s <- fit_coxph_safe(formula_s, x0_t_test, y_test, beta_init = beta_nl, stratify = 1)
            metrics_nl_te_s <- cox_metrics(x0_t_test, y_test, coxfit_nl_test_s, stratify = 1)
          }
        } else {
          metrics_nl_tr   <- metrics_o_tr <- 
            metrics_nl_te   <- metrics_o_te <- 
            metrics_nl_te_s <- metrics_o_te_s <- 
            beta_nl         <- beta_o <- list(cindex = NA_real_, pred_dev = NA_real_, ibs = NA_real_)
        }

        ## * ---- Lasso (non-strat) ----------------------------------

        cv_l = cv.glmnet(
          as.matrix(x_train), # as.matrix(x_train[,lkhd_u >= lkhd_p_thres]),
          Surv(y_train$time, y_train$status),
          nfolds = n_splits,
          family = "cox",
          alpha = 1, # Lasso
          standardize = F
        )
        lambda_l = cv_l$lambda.min

        # Fit final lasso regression
        glmnet_l = glmnet(
          as.matrix(x_train), # as.matrix(x_train[,lkhd_u >= lkhd_p_thres]),
          Surv(y_train$time, y_train$status),
          family = "cox",
          alpha = 1,
          lambda = lambda_l,
          standardize = F
        )
        b_l_temp = as.vector(coef(glmnet_l))
        b_l_sel = b_l_temp[b_l_temp != 0]

        metrics_l_tr <- metrics_l_te <- metrics_l_te_s <- list(cindex = NA_real_, pred_dev = NA_real_, ibs = NA_real_)
        if (length(b_l_sel) > 0) {
          x_train_sel <- data.frame(x_train[, b_l_temp != 0, drop = FALSE])
          x_test_sel <- data.frame(x_test[, colnames(x_train_sel), drop = FALSE])

          formula_l.str <- glue::glue("Surv(time, status) ~ {paste(colnames(x_train_sel), collapse='+')}")
          formula_l <- as.formula(formula_l.str)
          formula_ls <- as.formula(paste(formula_l.str, "+ strata(batch_id)")) 

          ### non-strat train scores
          coxph_l <- fit_coxph_safe(formula_l, x_train_sel, y_train, beta_init = b_l_sel)
          metrics_l_tr <- cox_metrics(x_train_sel, y_train,coxph_l)

          ## non-strat test scores
          coxph_l_test <- fit_coxph_safe(formula_l, x_test_sel, y_test, beta_init = b_l_sel)
          metrics_l_te <- cox_metrics(x_test_sel, y_test, coxph_l_test)

          ### [NEW 6/2026] stratified c-index
          coxfit_l_test_s <- fit_coxph_safe(formula_ls, x_test_sel, y_test, beta_init = b_l_sel, stratify = 1)
          metrics_l_te_s <- cox_metrics(x_test_sel, y_test, coxfit_l_test_s, stratify = 1)
        }

        if (stratify) {

          if (p != 0) {

            ## * ---- Oracle linear (strat) --------------------------
            ### stratified trainc-index 
            coxph_os <- fit_coxph_safe(formula_s, x0_train, y_train, stratify = T)
            metrics_os_tr <- cox_metrics(x0_train, y_train, coxph_os, stratify = T)

            ### stratified test c-index
            beta_os <- summary(coxph_os)$coefficient[, 1]
            coxph_os_test <- fit_coxph_safe(formula_s, x0_test, y_test, beta_init=beta_os, stratify = 1)
            metrics_os_te <- cox_metrics(x0_test, y_test, coxph_os_test, stratify = T)

            ### [NEW 5/21/2026] non-stratified c-index 
            coxph_os_test_ns <- fit_coxph_safe(formula, x0_test, y_test, beta_init=beta_os, stratify = 0)
            metrics_os_te_ns <- cox_metrics(x0_test, y_test, coxph_os_test_ns, stratify = 0)

            ## * ---- Oracle nonlinear (strat) -------------------------
            
            metrics_nls_tr    <- metrics_os_tr
            metrics_nls_te    <- metrics_os_te
            metrics_nls_te_ns <- metrics_os_te_ns
            beta_nls          <- beta_os
            if (!grepl("linear", sim.dataType)) {

              ## stratified train c-index
              coxph_nls <- fit_coxph_safe(formula_s, x0_t_train, y_train, stratify = 1)
              metrics_nls_tr <- cox_metrics(x0_t_train, y_train, coxph_nls, stratify = 1)

              ### stratified test c-index 
              beta_nls <- summary(coxph_nls)$coefficient[, 1]
              coxph_nls_test <- fit_coxph_safe(formula_s, x0_t_test, y_test, beta_init = beta_nls, stratify = 1)
              metrics_nls_te <- cox_metrics(x0_t_test, y_test, coxph_nls_test, stratify = 1)

              ### [NEW 5/21/2026] non-stratified test c-index 
              coxph_nls_test_ns <- fit_coxph_safe(formula, x0_t_test, y_test, beta_init = beta_nls, stratify = 0)
              metrics_nls_te_ns <- cox_metrics(x0_t_test, y_test, coxph_nls_test_ns, stratify = 0)
            }
          } else {
            metrics_nls_tr      <- metrics_os_tr <- 
              metrics_nls_te    <- metrics_os_te <- 
              metrics_nls_te_ns <- metrics_os_te_ns <- 
              beta_nls          <- beta_os <- list(cindex = NA_real_, pred_dev = NA_real_, ibs = NA_real_)
          }

          ## * ---- LASSO (strat with manual CV) ----------------------

          folds <- caret::createMultiFolds(
            y_train$batch_id,
            k = n_splits,
            times = 1
          )
          cv_cindex = c()
          lasso_final = NULL
          for (j in seq_along(folds)) {
            fold_idx = folds[[j]]
            y_fold_train = y_train[fold_idx, ]
            y_fold_valid = y_train[-fold_idx, ]
            x_fold_train = x_train[fold_idx, ]
            x_fold_valid = x_train[-fold_idx, ]

            val_cindex <- tryCatch({# Attempt to fit glmnet Cox model
              lasso = glmnet(
                as.matrix(x_fold_train),
                stratifySurv(
                  Surv(y_fold_train$time, y_fold_train$status),
                  strata = y_fold_train$batch_id),
                family = 'cox',
                alpha = 1,
                nlambda = 20,
                standardize = F
              )
              if (is.null(lasso_final)) {lasso_final = lasso}
              val_preds = predict(lasso, newx = as.matrix(x_fold_valid), type = 'link')
              apply(val_preds, 2, function(x) {
                survcomp::concordance.index(x, y_fold_valid$time, y_fold_valid$status)$c.index
              })
            },
            error = function(e) {
              message(sprintf("⚠Fold %d failed: %s", j, e$message))
              rep(NA, 20) # same length as nlambda
            })
            cv_cindex = cbind(cv_cindex, val_cindex)
          }

          metrics_ls_tr <- metrics_ls_te <- metrics_ls_te_ns <-
            list(cindex = NA_real_, pred_dev = NA_real_, ibs = NA_real_) 
          
          if (!is.null(lasso_final) && any(colSums(!is.na(cv_cindex)) > 0)) {
          
            lambda_ls = lasso_final$lambda[which.max(rowMeans(cv_cindex, na.rm = T))]
            glmnet_ls = glmnet(
              as.matrix(x_train), # as.matrix(x_train[,lkhd_u >= lkhd_p_thres]),
              stratifySurv(
                Surv(y_train$time, y_train$status),
                y_train$batch_id),
              family = "cox",
              alpha = 1,
              lambda = lambda_ls,
              standardize = F
            )
            b_ls_temp = as.vector(coef(glmnet_ls))
            b_ls_sel = b_ls_temp[b_ls_temp != 0]

            if (length(b_ls_sel) > 0) {
              x_train_sel = data.frame(x_train[, b_ls_temp != 0, drop = FALSE])
              x_test_sel = data.frame(x_test[, colnames(x_train_sel), drop = FALSE])
              formula_ls.str <- glue::glue("Surv(time, status) ~ {paste(colnames(x_train_sel), collapse='+')}")
              formula_l <-  as.formula(formula_ls.str)
              formula_ls <- as.formula(paste(formula_ls.str, "+ strata(batch_id)"))

              coxph_ls <- fit_coxph_safe(formula_ls, x_train_sel, y_train, beta_init = b_ls_sel)
              metrics_ls_tr <- cox_metrics(x_train_sel, y_train, coxph_ls, stratify = 1)

              ### stratified test C-index
              coxph_ls_test <- fit_coxph_safe(formula_ls, x_test_sel, y_test, beta_init = b_ls_sel, stratify = 1)
              metrics_ls_te <- cox_metrics(x_test_sel, y_test,coxph_ls_test, stratify = 1)

              ### non-stratified test C-index
              coxph_ls_test_ns <- fit_coxph_safe(formula_l, x_test_sel, y_test, beta_init = b_ls_sel, stratify = 0)
              metrics_ls_te_ns <- cox_metrics(x_test_sel, y_test, coxph_ls_test_ns, stratify = 0)
            }
          } else {
            message("⚠All folds failed or no valid C-index values — setting lambda_min = NA")
            lambda_ls = NA
          }
        } # end of stratified analysis

        ## * ---- Save model results per iteration ------------
        results <- metric_log_add(results, batchNormType, sim.dataType.p, iter_i, train_size, tr_ev_rate, stratify=F, "oracle-linear", "train", metrics_ns=metrics_o_tr, out_dir=out_dir)
        results <- metric_log_add(results, batchNormType, sim.dataType.p, iter_i, train_size, te_ev_rate, stratify=F, "oracle-linear", "test", metrics_o_te_s, metrics_o_te, out_dir=out_dir)
        results <- metric_log_add(results, batchNormType, sim.dataType.p, iter_i, train_size, tr_ev_rate, stratify=F, "oracle-nl", "train", metrics_ns=metrics_nl_tr, out_dir=out_dir)
        results <- metric_log_add(results, batchNormType, sim.dataType.p, iter_i, train_size, te_ev_rate, stratify=F, "oracle-nl", "test", metrics_nl_te_s, metrics_nl_te, out_dir=out_dir)
        results <- metric_log_add(results, batchNormType, sim.dataType.p, iter_i, train_size, tr_ev_rate, stratify=F, "lasso", "train", metrics_ns=metrics_l_tr, lambda=lambda_l, out_dir=out_dir)
        results <- metric_log_add(results, batchNormType, sim.dataType.p, iter_i, train_size, te_ev_rate, stratify=F, "lasso", "test", metrics_l_te_s, metrics_l_te, lambda=lambda_l, out_dir=out_dir)
        if (stratify) {
          results <- metric_log_add(results, batchNormType, sim.dataType.p, iter_i, train_size, tr_ev_rate, stratify=T, "oracle-linear", "train", metrics_s=metrics_os_tr, out_dir=out_dir)
          results <- metric_log_add(results, batchNormType, sim.dataType.p, iter_i, train_size, te_ev_rate, stratify=T, "oracle-linear", "test", metrics_os_te, metrics_os_te_ns, out_dir=out_dir)
          results <- metric_log_add(results, batchNormType, sim.dataType.p, iter_i, train_size, tr_ev_rate, stratify=T, "oracle-nl", "train", metrics_s=metrics_nls_tr, out_dir=out_dir)
          results <- metric_log_add(results, batchNormType, sim.dataType.p, iter_i, train_size, te_ev_rate, stratify=T, "oracle-nl", "test", metrics_nls_te, metrics_nls_te_ns, out_dir=out_dir)
          results <- metric_log_add(results, batchNormType, sim.dataType.p, iter_i, train_size, tr_ev_rate, stratify=T, "lasso", "train", metrics_s=metrics_ls_tr, lambda=lambda_ls, out_dir=out_dir)
          results <- metric_log_add(results, batchNormType, sim.dataType.p, iter_i, train_size, te_ev_rate, stratify=T, "lasso", "test", metrics_ls_te, metrics_ls_te_ns, lambda=lambda_ls, out_dir=out_dir)
        }
        
        ## * ------- [TEMP] save lasso/oracle beta estimates ------- *
        if (save_beta) {
          beta_out_dir <- file.path(results.dir, "oracle_beta_hats.csv")
          beta_df <- bind_rows(
            c(model="oracle (linear)", stratified="non-stratified", n_train=train_size, iter=iter_i, lambda=NA, beta_o), 
            c(model="oracle", stratified="non-stratified", n_train=train_size, iter=iter_i, lambda=NA, beta_nl), 
          )
          if (stratify) {
            beta_df <- bind_rows(beta_df,
              c(model="oracle (linear)", stratified="stratified", n_train=train_size, iter=iter_i, lambda=NA, beta_os), 
              c(model="oracle", stratified="stratified", n_train=train_size, iter=iter_i, lambda=NA, beta_nls), 
            )
          }
          dir.create(dirname(beta_out_dir), showWarnings = FALSE, recursive = TRUE)
          write.table(
            beta_df, file = beta_out_dir, row.names = FALSE,
            col.names = !file.exists(beta_out_dir),  # write header only once
            append = file.exists(beta_out_dir),
            quote = FALSE, sep = "\t"
          )
        }
      } # end of run_analysis
    } # end of all iter for loop
  } # end of all subsets for loop

  return(results)
}


