# -----------------------------------------------------------------------
# ---- Helper functions -------------------------------------------------
# -----------------------------------------------------------------------

## --- Normalization map and implement tool ----
norm_map <- list(
  `0` = list(name = "None", fun = NULL),
  `1` = list(name = "TC", fun = norm.TC),
  `2` = list(name = "UQ", fun = norm.UQ),
  `3` = list(name = "TMM", fun = norm.TMM),
  `4` = list(name = "Quantile", fun = NULL),
  `5` = list(name = "DEseq", fun = norm.DESeq),
  `6` = list(name = "Med", fun = norm.med)
)

apply_sf_then_log <- function(x_count, sf) {
  x_count_norm <- t(t(x_count) / sf)
  log(x_count_norm + 0.5)
}


## Cap extremely large values ---------
## [update 6/12/2025] Cap each marker (on the log2 scale) by (max + 0.1*sd)
## estimated from the 108 real-world sarcoma samples; then add Gaussian noise
## to the log2-transformed counts with mean=0 and standard dev = 0.01*sd
cap_and_add_noise <- function(x, cap = 22.516867, sd = 4.039547) {
  x[x < 0] = 0 # Check if there's any negative values
  new_cap = cap + 0.1 * sd
  tryCatch(
    {
      xs = x[is.infinite(x) | (x > new_cap)]
      xs_hat = pmin(xs, new_cap + rnorm(length(xs), 0, 0.01 * sd))
      x[is.infinite(x) | (x > new_cap)] = xs_hat
      return(x)
    },
    error = function(e) {
      return(x)
    }
  )
}

## ---- Train and test set indexing -----------
alloc_counts <- function(n, n_batch, iter_i) {
  # Split n_total across batches: base or base+1, rotating which batches get +1 by iter_i
  batches <- seq_len(n_batch)
  base <- n %/% n_batch
  r <- n %% n_batch
  start <- (iter_i %% n_batch) + 1
  order <- c(batches[start:n_batch], batches[1:(start - 1)])
  plus_one <- order[seq_len(r)]

  setNames(base + as.integer(batches %in% plus_one), batches)
}

extract_split_ids <- function(train_size, test_size, iter_i, max_train_per_batch, n_batch = 15, N = 20000) {
  key <- paste0("train", train_size, "_iter", iter_i)

  max_test_per_batch <- ceiling(test_size / n_batch)
  chunk_len <- max_train_per_batch + max_test_per_batch
  train_counts <- alloc_counts(train_size, n_batch, iter_i)
  test_counts <- alloc_counts(test_size, n_batch, iter_i)

  start <- (iter_i - 1) * chunk_len + 1
  end <- iter_i * chunk_len
  test_start <- max_train_per_batch + 1
  train_idx <- integer(0)
  test_idx <- integer(0)

  for (b in 1:n_batch) {
    chunk <- ((b - 1) * N + start):((b - 1) * N + end)
    tr_take <- unname(train_counts[b])
    te_take <- unname(test_counts[b])
    
    # train: from front of chunk
    train_idx_b <- chunk[seq_len(tr_take)]
    # test: from fixed idx to avoid any overlap with train across train sizes
    test_idx_b <- chunk[test_start:(test_start + te_take - 1)]

    train_idx <- c(train_idx, train_idx_b)
    test_idx <- c(test_idx, test_idx_b)
  }
  list(
    key = key,
    train_idx = train_idx,
    test_idx = test_idx,
    train_counts = train_counts,
    test_counts = test_counts
  )
}


## ---- Transform dat to nonlinear form -----------

x0_transform <- function(sim.dataType, x0, interact.gene = NULL) {
  if (grepl("linear", sim.dataType)) { #%in% c('linear-moderate', 'linear-weak')) {
    return(NULL)
  }
    ## quadratic terms -------------------
  if (sim.dataType == 'nl-quadratic') {
    x0_t = apply(x0, 2, scale)^2 ## scale across 2=columns (genes)

    ## quadratic with intercept ----------
  } else if (sim.dataType == 'nl-shiftquad') {
    x0_scaled = apply(x0, 2, scale)
    c = apply(x0_scaled, 2, median)
    x0_t = sweep(x0_scaled, 2, c, "-")^2 # element-wise x0_tansformation

    ## interaction terms ----------------
  } else if (sim.dataType == 'nl-interaction') {
    x0_scaled = apply(x0, 2, scale)
    interact.gene.x = x0_scaled[, interact.gene]
    x0_t = sweep(x0_scaled, 1, interact.gene.x, FUN = "*")

    ## interaction + main effects ---------
  } else if (sim.dataType == 'nl-interaction-main') {
    x0_scaled = apply(x0, 2, scale)
    colnames(x0_scaled) = colnames(x0)
    x0_int = sweep(x0_scaled, 1, x0_scaled[, interact.gene], FUN = "*")
    colnames(x0_int) = paste0(colnames(x0), "_x_", interact.gene)
    x0_t = cbind(x0, x0_int)

    ## sine terms ----------------------
  } else if (sim.dataType == 'nl-sine') {
    x0_t = sin(x0)
  } else {
    stop("Unknown sim.dataType: ", sim.dataType)
  }
  return(as.data.frame(x0_t))
}

## ----- plot KM curves ------------------------------

plot_KM <- function(df) {
  fig <- survfit(
    Surv(time, status) ~ type,
    data = df,
    conf.type = "log-log") |>
    ggsurvfit() +
    labs(
      title = 'Survival',
      x = 'Time',
      y = 'Survival Probability'
    ) +
    coord_cartesian(ylim = c(0, 1)) +
    scale_y_continuous(breaks = seq(0, 1, by = 0.2)) +
    add_confidence_interval() +
    add_risktable() +
    add_quantile(y_value = 0.5, color = "gray50", linewidth = 0.75) +
    theme_bw()

  print(fig)
}

## ----- Fit CoxPH with ridge fallback and apply to test ----
fit_coxph_safe <- function(formula, X, y, beta_init = NULL, theta = NULL, stratify = 0) {
  df <- data.frame(cbind(X, y))
  X <- as.matrix(X)

  # Evaluate at fixed betas (test-time, or glmnet-ridge handoff)
  if (!is.null(beta_init)) {
    return(coxph(
      formula = formula, data = df, x = TRUE, y = TRUE,
      init = beta_init, control = coxph.control(iter.max = 0)
    ))
  }

  ridge_requested <- !is.null(theta)

  if (!ridge_requested) {
    fit <- tryCatch(
      coxph(formula = formula, data = df, x = TRUE, y = TRUE),
      warning = function(w) w, error = function(e) e
    )
    if (!(inherits(fit, "warning") || inherits(fit, "error"))) return(fit)
    th <- 1               # fallback shrinkage when the plain fit is unstable
  } else {
    th <- theta           # intentional ridge
  }

  rhs <- paste0("ridge(X, theta=", th, ")")
  if (stratify) rhs <- paste(rhs, "+ strata(batch_id)")
  f2 <- as.formula(paste("Surv(time, status) ~", rhs))
  coxph(formula = f2, data = df, x = TRUE, y = TRUE)
}

## ----- Evaluation functions ------------------------------

# [new 06/10/2026]
# partial log likelihood - one stratum
pll_one_group <- function(lph, duration, event) {
  df <- data.frame(
    duration = duration,
    event = event,
    lph = lph
  )
  df <- df[order(df$duration, decreasing = TRUE), ]
  df$partial_hazard <- exp(df$lph)
  df$cum_ph_raw <- cumsum(df$partial_hazard)

  # tie: all rows with same duration use the full risk-set denominator
  df$cum_ph <- ave(
    df$cum_ph_raw,
    df$duration,
    FUN = max
  )

  pll <- df$lph[df$event == 1] - log(df$cum_ph[df$event == 1])
  pll
}

partial_log_likelihood_ph <- function(
  log_risk,
  duration,
  event,
  batch_id = NULL,
  mean = TRUE
) {
  log_risk <- as.numeric(log_risk)
  duration <- as.numeric(duration)
  event <- as.integer(event)

  if (!(length(log_risk) == length(duration) && length(duration) == length(event))) {
    stop("log_risk, duration, and event must have the same length.")
  }

  if (is.null(batch_id)) {
    pll <- pll_one_group(log_risk, duration, event)

  } else {
    batch_id <- as.factor(batch_id)

    if (length(batch_id) != length(duration)) {
      stop("batch_id must have the same length as duration, event, log_risk.")
    }
    pll <- numeric(0)

    for (s in levels(batch_id)) {
      idx <- batch_id == s
      if (sum(event[idx] == 1, na.rm = T) == 0) next
      pll_s <- pll_one_group(
        lph = log_risk[idx],
        duration = duration[idx],
        event = event[idx]
      )
      pll <- c(pll, pll_s)
    }
  }
  
  if (length(pll) == 0) {
    return(if (mean) NA_real_ else numeric(0))
  }
  return(if (mean) mean(pll) else pll)
}


# Predictive deviance
get_predictive_deviance <- function(
  df,
  fit,
  time_col = "time",
  status_col = "status",
  batch_col = "batch_id",
  stratify = 0
) {

  log_risk <- predict(fit, newdata = df, type = "lp")
  duration <- df[[time_col]]
  event <- df[[status_col]] == 1
  batch_id <- if (stratify) df[[batch_col]] else NULL

  pll_mean <- partial_log_likelihood_ph(
    log_risk = log_risk,
    duration = duration,
    event = event,
    batch_id = batch_id,
    mean = TRUE
  )

  if (is.na(pll_mean)) return(NA_real_)
  
  return(-2 * pll_mean)
}

# Integrated brier score (IBS)
get_IBS_score <- function(
  df,
  fit,
  time_col = "time",
  status_col = "status",
  k_times = 20
) {
  stopifnot(is.data.frame(df))
  # stopifnot(all(
  #   all.vars(fit$formula) %in% names(df) | all.vars(fit$formula) %in% c("Surv")
  # ))
  # Time grids: k_times equally spaced points between the min and max EVENT times
  events <- df[[status_col]] == 1
  times <- seq(
    ceiling(min(df[events, time_col])),
    floor(max(df[events, time_col])),
    length.out = k_times
  )
  # Compute Brier curves and IBS (IPCW with KM for censoring)
  ibs <- tryCatch({
    pec <- pec(
        object = list('coxph' = fit),
        formula = f.pec, #fit$formula,
        data = df,
        times = times,
        exact = F,
        reference = F,
        cens.model = "cox",
        keep.matrix = F
      )
    as.numeric(crps(pec)) # CRPS to extract IBS
    
  }, error = function(e) {
    NA_real_
    #   pec(
    #     object = list('coxph' = fit),
    #     formula = Surv(time, status) ~ 1,
    #     data = df,
    #     times = times,
    #     exact = F,
    #     reference = F,
    #     cens.model = "marginal",
    #     keep.matrix = F
    # )
  })
  return(ibs)
}

cox_metrics <- function(X, y, fit, k_times = 20, stratify = 0, compute_ibs = TRUE) {
  cindex <- summary(fit)$concordance[1]
  ibs <- if (compute_ibs) {
    get_IBS_score(
      df = data.frame(cbind(X, y)),
      fit = fit,
      k_times = k_times
    )} else NA_real_
  pred_dev = get_predictive_deviance(
    df = data.frame(cbind(X, y)),
    fit = fit,
    stratify = stratify
  )
  list(cindex = cindex, pred_dev = pred_dev, ibs = ibs)
}

## ---- Save results ---------------------------------

metric_log_init <- function() {
  tibble::tibble(
    batch_type = character(), # "BEXXAssoxx"
    norm_type = character(),  # "normXX"
    data_type = character(),
    n_train = integer(),
    iter = integer(),
    event_rate = numeric(),
    stratified = logical(),  # True / False
    model = character(),     # "oracle-linear", "oracle-nl", "lasso"
    dataset = character(),   # "train" / "test"
    cind_s = numeric(),      # c-index
    cind_ns = numeric(),     # non-stratified c-index for stratified coxph regression; NA for non-stratified coxph
    pred_dev_s = numeric(),
    pred_dev_ns = numeric(),
    ibs_s = numeric(),       # integrated brier score
    ibs_ns = numeric(),      # non-stratified integrated brier score for stratified coxph; NA for non-stratified coxph
    lambda = numeric()       # NA unless lasso
  )
}

metric_log_add <- function(
  log,
  batchNormType, data_type, iter_i, train_size, ev_rate,
  stratify, model, dataset,
  metrics_s = list(cindex = NA_real_, pred_dev = NA_real_, ibs = NA_real_),
  metrics_ns = list(cindex = NA_real_, pred_dev = NA_real_, ibs = NA_real_),
  lambda = NA_real_,
  out_dir = NULL # provide meta results file path if want to append per iteration
) {
  parts = stringr::str_split(batchNormType, "_", simplify = T)
  new_row <- tibble::tibble(
      batch_type=parts[1], 
      norm_type=parts[2],
      data_type=data_type,
      n_train = train_size,
      iter = iter_i,
      event_rate = ev_rate,
      stratified = stratify,
      model, dataset,
      cind_s = metrics_s$cindex,
      cind_ns = metrics_ns$cindex,
      pred_dev_s = metrics_s$pred_dev,
      pred_dev_ns = metrics_ns$pred_dev,
      ibs_s = metrics_s$ibs,
      ibs_ns = metrics_ns$ibs,
      lambda
    )
  # append one line each function call
  if (!is.null(out_dir)) {
    dir.create(dirname(out_dir), showWarnings = FALSE, recursive = TRUE)
    write.table(
      new_row, file = out_dir, row.names = FALSE,
      col.names = !file.exists(out_dir),  # write header only once
      append = file.exists(out_dir),
      quote = FALSE, sep = "\t"
    )
  }
  dplyr::bind_rows(log, new_row)
}
