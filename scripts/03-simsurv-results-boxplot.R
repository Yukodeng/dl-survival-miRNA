############################################################################# #
# Plot Test C-index + Test Predictive Deviance at n_train = 500
#
# Score-selection rule (applied to BOTH metrics):
#   Group A  (oracle, oracle (linear), lasso, deepsurv  -> both _s and _ns exist)
#       BE00 / BE10 : non-stratified score (_ns) for models trained WITH and
#                     WITHOUT stratification
#       BE11        : trained non-stratified -> _ns ; trained stratified -> _s
#   Group B  (sgb, rsf, ssvm  -> only one score exists)
#       trained non-stratified -> _ns ; trained stratified -> _s
#
#   point   = median across iterations
#   whiskers= 25th-75th percentile (IQR)
#   colour  = model ; filled circle = non-stratified ; open triangle = stratified
############################################################################# #
library(glue)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggh4x)
library(patchwork)


## ---- organize model results ----
root_dir <- file.path('results', 'models')

batchTypes <- c("BE00Asso00", "BE10Asso00", "BE11Asso00", "BE10Asso10", "BE11Asso10", "BE11Asso01", "BE11Asso11", "BE11Asso1-1")
normTypes  <- c("None")#, "TC", "Quantile", 'DEseq')#, "TMM", "Quantile", "DEseq", "Med") 
batchNorm_combs <- expand.grid(batchTypes, normTypes, stringsAsFactors = FALSE)
batchType_folders <- paste(batchNorm_combs$Var1, batchNorm_combs$Var2, sep = "_norm")

dataType_vec <- c(
  "linear",
  "nl-quadratic",
  "nl-interaction"
)
p_vec <- c("5-2x", 5, 10, 30, "30-2x")#, 2, 60)
dataType_combs <- expand.grid(dataType_vec, p_vec, stringsAsFactors = FALSE)
dataType_folders <- paste(dataType_combs$Var1, dataType_combs$Var2, sep = "-p")
# dataType_folders <- c("null-p0")

# ---- find all CSVs under */cox_all/* within the selected batch folders ----

split_batch_norm_cols <- function(
  df, 
  key_col = "batch_type", 
  from_col = "norm_type", 
  to_cols = c("batch_type", "norm_type"), sep = "_") {
  
  if (!key_col %in% colnames(df)) {
    df |> 
      separate(get(from_col), into = to_cols, sep = sep, remove = T)
  } else {
    df
  }
}

load_results_from_path <- function(batchType, dataType, modelType, pattern="all", cols_rm, sep = "\t") {
  path = file.path(root_dir, batchType, dataType, modelType)
  f = list.files(path = path, pattern = pattern, full.names = T)
  f = f[!grepl("archive_*", f)]

  if (length(f)==0) {
    message(glue::glue("File not found in folder {path}"))
    NULL
  } else {
    f = f[length(f)]
    message(f)
    df <- read.csv(f, sep = sep)
    if (ncol(df)==1) {
      df <- read.csv(f, sep = setdiff(c("\t", ","), sep))
    }
    df <- df %>% select(all_of(colnames(.)[!colnames(.) %in% cols_rm]))

    split_batch_norm_cols(df)
  }

}

# ---- read all results ----

all_results_list <- list()

for (batchType in batchType_folders) {
  for (dataType in dataType_folders) {

    cox_df <- load_results_from_path(batchType, dataType, 'cox', pattern = "results_final", cols_rm = c("event_rate", "lambda", "ibs_s", "ibs_ns")) 

    ds_df <- load_results_from_path(batchType, dataType, 'deepsurv-torch', cols_rm = c("train_time", "X"), sep=",")
    ds_strat_df <- load_results_from_path(batchType, dataType, 'stratified-deepsurv-torch', cols_rm = c("train_time", "X"), sep="," )

    # sgb_df <- load_results_from_path(batchType, dataType, 'sgb', cols_rm = c("train_time", "cind_s"), sep=",")
    # sgb_strat_df <- load_results_from_path(batchType, dataType, 'stratified-sgb', cols_rm = c("train_time", "cind_s"), sep=",")

    if (all(sapply(
      list(
        cox_df,
        ds_df, ds_strat_df#, 
        # sgb_df, sgb_strat_df
      ), 
      is.null))
    ) next

    result_df <- rbind(
      cox_df,
      ds_df, ds_strat_df#, 
      # sgb_df, sgb_strat_df
    )
    
    if (length(result_df) != 0) {
      all_results_list[[length(all_results_list)+1]] <- result_df |> data.frame()
    }
  }
}

# ---- stack ----
all_results <- do.call(rbind, all_results_list)


# # ---- alternative: read in saved results file ------
# csv_path <- "results/results_with_assoc.csv" #results_oracle_ridge_lasso.csv" #"results/all_results_n500_2026-v3.csv"

out_dir  <- "results/plots"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 1. model family + group lookup --------------------------------------- #
fam_tbl <- tribble(
  ~model,                        ~family,             ~grp,
  # "oracle-nl-ridge",             "oracle (ridge)",    "A",
  # "oracle-linear-ridge",         "oracle (linear-rg)","A",
  "oracle-nl",                   "oracle",            "A",
  "oracle-linear",               "oracle (linear)",   "A",
  "lasso",                       "lasso",             "A",
  "deepsurv-torch",              "deepsurv",          "A",
  "stratified-deepsurv-torch",   "deepsurv",          "A"#,
  # "sgb",                         "sgb",              "B",
  # "stratified-sgb",              "sgb",              "B",
  # "rsf",                         "rsf",              "B",
  # "stratified-rsf",              "rsf",              "B",
  # "ssvm",                        "ssvm",             "B",
  # "stratified-ssvm",             "ssvm",             "B"
)

family_order <- c(
  "oracle",          #"oracle (ridge)", 
  "oracle (linear)", #"oracle (linear-rg)",
  "lasso", 
  "deepsurv"
  #"sgb", "rsf", "ssvm"
)

pal <- c(
  # "oracle (ridge)"  = "#9DBF3C",
  # "oracle (linear-rg)" ="#D6608E",
  "oracle"          = "#2CA089",
  "oracle (linear)" = "#E8804D",
  "lasso"           = "#7B7FC4",
  "deepsurv"        = "#9DBF3C"#,
  # "sgb"             = "#D6608E",
  # "rsf"             = "#8E6FB0",
  # "ssvm"            = "#C39A3E"
)

# ---- 2. load, select score per rule, aggregate ---------------------------- #
raw <- all_results |> #read.csv(csv_path, stringsAsFactors = FALSE) |>
  filter(dataset == "test") |>
  inner_join(fam_tbl, by = "model") |>
  mutate(be            = batch_type, #substr(batch_type, 1, 4),
         trained_strat = as.logical(stratified)) |>
  # collapse any duplicated re-runs to one row per experimental cell + iter
  distinct(data_type, be, n_train, model, trained_strat, iter, .keep_all = TRUE) |> 
  # --- defensive coercion (handles logical / character / factor / 0-1) --------
  mutate(trained_strat = tolower(as.character(stratified)) %in% c("true","t","1"))

# --- rule table: (group, batch, trained?) -> which score to use ------------
rule <- tidyr::expand_grid(
  grp = c("A","B"), be = c("BE00Asso00", "BE10Asso00", "BE11Asso00", "BE10Asso10",
                           "BE11Asso10", "BE11Asso01", "BE11Asso11", "BE11Asso1-1"),
  trained_strat = c(FALSE, TRUE)
) |>
  mutate(use = dplyr::case_when(
    grp == "A" & grepl("BE00|BE10", be)       ~ "ns",
    grp == "A" & grepl("BE11", be) &  trained_strat  ~ "s",
    grp == "A" & grepl("BE11", be) & !trained_strat  ~ "ns",
    grp == "B" &  trained_strat                 ~ "s",
    grp == "B" & !trained_strat                 ~ "ns"
  ))

# per-row chosen score (pre-aggregation) — keep for axis-limit calc
sel_long <- raw |>
  # filter(n_train != 5000) |> 
  select(data_type, be, n_train, family, grp, trained_strat,
         cind_s, cind_ns, pred_dev_s, pred_dev_ns) |>
  pivot_longer(c(cind_s, cind_ns, pred_dev_s, pred_dev_ns),
               names_to = c("metric", "score_type"),
               names_pattern = "(cind|pred_dev)_(s|ns)",
               values_to = "value") |>
  left_join(rule, by = c("grp", "be", "trained_strat")) |>
  filter(score_type == use, !is.na(value)) |>
  mutate(metric = dplyr::recode(metric, cind = "cindex"))

agg <- sel_long |>
  group_by(data_type, be, n_train, family, trained_strat, metric) |>
  summarise(med = median(value, na.rm = T),
            lo  = quantile(value, 0, na.rm = T),
            hi  = quantile(value, 1, na.rm = T),
            .groups = "drop") |>
  mutate(
    family     = factor(family, levels = family_order),
    be         = factor(be, levels = c("BE00Asso00", "BE10Asso00", "BE11Asso00", "BE10Asso10", 
                                       "BE11Asso10", "BE11Asso01", "BE11Asso11", "BE11Asso1-1")),
    Stratified = factor(ifelse(trained_strat, "Stratified", "Non-stratified"),
                        levels = c("Non-stratified", "Stratified"))
  )

# ---- 3. panel builder (one metric) ---------------------------------------- #
p_levels <- c("p5-2x", "p5", "p10", "p30", "p30-2x")

metric_panel <- function(d, metric_id, ylab, reverse = FALSE,
                         hline = NA_real_, ylim = NULL) {
  
  dd <- filter(d, metric == metric_id)
  g <- ggplot(dd, aes(x = family, y = med, colour = family,
                      shape = Stratified, group = Stratified)) +
    {if (!is.na(hline)) geom_hline(yintercept = hline,
                                   linetype = "dashed", colour = "grey65")} +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, colour = "grey62",
                  linewidth = 0.4, position = position_dodge(width = 0.7)) +
    geom_point(position = position_dodge(width = 0.7),
               size = 2, stroke = 0.9) +
    facet_nested(be ~ p_label + n_train) +
    scale_colour_manual(values = pal, drop = FALSE) +
    scale_shape_manual(values = c("Non-stratified" = 16, "Stratified" = 6)) +
    scale_y_continuous(limits = c(0.4, 1), breaks = seq(0.4, 1, by=0.1)) +
    labs(x = NULL, y = ylab, colour = "Model", shape = "Stratified") +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x       = element_blank(),
      axis.ticks.x      = element_blank(),
      panel.grid.minor  = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.spacing = unit(0, "lines"),
      strip.background  = element_rect(fill = "grey85", colour = "grey60"),
      legend.position   = "bottom"
    )
  if (reverse) g <- g + scale_y_reverse()
  if (!is.null(ylim)) g <- g + coord_cartesian(ylim = ylim)
  g
}

# ---- 4. build one figure per association type ----------------------------- #
specs <- list(
  # list(assoc = "sine",        prefix = "nl-sine",        title = "Sine"),
  # list(assoc = "null",        prefix = "null",           title = "Null")#,
  list(assoc = "linear",      prefix = "linear",         title = "Linear"),
  list(assoc = "quadratic",   prefix = "nl-quadratic",   title = "Quadratic"),
  list(assoc = "interaction", prefix = "nl-interaction", title = "Interaction")
)

# sp = specs[[1]]
for (sp in specs) {
  d <- agg |>
    filter(startsWith(data_type, paste0(sp$prefix, "-"))) |>
    mutate(
      p       = sub(paste0("^", sp$prefix, "-"), "", data_type),
      p       = factor(p, levels = p_levels),
      p_label = factor(
        recode(as.character(p),
              #  "p0"     = sprintf("%s (p=0)",       sp$title)#,
               "p5-2x"  = sprintf("%s (p=5; 2x)",   sp$title),
               "p5"     = sprintf("%s (p=5)",       sp$title),
               "p10"    = sprintf("%s (p=10)",      sp$title),
               "p30"    = sprintf("%s (p=30)",      sp$title),
               "p30-2x" = sprintf("%s (p=30; 2x)",  sp$title)
              ),
        levels = sprintf(c(#"%s (p=0)"#,
                           "%s (p=5; 2x)", "%s (p=5)", "%s (p=10)", "%s (p=30)", "%s (p=30; 2x)"
                          ), sp$title)
      )
    )
  # robust y-limits
  ci_lo   <- max(0.30, floor(quantile(d$med[d$metric == "cindex"], 0.005, na.rm = TRUE) * 20) / 20)
  dev_cap <- ceiling(quantile(
    sel_long$value[sel_long$metric == "pred_dev" & startsWith(sel_long$data_type, paste0(sp$prefix, "-"))],
    0.97, na.rm = TRUE)/ 5) * 5
  
  p_ci <- metric_panel(d, "cindex", "Test C-index",
                       hline = 0.5, ylim = c(ci_lo, 0.97))
  p_dev <- metric_panel(d, "pred_dev", "Test Predictive Deviance",
                        reverse = TRUE, ylim = c(0, dev_cap))

  fig <- (p_ci) + # / p_dev) +
    plot_layout(guides = "collect") +
    plot_annotation(
      title   = sprintf("Simulation results for %s associations (No Normalization)",
                        sp$assoc),
      caption = "Point = median across iterations; whiskers = 25th-75th percentile (IQR).",
      theme   = theme(plot.title = element_text(size = 15, face = "plain"))
    ) &
    theme(legend.position = "bottom") &
    guides(
      colour = guide_legend(override.aes = list(shape = 16), order = 1),
      shape  = guide_legend(override.aes = list(colour = "grey20"), order = 2)
    )
  
  
  ggsave(file.path(out_dir, sprintf("scatterplot_results_%s_oracle_lasso_dl.png", sp$assoc)),
          fig, width = 22, height = 15, dpi = 600, bg = "white")
  # ggsave(file.path(out_dir, sprintf("scatterplot_results_%s_n500.png", sp$assoc)),
  #        fig, width = 15, height = 13, dpi = 600, bg = "white")

  message("wrote ", sp$assoc, " | dev cap = ", dev_cap)
}
t