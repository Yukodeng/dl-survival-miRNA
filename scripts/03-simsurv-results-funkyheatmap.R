############################################################
##  Funky-heatmap summary of C-index results 
############################################################
# DATE       NOTES
# 08OCT2025  Created script from script shared by Jian
# 09OCT2025  A few changes: 
#            1) remove nl-shiftquad condition
#            2) change ordering of normalization methods (raw,DESeq,TMM,TC,Med,UQ/QN)
#            3) relabel models as SSVM / SGB
#            4) figure out display of stratified models (Overlay?)
############################################################

rm(list = ls())

## ─── Packages ────────────────────────────────────────────

library(funkyheatmap)
library(tidyverse)
library(colorspace)
library(abind)
library(ggplot2)
library(glue)

N_train = 5000

## ─── Load pre-computed result objects ───────────────────────

all_results <- read.csv(file.path("results", "all_results_2026-v3.csv"), check.name=F)


# * Helper: return long tibble --------------------------- 

data <- all_results |> 
  filter(
    dataset == 'test',
    norm_type == "normNone",
    n_train == N_train
  ) |>
  mutate(model = gsub("stratified-", "", model)) |>
  mutate(
    Stratified = ifelse(stratified, '_strat', ''),
    Model = factor(model,
      levels = c("oracle-nl", "oracle-linear", "lasso", "sgb", "deepsurv-torch"),
      labels = c("Oracle", "Oracle (linear)", "LASSO", "SGB", "DeepSurv")
    ),
    Batch = factor(batch_type,
      levels = c('BE00Asso00', 'BE10Asso00', 'BE11Asso00'),
      labels = c('BE00', 'BE10', 'BE11')
    ),
    Normalization = gsub("norm", "", norm_type),
    Normalization = case_when(
      Normalization == "None"     ~ "Raw",
      Normalization == "DEseq"    ~ "DESeq",
      Normalization == "Med"      ~ "Median",
      Normalization == "Quantile" ~ "QN",
      TRUE  ~ Normalization
    ),
    Association = case_when(
      grepl("linear", data_type) ~ "Linear",
      grepl("quadratic", data_type) ~ "Quadratic",
      grepl("interaction", data_type) ~ "Interactions",
      grepl("sine", data_type) ~ "Sine"
    ),
    Signal = case_when(
      grepl("p5-2x", data_type) ~ "5 (2x)",
      grepl("p5", data_type) ~ "5",
      grepl("p10", data_type) ~ "10",
      grepl("p30", data_type) ~ "30"
    )
  ) |> 
  group_by(
    Batch, Normalization, Association, Signal, Stratified, Model, n_train
  ) |> 
  summarize(
    `C-index` = mean(cind, na.rm = T),
    min = min(cind, na.rm = T),
    max = max(cind, na.rm = T)
  ) |> 
  ungroup() |>
  select(
    N = n_train,
    Model,
    Batch,
    Normalization, 
    Stratified,
    Association,
    Signal, 
    `C-index`, min, max
  )



## ─── Prepare matrix for funkyheatmap ────────────────────

# * Ordering -----------------------

association_types <- c("Linear", "Quadratic", "Interactions", "Sine")
association_labels <- association_types #LETTERS[1:6]
survival_methods <- c("Oracle", "Oracle (linear)", "LASSO", "SGB", "DeepSurv") #,"RSF", "SSVM",
# normalizations <- c("Raw", "DESeq", "TMM", "TC", "Median", "UQ",  "QN")
# norm_strat = c(normalizations, paste0(normalizations, "_strat"))
signals <- c("5 (2x)", "5", "10", "30") 
signal_strat = c(signals, paste0(normalizations, "_strat"))


## ---- Test Stratified -----------------------------------------------

# prep_wide <- function(df, tag){
#    df |>  
#     mutate(
#       Association   = factor(Association, levels = association_types),
#       Normalization = factor(Normalization, levels = normalizations),
#       Model         = factor(Model, levels = survival_methods)
#     ) |>
#     unite("norm_assoc", Normalization, Association, sep="_") |>
#     mutate(norm_assoc = paste0(norm_assoc, "_", tag)) |>
#     select(Batch, Model, norm_assoc, `C-index`) |> View()
#     pivot_wider(names_from = norm_assoc, values_from = `C-index`)
# }

# wide_ns <- prep_wide(all_data |> filter(Stratified==""),       "NS")
# wide_st <- prep_wide(all_data |> filter(Stratified=="_strat"), "ST")

# Join NS/ST on Batch, Model and build unique row id + display label
all_wide <- data |> 
    mutate(
      Association = factor(Association, levels = association_types),
      Signals     = factor(paste0(Signal, Stratified), levels = signal_strat),
      Model       = factor(Model, levels = survival_methods)
    ) |> 
    unite("signal_assoc", Signals, Association, sep="_") |>
    select(Batch, Model, signal_assoc, `C-index`) |> 
    pivot_wider(names_from = signal_assoc, values_from = `C-index`) |> 
    # full_join(wide_ns, wide_st, by = c("Batch","Model")) |> 
    arrange(Batch, Model) |> 
    mutate(
      id = paste(Batch, Model, sep = " | "), .after = Model
    ) 



# ================== 2) Column metadata (NS circle, ST square) ==================
# Left label column
column_info <- tibble(
  id      = "Model",
  group   = "Association",
  name    = "",
  geom    = "text",
  palette = NA_character_
)

# Build two columns under each Association × Normalization: ..._NS and ..._ST
for (a in association_types) {
  for (n in signal_strat) {
    base <- paste(n, a, sep = "_")
    # NS
    column_info <- add_row(    # <-- non-stratified
      column_info,
      id       = base,
      group    = a,
      name     = gsub("_strat", "", n),
      geom     = "funkyrect",     
      palette  = tolower(a)
    )
    # # ST
    # column_info <- add_row(    # <-- stratified
    #   column_info,
    #   id       = paste0(base, "_ST"),
    #   group    = a,
    #   name     = n,  #paste0(n, "-ST"),
    #   geom     = "funkyrect",       
    #   palette  = tolower(a)
    # )
  }
}

column_groups <- tibble(
  group   = c("Association", association_types),
  level1  = c("Association", association_labels),
  palette = c(NA_character_, paste0(tolower(association_types), "_hdr"))
)



# ==========  Legend ==================================
# Association headers (unchanged)
anchor_hex <- c(
  "Linear"             = "#e1d0c7",
  # "Weak (linear)"      = "#dfdfdf",
  "Quadratic"          = "#ced6f9",
  "Interactions"       = "#f7cfae",
  "Sine"               = "#CFE4D0"
)

## 1 | DARKER anchors for DATA cells (≈ 35 % darker)
cell_anchor <- colorspace::darken(anchor_hex, 0.4)

## 2 | Gradient palettes (white → darker anchor), 6 steps
cell_palettes <- purrr::map(cell_anchor,
                            ~ colorRampPalette(c("#FFFFFF", .x))(6)) |>
  set_names(tolower(names(cell_anchor)))

## 3 | EVEN DARKER anchors for HEADERS (≈ 40 % darker)
header_anchor <- colorspace::darken(anchor_hex, 0.4)
header_palettes <- purrr::map(header_anchor, \(x) rep(x, 2)) |>
  set_names(paste0(tolower(names(header_anchor)), "_hdr"))

## 4 | Combine all palettes
palettes <- c(cell_palettes, header_palettes)

## 5 | Add an overall palette for legend display
palettes$funky_palette_grey <- RColorBrewer::brewer.pal(9, "Greys")[-1] |> rev()

## 5 | Add legend for stratification
palettes <- c(
  palettes,
  # a tiny categorical palette just to create a "Stratification" legend (shape cue)
  list(strata_pal = c(NS = "#B0B0B0", ST = "#B0B0B0"))
)



# ================== 3) Row grouping (batches) ==================
row_info <- all_wide |>
  transmute(
    id = id, 
    group = as.character(Batch),
    name  = Model,     # show only the model in the row label
    geom  = "text"
  )

row_groups <- tibble(
  group   = levels(factor(all_wide$Batch)),
  level1  = levels(factor(all_wide$Batch))
)


# ================== 4) Legends ================================
# C-index legend (continuous grey) + a shape legend for stratification
legends <-list(
  list(
    palette = "linear",
    enabled = F
  ),
  list(
    palette = "quadratic",
    enabled = F
  ),
  list(
    palette = "interactions",
    enabled = F
  ),
  list(
    palette = "sine",
    enabled = F
  ),
  list(
    palette = "funky_palette_grey",
    geom = "funkyrect",
    title = "C-index",
    enabled = TRUE,
    labels = c("0.5", "", "0.6", "", "0.7", "", "0.8", "", "0.9", "", "1")
  )#,

  # # two small “dummy” entries to show shapes for NS vs ST
  # list(
  #   palette = "strata_pal",
  #   title = "Stratification",
  #   geom = "funkyrect",
  #   labels = "Non-stratified"
  # ),
  # list(
  #   palette = "strata_pal", 
  #   title = "Stratification",
  #   geom = "funkyrect",
  #   labels = "Stratified"
  # )
)# |> unlist(recursive = FALSE)




# Make size columns (0.5 -> 0; 1.0 -> 1)
heatmap_data <- all_wide |> 
  mutate(Model = as.character(Model)) |> 
  select(-c(Batch))

### scale values to fit with range (0.5, 1)
for (col in colnames(heatmap_data)[!colnames(heatmap_data) %in% c('id',"Model","Batch")]) {
  heatmap_data[col] <- pmax(0, (heatmap_data[[col]] - 0.5)/0.5)
}


# ================== 5) Draw ==================


p <- funkyheatmap::funky_heatmap(
  data          = heatmap_data,
  column_info   = column_info,
  column_groups = column_groups,
  row_info      = row_info,
  row_groups    = row_groups,
  palettes      = palettes,
  legends       = legends,
  scale_column  = FALSE,
  add_abc       = FALSE,
  position_args = position_arguments(
    col_annot_angle = 60,
    col_annot_offset = 4,
    expand_xmax = 4
  ) 
)

p <- p + theme(
  text         = element_text(size = 7),
  axis.text.x  = element_text(size = 6, hjust = 1),
  axis.text.y  = element_text(size = 7, face = "bold")
)

svg(
  here::here("results", "plot", "2026", glue("funkyheatmap_wStrat_{N_train}.svg")), 
  width = 15, height = 10 <- 
)
print(p)
dev.off()
