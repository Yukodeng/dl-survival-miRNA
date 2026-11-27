# ########################## Run Simulation ##################################
# DATE     NOTE
# ############################################################################
options(echo=TRUE) # NOTE: supply job array number 1-7
idx <- as.integer(Sys.getenv('SLURM_ARRAY_TASK_ID'))

# [NOTE] 3/5/26 for now leave out norm_type=2 (UQ)
## 4/6/26 for testing purpose also leave out norm type 3 (TMM) and 6 (Median)
# `0` = "None"
# `1` = "TC"
# `2` = "UQ"
# `3` = "TMM"
# `4` = "Quantile"
# `5` = "DEseq"
# `6` = "Med"
norm_type_list <- c(0,4,1,3,5)
norm_type <- norm_type_list[idx]

## 11/17/2026 - run for comparison null condition
dataType_list <- c("null-p0")
# dataType_vec <- c(
#   "linear",
#   "nl-quadratic",
#   "nl-interaction"#,
#   # "nl-sine" ## 9/25/2026 dropped condition
# )
# p_vec <- c("5-2x", 5, 10, 30, "30-2x")
# dataType_combs <- expand.grid(dataType_vec, p_vec, stringsAsFactors = FALSE)
# dataType_list <- paste(dataType_combs$Var1, dataType_combs$Var2, sep = "-p")

# Source main pipeline script for raw data
source('~/dl-survival-miRNA/scripts/02-aug-batch-survival-pipeline-v3.R')

surv_folder  <- "sim_surv"
results_file <- "model_results_final.csv"
date <- format(Sys.Date(), "%m%d%y")

## ###################### Test ###########################
df <- purrr::map(dataType_list,
  ~ sim.survdata(
    sim.dataType = stringr::str_split(.x, "-p")[[1]][1],
    p = stringr::str_split(.x, "-p")[[1]][2],
    sim.data = sim.data,
    train_sizes = c(100, 200, 500, 1000),
    splits_per_size = c(3, 5, 5, 5),
    n_iter = 20,
    he_train = 1,
    he_test = 1,
    beta_sort_train = 0.05,
    beta_sort_test = -0.05,
    norm_type = norm_type,
    plot_km = F,
    save_surv_data = T,
    save_gene_data = T,
    run_analysis = T,
    stratify = 1,
    save_beta = F,
    save_results = T,
    surv_folder = surv_folder,
    results_file = results_file,
    date = date
  )
)

# ## ############################# BE00Asso00 ###############################
# purrr::map(dataType_list,
#   ~ sim.survdata(
#     sim.dataType = stringr::str_split(.x, "-p")[[1]][1],
#     p = stringr::str_split(.x, "-p")[[1]][2],
#     sim.data = sim.data,
#     train_sizes = c(100, 200, 500, 1000, 5000), #10000),
#     splits_per_size = c(3, 5, 5, 5, 10),
#     n_iter = 20,
#     he_train = 0,
#     he_test = 0,
#     beta_sort_train = 0,
#     beta_sort_test = 0,
#     norm_type = norm_type,
#     plot_km = F,
#     save_surv_data = T,
#     save_gene_data = T,
#     run_analysis = F,
#     stratify = 1,
#     surv_folder = surv_folder,
#     results_file = results_file,
#     date = date
#   )
# )

# ## ############################# BE10Asso00 ###############################
# purrr::map(dataType_list,
#   ~ sim.survdata(
#     sim.dataType = stringr::str_split(.x, "-p")[[1]][1],
#     p = stringr::str_split(.x, "-p")[[1]][2],
#     sim.data = sim.data,
#     train_sizes = c(100, 200, 500, 1000, 5000), #10000),
#     splits_per_size = c(3, 5, 5, 5, 10),
#     n_iter = 20,
#     he_train = 1,
#     he_test = 0,
#     beta_sort_train = 0,
#     beta_sort_test = 0,
#     norm_type = norm_type,
#     plot_km = F,
#     save_surv_data = T,
#     save_gene_data = T,
#     run_analysis = T,
#     stratify = 1,
#     surv_folder = surv_folder,
#     results_file = results_file,
#     date = date
#   )
# )

# ## ############################# BE11Asso00 ###############################
# purrr::map(dataType_list,
#   ~ sim.survdata(
#     sim.dataType = stringr::str_split(.x, "-p")[[1]][1],
#     p = stringr::str_split(.x, "-p")[[1]][2],
#     sim.data = sim.data,
#     train_sizes = c(100, 200, 500, 1000, 5000), #10000),
#     splits_per_size = c(3, 5, 5, 5, 10),
#     n_iter = 20,
#     he_train = 1,
#     he_test = 1,
#     beta_sort_train = 0,
#     beta_sort_test = 0,
#     norm_type = norm_type,
#     plot_km = F,
#     save_surv_data = T,
#     save_gene_data = T,
#     run_analysis = T,
#     stratify = 1,
#     surv_folder = surv_folder,
#     results_file = results_file,
#     date = date
#   )
# )

# ## ################################# BE10Asso10 #####################################


# ## ################################# BE11Asso10 #####################################


# ## ################################# BE11Asso11 #####################################

