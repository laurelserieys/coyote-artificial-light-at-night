# =============================================================================
# Cross_Validation.R
#
#   k-fold cross-validation of the selected RSF models.
#
# Pipeline stage: 6. Cross-validation  (see README.md for run order)
#
# Data are archived separately; see README.md for the Dryad DOI and
# Expected_Data_Layout.md for the directory structure these paths assume.
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(lme4)
library(blme)
library(glmmTMB)
library(foreach)
library(doParallel)
library(splines)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
source("Coyote_Kfold_Functions.R")
# =============================================================================
# Cross-validation functions and their IndRSA attribution:
#   see Coyote_Kfold_Functions.R
# Purpose:
#   Evaluate the predictive performance of fitted resource selection function
#   (RSF) models using repeated k-fold cross-validation (Boyce et al. 2002;
#   Suraci et al. 2025). RSFs are mixed-effects logistic regressions of used
#   (1) vs. available (0) locations.
#
#   For each model, in each of N_REPEAT repetitions:
#     1. A random 1/K of the used locations is held out as a test set.
#     2. The model is refit to the remaining (training) data.
#     3. Relative selection scores, exp(X * beta), are predicted for all
#        locations. Scores at available locations define N_BINS
#        equal-frequency bins.
#     4. Held-out used locations are assigned to bins, and the Spearman rank
#        correlation between bin rank and the number of test locations per
#        bin is calculated. High values indicate that used locations fall
#        disproportionately in bins of high predicted selection.
#     5. Optionally, the same statistic is calculated for a random sample of
#        available locations as a null benchmark.
#
#   Spline (bs, ns) and orthogonal polynomial (poly) terms are fixed to their
#   full-dataset basis (knots and polynomial coefficients) before refitting,
#   so predictions from every training fold use the same basis.
#
# Inputs:
#   Fitted models (lme4 glmer / blme bglmer, or glmmTMB) and the data frames
#   they were fit to, loaded into the R session as named objects (see
#   RSF_OBJECTS_FILE and model_registry below). Each data frame must contain
#   the 0/1 response, all model covariates with no missing values, and, if
#   the model was weighted, the same weights used in the original fit.
#
# Model naming:
#   hyp1 = linear; hyp2 = quadratic; hyp3 = spline (4 knots, df = 3);
#   hyp3.2 = spline (3 knots, df = 2)
#
# Outputs (written to OUTPUT_DIR):
#   <model>Kfold.rds           - raw per-repetition scores for each model
#   Kfold_Summary_Running.csv   - summary table, updated after each model
#   Kfold_Summary_Final.csv     - final summary table (mean and SD of scores)
#   All_Raw_Kfold_Results.rds   - list of raw results for all models
#   kfold_run_log.txt           - log of the run
#
# Requirements:
#   R (>= 4.1), lme4, blme, glmmTMB, foreach, doParallel, splines
#
# References:
#   Boyce, M.S., Vernier, P.R., Nielsen, S.E., & Schmiegelow, F.K.A. (2002).
#     Evaluating resource selection functions. Ecological Modelling,
#     157, 281-300.
#   Bastille-Rousseau, G., & Wittemyer, G. (2019). Leveraging
#     multidimensional heterogeneity in resource selection to define
#     movement tactics of animals. Ecology Letters, 22, 1417-1427.
#
# Author:  Laurel Serieys (lekserieys@gmail.com)
# Note:    Code was refactored and documented with assistance from
#          Claude (Anthropic), an AI assistant. All analytical decisions,
#          parameter values, and validation are the author's.
# =============================================================================


# ---- 1. SETUP ---------------------------------------------------------------


# File containing the fitted models and their datasets (see model_registry).
# Set to NULL if the objects are already loaded in the R session.
RSF_OBJECTS_FILE <- file.path("data", "RSF_Models_And_Data_StudyArea.RData")

OUTPUT_DIR <- file.path("output", "kfold_results")

# Cross-validation settings.
K_FOLDS          <- 5           # 1/K of used locations held out per repetition
N_REPEAT         <- 100         # number of repetitions per model
N_BINS           <- 10          # number of equal-frequency bins
USE_JITTER       <- FALSE       # add small noise to scores to break ties
RANDOM_BENCHMARK <- TRUE        # also score random available locations
COR_METHOD       <- "spearman"  # correlation method (Boyce et al. 2002)
N_CORES          <- NULL        # NULL = all available cores minus 2

if (!is.null(RSF_OBJECTS_FILE)) load(RSF_OBJECTS_FILE)

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)


# ---- 2. MODEL REGISTRY ------------------------------------------------------
# One row per model: the name of the fitted model object, the name of the
# data frame it was fit to, and a group label used in the summary table.

model_registry <- as.data.frame(matrix(c(
  # model_name             data_name                    group
  "Atl_adult_hyp3",        "Atl_adult_rsf_data",        "Atl_Adults",
  "Atl_subadult_hyp3",     "Atl_subadult_rsf_data",     "Atl_Subadults",
  "Chicago_adult_hyp2",    "Chicago_adult_rsf_data",    "Chicago_Adults",
  "Chicago_subadult_hyp2", "Chicago_subadult_rsf_data", "Chicago_Subadults",
  "Denv_adult_hyp3",       "Denv_adult_rsf_data",       "Denver_Adults",
  "Denv_subadult_hyp3",    "Denv_subadult_rsf_data",    "Denver_Subadults",
  "Ed_adult_hyp3.2",       "Ed_adult_rsf_data",         "Ed_Adults",
  "Ed_subadult_hyp3",      "Ed_subadult_rsf_data",      "Ed_Subadults",
  "GA_SC_adult_hyp3",      "GA_SC_adult_rsf_data",      "GA_SC_Adults",
  "GA_SC_subadult_hyp3",   "GA_SC_subadult_rsf_data",   "GA_SC_Subadults",
  "LA_adult_hyp3",         "LA_adult_rsf_data",         "LA_Adults",
  "LA_subadult_hyp3.2",    "LA_subadult_rsf_data",      "LA_Subadults",
  "OH_adult_hyp1",         "OH_adult_rsf_data",         "Ohio_Adults",
  "OH_subadult_hyp3",      "OH_subadult_rsf_data",      "Ohio_Subadults",
  "PEC_adult_hyp3",        "PEC_adult_rsf_data",        "PEC_Adults",
  "PEC_subadult_hyp3.2",   "PEC_subadult_rsf_data",     "PEC_Subadults"
), ncol = 3, byrow = TRUE,
dimnames = list(NULL, c("model_name", "data_name", "group"))),
stringsAsFactors = FALSE)

stopifnot(!anyDuplicated(model_registry$model_name))


# ---- 3. HELPER FUNCTIONS ----------------------------------------------------

#' Replace data-dependent basis terms (bs, ns, poly) in a formula expression
#' with equivalent calls whose knots / polynomial coefficients are fixed to
#' the values computed from the full dataset.
# lock_basis_terms() now lives in Coyote_Kfold_Functions.R

#' Summarize raw cross-validation scores for one model as a one-row data frame.
# summarize_kfold() now lives in Coyote_Kfold_Functions.R


# ---- 4. CROSS-VALIDATION FUNCTION -------------------------------------------

#' Repeated k-fold cross-validation of a fitted RSF model, run in parallel.
#'
#' @param mod        fitted model (glmerMod / bglmerMod, or glmmTMB)
#' @param data       data frame the model was fit to
#' @param k          number of folds (1/k of used locations held out)
#' @param nrepet     number of repetitions
#' @param nbins      number of equal-frequency bins
#' @param use_jitter add small noise to predicted scores to break ties
#' @param random     also compute the random-available benchmark
#' @param method     correlation method passed to cor()
#' @param ncores     number of cores; NULL = all available minus 2
#' @return data frame with columns kfold (score) and type ("obs" / "rand")
# kfold_rsf() now lives in Coyote_Kfold_Functions.R


# ---- 5. RUN CROSS-VALIDATION FOR ALL MODELS ---------------------------------
# Raw results for each model are saved as soon as that model finishes. On a
# re-run, models with an existing results file are loaded rather than refit,
# so an interrupted run can be resumed. Delete a model's .rds file to force
# it to be re-run.

log_con <- file(file.path(OUTPUT_DIR, "kfold_run_log.txt"), open = "wt")
sink(log_con, split = TRUE)  # copy console output to the log file

cat("========================================================\n")
cat("  RSF cross-validation run started:", format(Sys.time()), "\n")
cat("  Models to process:", nrow(model_registry), "\n")
cat("========================================================\n\n")

all_raw_results  <- list()
all_summary_rows <- list()

for (i in seq_len(nrow(model_registry))) {
  
  mod_name   <- model_registry$model_name[i]
  data_name  <- model_registry$data_name[i]
  group_name <- model_registry$group[i]
  rds_file   <- file.path(OUTPUT_DIR, paste0(mod_name, "Kfold.rds"))
  
  cat("--------------------------------------------------------\n")
  cat(sprintf("[%d / %d]  Model : %s\n", i, nrow(model_registry), mod_name))
  cat(sprintf("          Data  : %s\n", data_name))
  cat(sprintf("          Time  : %s\n", format(Sys.time())))
  
  if (file.exists(rds_file)) {
    cat("  -> Already complete. Loading saved results.\n")
    raw    <- readRDS(rds_file)
    status <- "loaded_from_cache"
    
  } else {
    mod_obj  <- get0(mod_name,  envir = .GlobalEnv)
    data_obj <- get0(data_name, envir = .GlobalEnv)
    raw <- NULL
    
    if (is.null(mod_obj)) {
      cat(sprintf("  !! ERROR: model object '%s' not found. Skipping.\n", mod_name))
      status <- "ERROR_model_not_found"
      
    } else if (is.null(data_obj)) {
      cat(sprintf("  !! ERROR: dataset '%s' not found. Skipping.\n", data_name))
      status <- "ERROR_data_not_found"
      
    } else {
      raw <- tryCatch(
        kfold_rsf(mod        = mod_obj,
                  data       = data_obj,
                  k          = K_FOLDS,
                  nrepet     = N_REPEAT,
                  nbins      = N_BINS,
                  use_jitter = USE_JITTER,
                  random     = RANDOM_BENCHMARK,
                  method     = COR_METHOD,
                  ncores     = N_CORES),
        error = function(e) {
          cat("  !! FATAL ERROR during cross-validation:", conditionMessage(e), "\n")
          NULL
        }
      )
      
      if (is.null(raw)) {
        status <- "ERROR_kfold_failed"
      } else {
        saveRDS(raw, rds_file)  # failed runs are not cached, so they re-run next time
        status <- "completed"
        cat(sprintf("  -> Saved to %s\n", rds_file))
      }
    }
  }
  
  all_raw_results[[mod_name]] <- raw
  summary_row <- summarize_kfold(raw, mod_name, data_name, group_name, status)
  all_summary_rows[[mod_name]] <- summary_row
  
  if (summary_row$status %in% c("completed", "loaded_from_cache")) {
    cat(sprintf("  -> obs  kfold: mean = %.4f, SD = %.4f  (n = %d successful)\n",
                summary_row$obs_kfold_mean, summary_row$obs_kfold_sd,
                summary_row$n_obs_successful))
    cat(sprintf("  -> rand kfold: mean = %.4f, SD = %.4f  (n = %d successful)\n",
                summary_row$rand_kfold_mean, summary_row$rand_kfold_sd,
                summary_row$n_rand_successful))
  }
  
  # Rewrite the running summary after every model, so progress is never lost.
  write.csv(do.call(rbind, all_summary_rows),
            file.path(OUTPUT_DIR, "Kfold_Summary_Running.csv"),
            row.names = FALSE)
}


# ---- 6. COMPILE AND SAVE FINAL OUTPUTS --------------------------------------

cat("\n========================================================\n")
cat("  All models complete:", format(Sys.time()), "\n")
cat("========================================================\n\n")

master_summary <- do.call(rbind, all_summary_rows)
rownames(master_summary) <- NULL

final_csv <- file.path(OUTPUT_DIR, "Kfold_Summary_Final.csv")
raw_rds   <- file.path(OUTPUT_DIR, "All_Raw_Kfold_Results.rds")

write.csv(master_summary, final_csv, row.names = FALSE)
saveRDS(all_raw_results, raw_rds)

cat("Final summary CSV  :", final_csv, "\n")
cat("Raw results (.rds) :", raw_rds, "\n\n")
print(master_summary)

# Record package versions for reproducibility (written to the log).
print(sessionInfo())

sink()
close(log_con)
