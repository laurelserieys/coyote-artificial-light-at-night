# =============================================================================
# RSF cross-validation
#
#   The cross-validation function is adapted from kfoldRSF() in the IndRSA
#   R package (Bastille-Rousseau & Wittemyer 2019; developed with Mathieu
#   Basille; https://github.com/BastilleRousseau/IndRSA, GPL >= 3), with
#   modifications for parallel processing, glmmTMB and bglmer models, and
#   fixed spline/polynomial bases across folds.
#
#  What is IDENTICAL to the original (given reproducible = TRUE):
#    * the data frame used (rows the model was fitted on)
#    * the test-set draw:   set.seed(i); sample(which(resp == 1), n_used / k)
#    * the refit:           update(mod, data = <training rows>)  — i.e. the
#                           original call is re-run with the same family,
#                           priors, control, nAGQ, offset, weights, etc.
#    * the prediction:      exp( model.matrix(terms(reg), full_data) %*% coef )
#                           using the TRAINING-fold spline knots carried by
#                           terms(reg)$predvars, exactly as the original does
#    * the jitter:          set.seed(i); jitter(predall)
#    * the binning:         nbins quantile bins on the available points,
#                           Spearman cor(1:nbins, table(int))
#    * the random draw:     set.seed(i); sample(which(resp == 0), n_used / k)
#    * the return value:    data.frame(kfold = c(obs, rand), type = ...)
#                           or a plain vector when random = FALSE
#
#  Deliberate differences (all extensions, none change the numbers):
#    * repetitions run in parallel (each repetition sets its own seed)
#    * a repetition whose refit fails yields NA instead of aborting the run
#    * glmmTMB models are accepted in addition to glm / (b)glmer
#    * `method`, `x`, `form_ls` (unused in the original) are dropped
#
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
#   hyp1 = linear; hyp2 = quadratic; hyp3 = spline (3 knots);
#   hyp3.2 = spline (2 knots)
#
# Outputs (written to OUTPUT_DIR):
#   <model>_kfold.rds           - raw per-repetition scores for each model
#   kfold_summary_running.csv   - summary table, updated after each model
#   kfold_summary_FINAL.csv     - final summary table (mean and SD of scores)
#   all_raw_kfold_results.rds   - list of raw results for all models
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

  library(lme4)
  library(blme)
  library(glmmTMB)
  library(foreach)
  library(doParallel)
  library(splines)


# File containing the fitted models and their datasets (see model_registry).
# Set to NULL if the objects are already loaded in the R session.
RSF_OBJECTS_FILE <- file.path("data", "rsf_models_and_data_StudyArea.RData")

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
lock_basis_terms <- function(expr, data, enclos) {
  if (!is.call(expr)) return(expr)
  
  fn <- deparse(expr[[1]])
  if (fn %in% c("bs", "ns", "poly", "splines::bs", "splines::ns", "stats::poly")) {
    basis <- eval(expr, data, enclos)
    return(makepredictcall(basis, expr))
  }
  
  for (j in seq_along(expr)[-1]) {
    expr[[j]] <- lock_basis_terms(expr[[j]], data, enclos)
  }
  expr
}

#' Summarize raw cross-validation scores for one model as a one-row data frame.
summarize_kfold <- function(raw, model_name, data_name, group, status) {
  obs  <- if (is.null(raw)) numeric(0) else raw$kfold[raw$type == "obs"]
  rand <- if (is.null(raw)) numeric(0) else raw$kfold[raw$type == "rand"]
  
  n_obs_ok  <- sum(!is.na(obs))
  n_rand_ok <- sum(!is.na(rand))
  if (!is.null(raw) && n_obs_ok == 0) status <- "ERROR_all_iterations_failed"
  
  safe_mean <- function(x) if (any(!is.na(x))) mean(x, na.rm = TRUE) else NA_real_
  safe_sd   <- function(x) if (sum(!is.na(x)) > 1) sd(x, na.rm = TRUE) else NA_real_
  
  data.frame(
    group             = group,
    model             = model_name,
    dataset           = data_name,
    obs_kfold_mean    = safe_mean(obs),
    obs_kfold_sd      = safe_sd(obs),
    rand_kfold_mean   = safe_mean(rand),
    rand_kfold_sd     = safe_sd(rand),
    n_obs_successful  = if (is.null(raw)) NA_integer_ else n_obs_ok,
    n_rand_successful = if (is.null(raw)) NA_integer_ else n_rand_ok,
    status            = status,
    stringsAsFactors  = FALSE
  )
}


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
kfold_rsf <- function(mod, data, k = 5, nrepet = 100, nbins = 10,
                      use_jitter = FALSE, random = TRUE,
                      method = "spearman", ncores = NULL) {
  
  if (!inherits(mod, c("glmerMod", "glmmTMB")))
    stop("Model of class 'glmerMod' (lme4/blme) or 'glmmTMB' expected.")
  
  is_tmb <- inherits(mod, "glmmTMB")
  if (is.null(ncores)) ncores <- max(1, parallel::detectCores() - 2)
  
  orig_formula <- formula(mod)
  resp <- all.vars(orig_formula)[1]
  dt   <- data
  
  cat("Model type:", if (is_tmb) "glmmTMB" else "bglmer/lme4", "\n")
  cat("Response variable:", resp, "\n")
  cat("Running on", ncores, "cores with", nrepet, "repetitions\n")
  
  # Prior weights: glmmTMB stores them in the model frame; lme4/blme
  # objects return them from weights(). Weights are attached only if they
  # align row-for-row with the data.
  w <- if (is_tmb) mod$frame[["(weights)"]] else weights(mod)
  if (!is.null(w)) {
    if (length(w) == nrow(dt)) {
      dt$weight <- w
    } else {
      warning("Model weights (n = ", length(w), ") do not match nrow(data) (n = ",
              nrow(dt), "); weights not taken from the model.")
    }
  }
  has_weights <- "weight" %in% names(dt)
  
  # Fix spline / polynomial bases to the full dataset, so the design matrix
  # used for prediction and every refit model share the same basis (and the
  # same coefficient names).
  fixed_formula <- as.formula(
    call("~", orig_formula[[2]],
         lock_basis_terms(orig_formula[[3]], dt, environment(orig_formula))),
    env = globalenv()
  )
  if (!identical(fixed_formula[[3]], orig_formula[[3]]))
    cat("Spline/polynomial bases fixed to the full dataset.\n")
  
  # Fixed-effects design matrix for all locations.
  mm_full  <- model.matrix(lme4::nobars(fixed_formula), data = dt)
  if (nrow(mm_full) != nrow(dt))
    stop("Data contain missing values in model covariates; supply complete cases.")
  fe_names <- colnames(mm_full)
  
  used_idx  <- which(dt[[resp]] == 1)
  avail_idx <- which(dt[[resp]] == 0)
  n_test    <- floor(length(used_idx) / k)
  
  cat("Data:", nrow(dt), "rows,", length(used_idx), "used,",
      length(avail_idx), "available\n")
  cat("Fitting models...\n")
  
  cl <- makeCluster(ncores)
  on.exit(stopCluster(cl), add = TRUE)
  registerDoParallel(cl)
  
  results <- foreach(
    i = seq_len(nrepet),
    .combine  = rbind,
    .packages = c("lme4", "blme", "glmmTMB", "splines"),
    .export   = c("fixed_formula", "mm_full", "fe_names", "has_weights",
                  "used_idx", "avail_idx", "is_tmb", "dt", "n_test",
                  "nbins", "use_jitter", "random", "method"),
    .errorhandling = "pass"
  ) %dopar% {
    
    tryCatch({
      # Hold out a random 1/k of used locations (seeded by repetition).
      set.seed(i)
      test_idx <- sample(used_idx, n_test)
      is_test  <- seq_len(nrow(dt)) %in% test_idx
      train_data <- dt[!is_test, ]
      
      # Refit the model to the training data.
      if (is_tmb) {
        reg <- if (has_weights) {
          glmmTMB::glmmTMB(fixed_formula, data = train_data,
                           family = binomial(link = "logit"),
                           weights = train_data$weight)
        } else {
          glmmTMB::glmmTMB(fixed_formula, data = train_data,
                           family = binomial(link = "logit"))
        }
        fe <- glmmTMB::fixef(reg)$cond
      } else {
        reg <- if (has_weights) {
          blme::bglmer(fixed_formula, data = train_data,
                       family = binomial(link = "logit"),
                       weights = train_data$weight)
        } else {
          blme::bglmer(fixed_formula, data = train_data,
                       family = binomial(link = "logit"))
        }
        fe <- lme4::fixef(reg)
      }
      
      # Align coefficients to the design matrix by name; terms not estimated
      # in the refit (e.g. a dropped factor level) are set to 0.
      fe_aligned <- setNames(rep(0, length(fe_names)), fe_names)
      common <- intersect(names(fe), fe_names)
      fe_aligned[common] <- fe[common]
      fe_aligned[is.na(fe_aligned)] <- 0
      
      # Relative selection score for every location.
      predall <- exp(as.numeric(mm_full %*% fe_aligned))
      if (use_jitter) {
        set.seed(i)
        predall <- base::jitter(predall)
      }
      
      # Equal-frequency bins defined by scores at available locations.
      quant <- quantile(predall[avail_idx],
                        probs = seq(0, 1, length.out = nbins + 1))
      quant[1] <- -Inf
      quant[length(quant)] <- Inf
      
      # Score: correlation between bin rank and count of held-out used points.
      bins_test <- factor(findInterval(predall[is_test], quant), levels = 1:nbins)
      kfold_i   <- cor(1:nbins, as.numeric(table(bins_test)), method = method)
      
      # Null benchmark: same score for a random sample of available points.
      rd_i <- NA_real_
      if (random) {
        set.seed(i)
        rd_idx  <- sample(avail_idx, n_test)
        bins_rd <- factor(findInterval(predall[rd_idx], quant), levels = 1:nbins)
        rd_i    <- cor(1:nbins, as.numeric(table(bins_rd)), method = method)
      }
      
      data.frame(iter = i, kfold = kfold_i, rd = rd_i,
                 err = NA_character_, stringsAsFactors = FALSE)
      
    }, error = function(e) {
      data.frame(iter = i, kfold = NA_real_, rd = NA_real_,
                 err = conditionMessage(e), stringsAsFactors = FALSE)
    })
  }
  
  cat("Done!\n")
  
  n_failed <- sum(is.na(results$kfold))
  if (n_failed > 0) {
    cat("Warning:", n_failed, "of", nrepet, "iterations failed\n")
    first_err <- results$err[!is.na(results$err)][1]
    if (!is.na(first_err)) cat("  Sample error message:", first_err, "\n")
  }
  
  out <- data.frame(kfold = results$kfold, type = "obs", stringsAsFactors = FALSE)
  if (random) {
    out <- rbind(out, data.frame(kfold = results$rd, type = "rand",
                                 stringsAsFactors = FALSE))
  }
  out
}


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
  rds_file   <- file.path(OUTPUT_DIR, paste0(mod_name, "_kfold.rds"))
  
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
            file.path(OUTPUT_DIR, "kfold_summary_running.csv"),
            row.names = FALSE)
}


# ---- 6. COMPILE AND SAVE FINAL OUTPUTS --------------------------------------

cat("\n========================================================\n")
cat("  All models complete:", format(Sys.time()), "\n")
cat("========================================================\n\n")

master_summary <- do.call(rbind, all_summary_rows)
rownames(master_summary) <- NULL

final_csv <- file.path(OUTPUT_DIR, "kfold_summary_FINAL.csv")
raw_rds   <- file.path(OUTPUT_DIR, "all_raw_kfold_results.rds")

write.csv(master_summary, final_csv, row.names = FALSE)
saveRDS(all_raw_results, raw_rds)

cat("Final summary CSV  :", final_csv, "\n")
cat("Raw results (.rds) :", raw_rds, "\n\n")
print(master_summary)

# Record package versions for reproducibility (written to the log).
print(sessionInfo())

sink()
close(log_con)