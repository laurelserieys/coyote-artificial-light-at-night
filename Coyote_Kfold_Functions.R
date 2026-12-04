# =============================================================================
# Coyote_Kfold_Functions.R
#
# Cross-validation helpers for the coyote ALAN resource selection analysis.
#
# Source this file before running Cross_Validation.R:
#     source("Coyote_Kfold_Functions.R")
#
# Provides:
#   lock_basis_terms()  fix spline / polynomial bases across folds
#   summarize_kfold()   tidy one k-fold run into a one-row summary
#   kfold_rsf()         repeated k-fold cross-validation of an RSF model
#
# -----------------------------------------------------------------------------
# LICENSING
#
#   kfold_rsf() is adapted from kfoldRSF() in the IndRSA package
#   (Bastille-Rousseau & Wittemyer 2019), which is licensed GPL (>= 3).
#   This repository is licensed GPL-3.0-or-later for that reason, so this
#   adaptation is distributed on the same terms as the original. See LICENSE.
# -----------------------------------------------------------------------------
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

library(lme4)
library(blme)
library(glmmTMB)
library(foreach)
library(doParallel)
library(splines)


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
# =============================================================================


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
