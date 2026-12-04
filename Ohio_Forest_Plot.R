# =============================================================================
# Ohio_Forest_Plot.R
#
#   Render the coefficient forest plot for this study area.
#
# Study area    : Ohio
# Pipeline stage: 8. Forest plots  (see README.md for run order)
#
# Data are archived separately; see README.md for the Dryad DOI and
# Expected_Data_Layout.md for the directory structure these paths assume.
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Packages ----------------------------------------------------------------
library(tidyverse)
library(patchwork)
library(broom.mixed)
library(glmmTMB)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
###### Creating Forest Plot ########

#Load data
load(file.path(data_root, "Coyote_RSF_Rdata_Files", "Ohio", "Ohio_Adult_Hyp1.rdata"))
load(file.path(data_root, "Coyote_RSF_Rdata_Files", "Ohio", "Ohio_Subadult_Hyp3.2.rdata"))

# NOTE: Models are fit with glmmTMB().
#       Adult    ALAN effect = OH_adult_hyp1      (linear term)
#       Subadult ALAN effect = OH_subadult_hyp3.2 (natural spline, 3 knots, df = 2)
#
#       HOW ALAN IS HANDLED
#       A linear ALAN term is ONE interpretable coefficient, so it is kept and
#       labelled "ALAN (linear)". A spline (or quadratic) ALAN term is several
#       basis columns with no single interpretable effect, so ALL of its
#       radiance columns are dropped — the shape is shown in the companion
#       effect plot instead. Which case applies is DETECTED from each model's
#       coefficient names rather than set by hand, because a hand-set flag that
#       disagrees with the loaded model silently plots spline basis
#       coefficients (which run to several units and blow out the x-axis) while
#       hiding the real linear effect.

# ── Colour palette ───────────────────────────────────────────────────────────
col_subadult <- "#3D737A"   # teal
col_adult    <- "#7A3D5D"   # purple

# ── What is actually in each model ───────────────────────────────────────────
names(fixef(OH_adult_hyp1)$cond)
names(fixef(OH_subadult_hyp3.2)$cond)

# ── Term names ───────────────────────────────────────────────────────────────
# ONE place to set display names. term_labels (model name -> display name) and
# term_order (bottom-to-top plotting order) are both derived from this, so they
# can never disagree.
display_names <- c(
  "elevation_scl"            = "Elevation",
  "ndvi_scl"                 = "NDVI",
  "dist_water_log_scl"       = "Distance to water",
  "dist_agriculture_log_scl" = "Distance to agriculture",
  "dist_wetland_log_scl"     = "Distance to wetland",
  "dist_grassland_log_scl"   = "Distance to grassland",
  "dist_shrub_log_scl"       = "Distance to shrub",
  "dist_forest_log_scl"      = "Distance to forest",
  "dist_developed_log_scl"   = "Distance to developed",
  "avg_radiance_scl"         = "ALAN (linear term)"
)
term_labels <- display_names
term_order  <- unname(display_names)

# ── Is this model's ALAN effect a single linear coefficient? ─────────────────
# TRUE only when the sole radiance coefficient is the plain scaled variable.
# Anything else — ns()/bs() basis columns, I(x^2), poly() — returns FALSE.
alan_is_linear <- function(model) {
  cf  <- names(fixef(model)$cond)
  rad <- grep("radiance", cf, ignore.case = TRUE, value = TRUE)
  identical(rad, "avg_radiance_scl")
}

# ── Pull fixed effects, drop intercept, handle ALAN per the detection ────────
get_coefs <- function(model, age_class_label, model_name) {
  keep_alan <- alan_is_linear(model)
  cat(sprintf("%-22s ALAN term: %s\n", model_name,
              if (keep_alan) "linear — KEPT" else "basis expansion — DROPPED"))
  
  df <- broom.mixed::tidy(model, effects = "fixed", component = "cond",
                          conf.int = TRUE) %>%
    filter(!grepl("Intercept", term))
  
  if (!keep_alan) {
    df <- df %>% filter(!grepl("radiance", term, ignore.case = TRUE))
  }
  
  df %>%
    mutate(
      term_raw  = term,
      term      = dplyr::recode(term, !!!term_labels),
      age_class = age_class_label
    )
}

coef_subadult <- get_coefs(OH_subadult_hyp3.2, "Subadult", "OH_subadult_hyp3.2")
coef_adult    <- get_coefs(OH_adult_hyp1,      "Adult",    "OH_adult_hyp1")

coef_raw <- bind_rows(coef_subadult, coef_adult)

# Stop with the offending RAW names if anything isn't in term_order, instead of
# silently dropping those rows from the figure.
unmatched <- coef_raw %>%
  filter(!term %in% term_order) %>%
  distinct(term_raw) %>%
  pull(term_raw)
if (length(unmatched) > 0) {
  stop("These model terms are not covered by display_names: ",
       paste(unmatched, collapse = ", "))
}

coef_df <- coef_raw %>%
  mutate(
    age_class = factor(age_class, levels = c("Subadult", "Adult")),
    term      = factor(term, levels = term_order),
    term_num  = as.numeric(term),
    y_dodge   = case_when(
      age_class == "Subadult" ~ term_num + 0.15,
      age_class == "Adult"    ~ term_num - 0.15
    )
  )
stopifnot(!anyNA(coef_df$term), !anyNA(coef_df$y_dodge))

# ── What is driving the x-axis range? ────────────────────────────────────────
# If this prints anything far outside roughly ±1, check it is a real covariate
# effect and not a basis column that slipped through.
cat("\nx-axis range (CI bounds): ",
    round(min(coef_df$conf.low), 3), " to ",
    round(max(coef_df$conf.high), 3), "\n\n", sep = "")
coef_df %>%
  select(age_class, term_raw, term, estimate, conf.low, conf.high) %>%
  arrange(desc(abs(estimate))) %>%
  print(n = Inf)

# ── Forest plot ──────────────────────────────────────────────────────────────
p1 <- ggplot(coef_df, aes(x = estimate, y = y_dodge, color = age_class)) +
  geom_vline(xintercept = 0, linetype = "dashed",
             color = "black", linewidth = 0.7) +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high),
                 height = 0.3, linewidth = 0.7) +
  geom_point(shape = 21, size = 5, stroke = 0.8,
             aes(fill = age_class)) +
  scale_y_continuous(
    breaks = seq_along(term_order),
    labels = term_order
  ) +
  scale_color_manual(values = c("Subadult" = col_subadult, "Adult" = col_adult),
                     name = NULL) +
  scale_fill_manual(values  = c("Subadult" = col_subadult, "Adult" = col_adult),
                    name = NULL) +
  labs(
    x     = "Coefficient estimate (± 95% CI)",
    y     = NULL,
    title = "A) Ohio"
  ) +
  theme_classic(base_size = 20) +
  theme(
    axis.text.y     = element_text(size = 20),
    plot.title      = element_text(face = "bold", size = 22),
    legend.position = "bottom",
    legend.text     = element_text(size = 20),
    axis.text.x     = element_text(size = 20)
  )
p1

ggsave("Ohio_rsf_forest_plot_111226.pdf", p1,
       width = 8, height = 7, device = "pdf")
ggsave("Ohio_rsf_forest_plot_111226.png", p1,
       width = 7, height = 7, device = "png", dpi = 300, bg = "white")
