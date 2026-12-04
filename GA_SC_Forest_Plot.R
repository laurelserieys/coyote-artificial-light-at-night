# =============================================================================
# GA_SC_Forest_Plot.R
#
#   Render the coefficient forest plot for this study area.
#
# Study area    : GA-SC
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

load(file.path(data_root, "Coyote_RSF_Rdata_Files", "GA_SC", "GA_SC_Subadult_Hyp3.rdata"))
load(file.path(data_root, "Coyote_RSF_Rdata_Files", "GA_SC", "GA_SC_Adult_Hyp3.rdata"))
# NOTE: Models are fit with glmmTMB() instead of blmer().
#       Adult ALAN effect now uses GA_SC_adult_hyp3.2 (natural spline, df = 2)
#         — previously GA_SC_adult_hyp2 (quadratic).
#       Subadult ALAN effect now uses GA_SC_subadult_hyp1 (linear term)
#         — previously GA_SC_subadult_hyp2 (quadratic).
#       Because the adult spline has 2 basis coefficients with no single
#       interpretable ALAN effect, ALAN is dropped from the adult row entirely.
#       The subadult linear term IS a single interpretable coefficient, so it
#       is kept and labeled "ALAN (linear)".

# ── Colour palette ────────────────────────────────────────────────────────────
col_subadult <- "#3D737A"
col_adult    <- "#7A3D5D"

# ── Term names ────────────────────────────────────────────────────────────────
# ONE place to set display names. term_labels (model name -> display name) and
# term_order (bottom-to-top plotting order) are both derived from this, so they
# can never disagree. Edit the right-hand strings here to change axis text.
display_names <- c(
  "elevation_scl"            = "Elevation",
  "zenith_brightness_scl"    = "Zenith brightness",
  "ndvi_scl"                 = "NDVI",
  "dist_water_log_scl"       = "Distance to water",
  "dist_agriculture_log_scl" = "Distance to agriculture",
  "dist_wetland_log_scl"     = "Distance to wetland",
  "dist_grassland_log_scl"   = "Distance to grassland",
  "dist_shrub_log_scl"       = "Distance to shrub",
  "dist_forest_log_scl"      = "Distance to forest",
  "dist_developed_log_scl"   = "Distance to developed"
)
term_labels <- display_names
term_order  <- unname(display_names)

# Pull fixed effects and drop the intercept. If has_linear_alan is TRUE, the
# radiance term is kept and relabeled "ALAN (linear)" via term_labels above.
# If FALSE (a spline model), every radiance-related term — the plain term AND
# every ns()/bs() basis column it produces — is dropped instead, since a
# spline has no single interpretable ALAN coefficient.
get_coefs <- function(model, age_class, has_linear_alan) {
  df <- broom.mixed::tidy(model, effects = "fixed", component = "cond",
                          conf.int = TRUE) %>%
    filter(!grepl("Intercept", term))
  
  if (!has_linear_alan) {
    df <- df %>% filter(!grepl("radiance", term, ignore.case = TRUE))
  }
  
  df %>%
    mutate(
      term      = dplyr::recode(term, !!!term_labels),
      age_class = age_class
    )
}

coef_subadult <- get_coefs(GA_SC_subadult_hyp3, "Subadult", has_linear_alan = FALSE)
coef_adult    <- get_coefs(GA_SC_adult_hyp3,  "Adult",    has_linear_alan = FALSE)

coef_raw <- bind_rows(coef_subadult, coef_adult)

# Stop with the offending names if anything isn't in term_order, instead of
# silently dropping those rows from the figure.
unmatched <- setdiff(unique(coef_raw$term), term_order)
if (length(unmatched) > 0) {
  stop("Terms not in term_order: ", paste(unmatched, collapse = ", "))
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

# ── Panel F: Combined forest plot (subadult + adult) ─────────────────────────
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
    title = "F) Georgia-South Carolina"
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

ggsave("GA_SC_rsf_forest_plot_102826.pdf", p1,
       width = 8, height = 7, device = "pdf")
ggsave("GA_SC_rsf_forest_plot_102826.png", p1,
       width = 8, height = 7, device = "png", dpi = 300, bg = "white")
