# =============================================================================
# Atlanta_Forest_Plot.R
#
#   Render the coefficient forest plot for this study area.
#
# Study area    : Atlanta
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

# Import data and models
load(file.path(data_root, "Coyote_RSF_Rdata_Files", "Atlanta", "Atlanta_Adult_Hyp3.rdata"))
load(file.path(data_root, "Coyote_RSF_Rdata_Files", "Atlanta", "Atlanta_Subadult_Hyp3.rdata"))
# NOTE: Models are fit with glmmTMB() instead of blmer().
#       Adult radiance effect uses Atl_adult_hyp3 (natural spline, 4 knots, df = 3).
#       Subadult radiance effect uses Atl_subadult_hyp3.2 (natural spline, 3 knots, df = 2).
#       ALAN (avg_radiance_scl) is EXCLUDED from this forest plot entirely: a
#       natural spline is fit as 2–3 separate basis coefficients (ns(...)1,
#       ns(...)2, ...), none of which is individually interpretable as "the"
#       ALAN effect, so there's no single point estimate/CI to show here.
#       The nonlinear ALAN effect is instead shown in the companion effect
#       plots (predicted probability vs. radiance).
#       broom.mixed::tidy() already supports glmmTMB objects natively — it
#       reads the conditional-model component (component = "cond", the
#       default) so no custom coefficient/CI extraction code is needed here.

# ── Colour palette ────────────────────────────────────────────────────────────
col_subadult <- "#3D737A"
col_adult    <- "#7A3D5D"

# ── Term labels ───────────────────────────────────────────────────────────────
term_labels <- c(
  "dist_developed_log_scl"   = "Distance to developed",
  "dist_agriculture_log_scl" = "Distance to agriculture",
  "dist_wetland_log_scl"     = "Distance to wetland",
  "dist_shrub_log_scl"       = "Distance to shrub",
  "dist_grassland_log_scl"   = "Distance to grassland",
  "dist_water_log_scl"       = "Distance to water",
  "dist_road_log_scl"        = "Distance to roads",
  "ndvi_scl"                 = "NDVI",
  "zenith_brightness_scl"    = "Zenith brightness",
  "slope_scl"                = "Slope"
)

term_order <- c(
  "Slope",
  "Zenith brightness",
  "Distance to roads",
  "NDVI",
  "Distance to water",
  "Distance to agriculture",
  "Distance to wetland",
  "Distance to grassland",
  "Distance to shrub",
  "Distance to developed"
)

# Pull fixed effects, drop intercept and ALL radiance/spline basis terms
# (avg_radiance_scl, ns(avg_radiance_scl, df = ...)1/2/3, etc.), relabel.
get_coefs <- function(model, age_class) {
  broom.mixed::tidy(model, effects = "fixed", component = "cond",
                    conf.int = TRUE) %>%
    filter(!grepl("Intercept", term)) %>%
    filter(!grepl("radiance", term, ignore.case = TRUE)) %>%   # drop ALAN spline terms
    mutate(
      term      = recode(term, !!!term_labels),
      age_class = age_class
    )
}

coef_subadult <- get_coefs(Atl_subadult_hyp3, "Subadult")
coef_adult    <- get_coefs(Atl_adult_hyp3,      "Adult")

coef_df <- bind_rows(coef_subadult, coef_adult) %>%
  mutate(
    age_class = factor(age_class, levels = c("Subadult", "Adult")),
    term      = factor(term, levels = term_order),
    term_num  = as.numeric(term),
    y_dodge   = case_when(
      age_class == "Subadult" ~ term_num + 0.15,
      age_class == "Adult"    ~ term_num - 0.15
    )
  )

# Stop here if any term didn't match term_order (would otherwise vanish silently)
if (anyNA(coef_df$term)) {
  stop("Unmatched term(s): ",
       paste(unique(bind_rows(coef_subadult, coef_adult)$term[is.na(coef_df$term)]),
             collapse = ", "))
}

# ── Panel A: Combined forest plot (subadult + adult) ─────────────────────────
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
    title = "A) Atlanta, Georgia"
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

ggsave("Atlanta_rsf_forest_plot_112426.pdf", p1,
       width = 8, height = 7, device = "pdf")
ggsave("Atlanta_rsf_forest_plot_112426.png", p1,
       width = 8, height = 7, device = "png", dpi = 300, bg = "white")
