# =============================================================================
# Los_Angeles_Forest_Plot.R
#
#   Render the coefficient forest plot for this study area.
#
# Study area    : LosAngeles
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

load(file.path(data_root, "Coyote_RSF_Rdata_Files", "LosAngeles", "Los_Angeles_Adult_Hyp3.rdata"))
load(file.path(data_root, "Coyote_RSF_Rdata_Files", "LosAngeles", "Los_Angeles_Subadult_Hyp2.rdata"))
# NOTE: Models are fit with glmmTMB()
#       Subadult ALAN effect now uses LA_subadult_hyp2 (quadratic: linear +
#         squared term) — previously LA_subadult_hyp3 (natural spline, df = 3).
#       Adult ALAN effect stays as LA_adult_hyp3 (natural spline, df = 3),
#         unchanged.
#       Because the adult spline has no single interpretable ALAN coefficient,
#       its radiance/spline-basis terms are dropped from the forest plot.
#       The subadult quadratic's linear + squared ALAN terms ARE kept.

# ── Colour palette ────────────────────────────────────────────────────────────
col_subadult <- "#3D737A"
col_adult    <- "#7A3D5D"

# ── Panel E: Combined forest plot (subadult + adult) ─────────────────────────
# ALAN is excluded for Adult (spline => no single interpretable coefficient)
# but included for Subadult (quadratic => linear + squared terms are
# interpretable). get_coefs()'s drop_alan argument controls this per model.
term_labels <- c(
  "avg_radiance_scl"       = "ALAN (linear term)",
  "I(avg_radiance_scl^2)"  = "ALAN (quadratic term)",
  "dist_developed_log_scl"   = "Distance to developed",
  "dist_forest_log_scl"      = "Distance to forest",
  "dist_grassland_log_scl"   = "Distance to grassland",
  "dist_wetland_log_scl"     = "Distance to wetland",
  "dist_water_log_scl"       = "Distance to water",
  "dist_road_log_scl"        = "Distance to roads",
  "dist_agriculture_log_scl" = "Distance to agriculture",
  "ndvi_scl"                 = "NDVI",
  "slope_scl"                = "Slope"
)

# Pull fixed effects, drop intercept, relabel.
# drop_alan = TRUE drops ALL radiance/spline-basis terms (use for the spline
# model, which has no single interpretable ALAN coefficient).
# drop_alan = FALSE keeps the linear + quadratic ALAN terms (use for the
# quadratic model).
get_coefs <- function(model, age_class, drop_alan = TRUE) {
  df <- broom.mixed::tidy(model, effects = "fixed", component = "cond",
                          conf.int = TRUE) %>%
    filter(!grepl("Intercept", term))
  
  if (drop_alan) {
    df <- df %>% filter(!grepl("radiance", term, ignore.case = TRUE))
  }
  
  df %>%
    mutate(
      term      = dplyr::recode(term, !!!term_labels),
      age_class = age_class
    )
}

coef_subadult <- get_coefs(LA_subadult_hyp2, "Subadult", drop_alan = FALSE)
coef_adult    <- get_coefs(LA_adult_hyp3,    "Adult",    drop_alan = TRUE)

coef_df <- bind_rows(coef_subadult, coef_adult) %>%
  mutate(age_class = factor(age_class, levels = c("Subadult", "Adult")))

term_order <- c(
  "Slope",
  "Distance to roads",
  "NDVI",
  "Distance to water",
  "Distance to agriculture",
  "Distance to wetland",
  "Distance to grassland",
  "Distance to forest",
  "Distance to developed",
  "ALAN (quadratic term)",
  "ALAN (linear term)"
)

coef_df <- coef_df %>%
  mutate(
    term     = factor(term, levels = term_order),
    term_num = as.numeric(term),
    y_dodge  = case_when(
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
    title = "E) Los Angeles, California"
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

ggsave("LA_rsf_forest_plot_113026.pdf", p1,
       width = 8, height = 7, device = "pdf")
ggsave("LA_rsf_forest_plot_113026.png", p1,
       width = 8, height = 7, device = "png", dpi = 300, bg = "white")
