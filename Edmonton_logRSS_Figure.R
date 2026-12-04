# =============================================================================
# Edmonton_logRSS_Figure.R
#
#   Compute log relative selection strength across the observed radiance
#   gradient against a fixed reference, and render the adult/subadult panels.
#
# Study area    : Edmonton
# Pipeline stage: 7. log-RSS figures  (see README.md for run order)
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
library(splines)
library(glmmTMB)

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
source("Coyote_Functions.R")
###### Creating Forest and Effect Plots (logRSS version, Edmonton) ########

# ── Load Data ────────────────────────────────────────────────────────────────
load(file.path(data_root, "Coyote_RSF_Rdata_Files", "Edmonton", "Edmonton_Adult_Hyp3.rdata"))
load(file.path(data_root, "Coyote_RSF_Rdata_Files", "Edmonton", "Edmonton_Subadult_Hyp3.rdata"))

# NOTE: Models are fit with glmmTMB(), WITH an intercept.
#       Adult    ALAN effect = Ed_adult_hyp3    (natural spline)
#       Subadult ALAN effect = Ed_subadult_hyp3 (natural spline, different df
#                                                 than adult -- check below)
#
#       log-RSS compares the linear predictor at a focal radiance value (x1)
#       to the linear predictor at a reference radiance value (x2). Here x2
#       is a FIXED reference radiance of 6.03 nW/cm²/sr (raw scale), shared
#       by both adults and subadults. It is converted to the scaled covariate
#       using the full-dataset mean/SD and substituted into a single-row
#       reference data frame for each model.
#       6.03 is the largest minimum observed radiance among all study area x
#       age class datasets (i.e., the maximum of the per-group minimums). It was
#       chosen as a common reference so that log-RSS curves are directly
#       comparable across study areas, and because it falls within the
#       observed radiance range of every study area.
#       The intercept cancels automatically in the logRSS subtraction, so
#       there's no need for the no-intercept workaround the RPS version
#       needed.
#
#       The design matrix is built from each model's OWN terms object, so each
#       model's fitted ns() basis (stored in 'predvars') is reused rather than
#       retyped -- this matters here because the two age classes use different
#       spline df, and compute_logRSS() below doesn't need to know which is
#       which.

# ── Coefficient names: confirm the intercept and the ns() column counts ─────
names(fixef(Ed_adult_hyp3)$cond)
names(fixef(Ed_subadult_hyp3)$cond)

# ── log-RSS contrast function ────────────────────────────────────────────────
# seq_dat: data frame of focal covariate rows (x1)
# ref_dat: single-row data frame at the reference covariate value (x2)
# compute_logRSS() now lives in Coyote_Functions.R

# ── Scaling parameters from the FULL dataset ─────────────────────────────────
radiance_mean <- mean(rsf_data_all$avg_radiance, na.rm = TRUE)
radiance_sd   <- sd(rsf_data_all$avg_radiance, na.rm = TRUE)

# ── Fixed reference radiance (x2) ────────────────────────────────────────────
# 6.03 nW/cm²/sr = largest minimum radiance among study area x age class
# datasets, used as a common reference so plots are comparable across areas
radiance_ref_raw <- 6.0322                                       # nW/cm²/sr
radiance_ref_scl <- (radiance_ref_raw - radiance_mean) / radiance_sd

# Warn if the reference falls outside either age class's observed range
# (spline extrapolation at the reference would make every logRSS value shaky)
for (nm in c("Ed_subadult_rsf_data", "Ed_adult_rsf_data")) {
  rng <- range(get(nm)$avg_radiance_scl, na.rm = TRUE)
  if (radiance_ref_scl < rng[1] || radiance_ref_scl > rng[2]) {
    warning("Reference radiance ", radiance_ref_raw,
            " is outside the observed range of ", nm, " (",
            round(rng[1] * radiance_sd + radiance_mean, 2), " - ",
            round(rng[2] * radiance_sd + radiance_mean, 2), ")")
  }
}

# ── Data-support ranges for shading (5th–95th percentile) ────────────────────
subadult_radiance <- Ed_subadult_rsf_data$avg_radiance_scl * radiance_sd + radiance_mean
adult_radiance    <- Ed_adult_rsf_data$avg_radiance_scl    * radiance_sd + radiance_mean

radiance_support_sub <- data.frame(
  xmin = quantile(subadult_radiance, 0.05, na.rm = TRUE),
  xmax = quantile(subadult_radiance, 0.95, na.rm = TRUE)
)
radiance_support_adult <- data.frame(
  xmin = quantile(adult_radiance, 0.05, na.rm = TRUE),
  xmax = quantile(adult_radiance, 0.95, na.rm = TRUE)
)

# ── Colour palette ───────────────────────────────────────────────────────────
col_subadult <- "#3D737A"   # teal
col_adult    <- "#7A3D5D"   # purple

# ── Subadult prediction grid (spline) ────────────────────────────────────────
radiance_seq_sub <- seq(
  min(Ed_subadult_rsf_data$avg_radiance_scl, na.rm = TRUE),
  max(Ed_subadult_rsf_data$avg_radiance_scl, na.rm = TRUE),
  length.out = 200
)
newdata_sub <- data.frame(
  use                      = 1,
  avg_radiance_scl         = radiance_seq_sub,
  dist_developed_log_scl   = 0,
  dist_agriculture_log_scl = 0,
  dist_forest_log_scl      = 0,
  dist_shrub_log_scl       = 0,
  dist_wetland_log_scl     = 0,
  dist_grassland_log_scl   = 0,
  dist_water_log_scl       = 0,
  dist_road_log_scl        = 0,
  ndvi_scl                 = 0,
  zenith_brightness_scl    = 0,
  slope_scl                = 0,
  weight                   = 1,
  id                       = Ed_subadult_rsf_data$id[1]
)

# Reference row: copy the template row, then set radiance to the fixed reference
newdata_ref_sub <- newdata_sub[1, ]
newdata_ref_sub$avg_radiance_scl <- radiance_ref_scl

rss_sub <- compute_logRSS(Ed_subadult_hyp3, newdata_sub, newdata_ref_sub)

effect_sub <- data.frame(
  logRSS    = rss_sub$logRSS,
  conf.low  = rss_sub$logRSS - 1.96 * rss_sub$se,
  conf.high = rss_sub$logRSS + 1.96 * rss_sub$se,
  x         = radiance_seq_sub,
  x_bt      = radiance_seq_sub * radiance_sd + radiance_mean
)

# ── Adult prediction grid (spline) ───────────────────────────────────────────
radiance_seq_adult <- seq(
  min(Ed_adult_rsf_data$avg_radiance_scl, na.rm = TRUE),
  max(Ed_adult_rsf_data$avg_radiance_scl, na.rm = TRUE),
  length.out = 200
)
newdata_adult <- data.frame(
  use                      = 1,
  avg_radiance_scl         = radiance_seq_adult,
  dist_developed_log_scl   = 0,
  dist_agriculture_log_scl = 0,
  dist_forest_log_scl      = 0,
  dist_shrub_log_scl       = 0,
  dist_wetland_log_scl     = 0,
  dist_grassland_log_scl   = 0,
  dist_water_log_scl       = 0,
  dist_road_log_scl        = 0,
  ndvi_scl                 = 0,
  zenith_brightness_scl    = 0,
  slope_scl                = 0,
  weight                   = 1,
  id                       = Ed_adult_rsf_data$id[1]
)

# Reference row: copy the template row, then set radiance to the fixed reference
newdata_ref_adult <- newdata_adult[1, ]
newdata_ref_adult$avg_radiance_scl <- radiance_ref_scl

rss_adult <- compute_logRSS(Ed_adult_hyp3, newdata_adult, newdata_ref_adult)

effect_adult <- data.frame(
  logRSS    = rss_adult$logRSS,
  conf.low  = rss_adult$logRSS - 1.96 * rss_adult$se,
  conf.high = rss_adult$logRSS + 1.96 * rss_adult$se,
  x         = radiance_seq_adult,
  x_bt      = radiance_seq_adult * radiance_sd + radiance_mean
)

# ── MANUAL y-axis limits for this study area ─────────────────────────────────
# Set these two numbers yourself -- they are applied identically to both
# panels below via `shared_ylim`. Check effect_sub$logRSS / effect_adult$logRSS
# (or the rendered plot) to pick sensible values. NOTE: changing the reference
# shifts every curve vertically, so re-check these.
y_min <- -1     # <-- EDIT THIS
y_max <- 7      # <-- EDIT THIS
shared_ylim <- c(y_min, y_max)

# ── Diagnostics ──────────────────────────────────────────────────────────────
# logRSS should be exactly 0 right at the reference radiance for both models,
# and the curves should cross 0 at x = 6.03 on the plots.
rss_at_ref_sub   <- compute_logRSS(Ed_subadult_hyp3, newdata_ref_sub,   newdata_ref_sub)
rss_at_ref_adult <- compute_logRSS(Ed_adult_hyp3,    newdata_ref_adult, newdata_ref_adult)
cat("logRSS at exact reference, subadult:", rss_at_ref_sub$logRSS, "\n")
cat("logRSS at exact reference, adult:   ", rss_at_ref_adult$logRSS, "\n")

radiance_ref_raw_sub   <- newdata_ref_sub$avg_radiance_scl   * radiance_sd + radiance_mean
radiance_ref_raw_adult <- newdata_ref_adult$avg_radiance_scl * radiance_sd + radiance_mean
cat("Reference radiance (raw, should be 6.03), subadult:", radiance_ref_raw_sub,   "\n")
cat("Reference radiance (raw, should be 6.03), adult:   ", radiance_ref_raw_adult, "\n")

# Check what the curve does WITHIN your chosen x-axis display window (0-280),
# vs. over its FULL modeled range -- this is what explained the Denver
# mismatch between the printed y_range and the visible curve.
cat("Max logRSS within displayed x-range (adult):  ",
    max(effect_adult$logRSS[effect_adult$x_bt <= 280]), "\n")
cat("Max logRSS over FULL modeled range (adult):   ",
    max(effect_adult$logRSS), "at radiance =",
    effect_adult$x_bt[which.max(effect_adult$logRSS)], "\n")
cat("Max logRSS within displayed x-range (subadult):",
    max(effect_sub$logRSS[effect_sub$x_bt <= 280]), "\n")
cat("Max logRSS over FULL modeled range (subadult): ",
    max(effect_sub$logRSS), "at radiance =",
    effect_sub$x_bt[which.max(effect_sub$logRSS)], "\n")

anyNA(effect_sub)
anyNA(effect_adult)
stopifnot(all(effect_sub$conf.low    <= effect_sub$logRSS))
stopifnot(all(effect_sub$conf.high   >= effect_sub$logRSS))
stopifnot(all(effect_adult$conf.low  <= effect_adult$logRSS))
stopifnot(all(effect_adult$conf.high >= effect_adult$logRSS))

# ── Build subadult rug data frame ────────────────────────────────────────────
rug_df_sub <- Ed_subadult_rsf_data %>%
  mutate(
    radiance_bt = avg_radiance_scl * radiance_sd + radiance_mean,
    point_type  = ifelse(use == 1, "Used", "Available")
  ) %>%
  select(radiance_bt, point_type)

# ── Build adult rug data frame ───────────────────────────────────────────────
rug_df_adult <- Ed_adult_rsf_data %>%
  mutate(
    radiance_bt = avg_radiance_scl * radiance_sd + radiance_mean,
    point_type  = ifelse(use == 1, "Used", "Available")
  ) %>%
  select(radiance_bt, point_type)

# ── Panel H: Subadult radiance logRSS (spline) ───────────────────────────────
p2 <- ggplot(effect_sub, aes(x = x_bt, y = logRSS)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.8) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
              fill = col_subadult, alpha = 0.3) +
  geom_line(color = col_subadult, linewidth = 1) +
  geom_rug(data = filter(rug_df_sub, point_type == "Available"),
           aes(x = radiance_bt, color = point_type),
           inherit.aes = FALSE, alpha = 1, linewidth = 0.3, sides = "b",
           length = unit(0.045, "npc")) +
  geom_rug(data = filter(rug_df_sub, point_type == "Used"),
           aes(x = radiance_bt, color = point_type),
           inherit.aes = FALSE, alpha = 1, linewidth = 0.3, sides = "t",
           length = unit(0.06, "npc")) +
  scale_color_manual(
    values = c("Used" = "#FA0080", "Available" = "#A59837"),
    name   = NULL
  ) +
  guides(color = guide_legend(override.aes = list(linewidth = 2, alpha = 1))) +
  scale_x_continuous(breaks = seq(0, 280, by = 100)) +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.1)) +
  coord_cartesian(xlim = c(0, 280), ylim = shared_ylim) +
  labs(
    x     = "Average radiance (nW/cm²/sr)",
    y     = NULL,
    title = "H) Subadult"
  ) +
  theme_classic(base_size = 22) +
  theme(
    aspect.ratio    = 1,
    axis.text.y     = element_text(size = 22),
    plot.title      = element_text(face = "plain", size = 22),
    legend.position = "bottom",
    legend.text     = element_text(size = 22),
    axis.text.x     = element_text(size = 22)
  )

# ── Panel G: Adult radiance logRSS (spline) ──────────────────────────────────
p3 <- ggplot(effect_adult, aes(x = x_bt, y = logRSS)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.8) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
              fill = col_adult, alpha = 0.3) +
  geom_line(color = col_adult, linewidth = 1) +
  geom_rug(data = filter(rug_df_adult, point_type == "Available"),
           aes(x = radiance_bt, color = point_type),
           inherit.aes = FALSE, alpha = 1, linewidth = 0.3, sides = "b",
           length = unit(0.045, "npc")) +
  geom_rug(data = filter(rug_df_adult, point_type == "Used"),
           aes(x = radiance_bt, color = point_type),
           inherit.aes = FALSE, alpha = 1, linewidth = 0.3, sides = "t",
           length = unit(0.06, "npc")) +
  scale_color_manual(
    values = c("Used" = "#FA0080", "Available" = "#A59837"),
    name   = NULL
  ) +
  guides(color = guide_legend(override.aes = list(linewidth = 2, alpha = 1))) +
  scale_x_continuous(breaks = seq(0, 280, by = 100)) +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.1)) +
  coord_cartesian(xlim = c(0, 280), ylim = shared_ylim) +
  labs(
    x     = "Average radiance (nW/cm²/sr)",
    y     = "log-RSS",
    title = "G) Adult"
  ) +
  theme_classic(base_size = 22) +
  theme(
    aspect.ratio    = 1,
    axis.text.y     = element_text(size = 22),
    plot.title      = element_text(face = "plain", size = 22),
    legend.position = "bottom",
    legend.text     = element_text(size = 22),
    axis.text.x     = element_text(size = 22)
  )

# ── Combine and save ─────────────────────────────────────────────────────────
combined_plot <- (p3 + p2 +
                    plot_layout(ncol = 2, widths = c(1, 1), guides = "collect")) &
  theme(legend.position = "bottom")
combined_plot <- combined_plot +
  plot_annotation(
    title = "Edmonton, Alberta",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 22))
  )
combined_plot

ggsave("Edmonton_ALAN_logRSS_111626.pdf", combined_plot,
       width = 10, height = 5.5, device = "pdf")
ggsave("Edmonton_ALAN_logRSS_111626.png", combined_plot,
       width = 10, height = 5.5, device = "png", dpi = 300, bg = "white")
