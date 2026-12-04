# =============================================================================
# Ohio_logRSS_Figure.R
#
#   Compute log relative selection strength across the observed radiance
#   gradient against a fixed reference, and render the adult/subadult panels.
#
# Study area    : Ohio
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
###### Creating Forest and Effect Plots (logRSS version, Ohio) ########

load(file.path(data_root, "Coyote_RSF_Rdata_Files", "Ohio", "Ohio_Adult_Hyp1.rdata"))
load(file.path(data_root, "Coyote_RSF_Rdata_Files", "Ohio", "Ohio_Subadult_Hyp3.2.rdata"))

# NOTE: Models are fit with glmmTMB().
#       Adult    ALAN effect = OH_adult_hyp1      (linear term)
#       Subadult ALAN effect = OH_subadult_hyp3.2 (natural spline, 3 knots, df = 2)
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
#       The intercept (if present) cancels
#       automatically in the logRSS subtraction, so there's no need for the
#       no-intercept workaround the RPS version needed -- and compute_logRSS()
#       below works identically for the linear (adult) and spline (subadult)
#       terms, since it reads each model's own terms object rather than
#       assuming a particular functional form.

# ── Coefficient names: confirm the ALAN terms ────────────────────────────────
# Adult should show a single "avg_radiance_scl"; subadult should show 2 ns()
# columns.
names(fixef(OH_adult_hyp1)$cond)
names(fixef(OH_subadult_hyp3.2)$cond)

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
radiance_ref_raw <- 6.0322                                         # nW/cm²/sr
radiance_ref_scl <- (radiance_ref_raw - radiance_mean) / radiance_sd

# Warn if the reference falls outside either age class's observed range
# (spline extrapolation at the reference would make every logRSS value shaky)
for (nm in c("OH_subadult_rsf_data", "OH_adult_rsf_data")) {
  rng <- range(get(nm)$avg_radiance_scl, na.rm = TRUE)
  if (radiance_ref_scl < rng[1] || radiance_ref_scl > rng[2]) {
    warning("Reference radiance ", radiance_ref_raw,
            " is outside the observed range of ", nm, " (",
            round(rng[1] * radiance_sd + radiance_mean, 2), " - ",
            round(rng[2] * radiance_sd + radiance_mean, 2), ")")
  }
}

# ── Data-support ranges for shading (5th–95th percentile) ────────────────────
subadult_radiance <- OH_subadult_rsf_data$avg_radiance_scl * radiance_sd + radiance_mean
adult_radiance    <- OH_adult_rsf_data$avg_radiance_scl    * radiance_sd + radiance_mean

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

# ── Subadult prediction grid (spline, 3 knots, df = 2) ───────────────────────
radiance_seq_sub <- seq(
  min(OH_subadult_rsf_data$avg_radiance_scl, na.rm = TRUE),
  max(OH_subadult_rsf_data$avg_radiance_scl, na.rm = TRUE),
  length.out = 200
)
newdata_sub <- data.frame(
  use                      = 1,
  avg_radiance_scl         = radiance_seq_sub,
  dist_developed_log_scl   = 0,
  dist_forest_log_scl      = 0,
  dist_shrub_log_scl       = 0,
  dist_grassland_log_scl   = 0,
  dist_agriculture_log_scl = 0,
  dist_water_log_scl       = 0,
  dist_wetland_log_scl     = 0,
  ndvi_scl                 = 0,
  elevation_scl            = 0,
  weight                   = 1,
  id                       = OH_subadult_rsf_data$id[1]
)

# Reference row: copy the template row, then set radiance to the fixed reference
newdata_ref_sub <- newdata_sub[1, ]
newdata_ref_sub$avg_radiance_scl <- radiance_ref_scl

rss_sub <- compute_logRSS(OH_subadult_hyp3.2, newdata_sub, newdata_ref_sub)

effect_sub <- data.frame(
  logRSS    = rss_sub$logRSS,
  conf.low  = rss_sub$logRSS - 1.96 * rss_sub$se,
  conf.high = rss_sub$logRSS + 1.96 * rss_sub$se,
  x         = radiance_seq_sub,
  x_bt      = radiance_seq_sub * radiance_sd + radiance_mean
)

# ── Adult prediction grid (linear) ───────────────────────────────────────────
radiance_seq_adult <- seq(
  min(OH_adult_rsf_data$avg_radiance_scl, na.rm = TRUE),
  max(OH_adult_rsf_data$avg_radiance_scl, na.rm = TRUE),
  length.out = 200
)
newdata_adult <- data.frame(
  use                      = 1,
  avg_radiance_scl         = radiance_seq_adult,
  dist_developed_log_scl   = 0,
  dist_forest_log_scl      = 0,
  dist_shrub_log_scl       = 0,
  dist_grassland_log_scl   = 0,
  dist_agriculture_log_scl = 0,
  dist_water_log_scl       = 0,
  dist_wetland_log_scl     = 0,
  ndvi_scl                 = 0,
  elevation_scl            = 0,
  weight                   = 1,
  id                       = OH_adult_rsf_data$id[1]
)

# Reference row: copy the template row, then set radiance to the fixed reference
newdata_ref_adult <- newdata_adult[1, ]
newdata_ref_adult$avg_radiance_scl <- radiance_ref_scl

rss_adult <- compute_logRSS(OH_adult_hyp1, newdata_adult, newdata_ref_adult)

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
# shifts every curve vertically, so re-check these. For a purely linear term
# (adult here), logRSS is a straight line, so its range is just the value at
# each end of the x-axis -- no sparse-tail surprises like the spline terms
# have shown in other study areas.
y_min <- -3.0     # <-- EDIT THIS
y_max <- 6      # <-- EDIT THIS
shared_ylim <- c(y_min, y_max)

# ── Diagnostics ──────────────────────────────────────────────────────────────
# logRSS should be exactly 0 right at the reference radiance for both models,
# and the curves should cross 0 at x = 6.03 on the plots.
rss_at_ref_sub   <- compute_logRSS(OH_subadult_hyp3.2, newdata_ref_sub,   newdata_ref_sub)
rss_at_ref_adult <- compute_logRSS(OH_adult_hyp1,      newdata_ref_adult, newdata_ref_adult)
cat("logRSS at exact reference, subadult:", rss_at_ref_sub$logRSS, "\n")
cat("logRSS at exact reference, adult:   ", rss_at_ref_adult$logRSS, "\n")

radiance_ref_raw_sub   <- newdata_ref_sub$avg_radiance_scl   * radiance_sd + radiance_mean
radiance_ref_raw_adult <- newdata_ref_adult$avg_radiance_scl * radiance_sd + radiance_mean
cat("Reference radiance (raw, should be 6.03), subadult:", radiance_ref_raw_sub,   "\n")
cat("Reference radiance (raw, should be 6.03), adult:   ", radiance_ref_raw_adult, "\n")

# Check what the curve does WITHIN your chosen x-axis display window (0-90),
# vs. over its FULL modeled range, and where the extremes sit relative to the
# 5th-95th percentile data-support range -- worth checking for the subadult
# spline especially, given what turned up for Denver and GA-SC.
cat("Max logRSS within displayed x-range (adult):  ",
    max(effect_adult$logRSS[effect_adult$x_bt <= 90]), "\n")
cat("Max logRSS over FULL modeled range (adult):   ",
    max(effect_adult$logRSS), "at radiance =",
    effect_adult$x_bt[which.max(effect_adult$logRSS)], "\n")
cat("Min logRSS over FULL modeled range (adult):   ",
    min(effect_adult$logRSS), "at radiance =",
    effect_adult$x_bt[which.min(effect_adult$logRSS)], "\n")
cat("Max logRSS within displayed x-range (subadult):",
    max(effect_sub$logRSS[effect_sub$x_bt <= 90]), "\n")
cat("Max logRSS over FULL modeled range (subadult): ",
    max(effect_sub$logRSS), "at radiance =",
    effect_sub$x_bt[which.max(effect_sub$logRSS)], "\n")
cat("Min logRSS over FULL modeled range (subadult): ",
    min(effect_sub$logRSS), "at radiance =",
    effect_sub$x_bt[which.min(effect_sub$logRSS)], "\n")

anyNA(effect_sub)
anyNA(effect_adult)
stopifnot(all(effect_sub$conf.low    <= effect_sub$logRSS))
stopifnot(all(effect_sub$conf.high   >= effect_sub$logRSS))
stopifnot(all(effect_adult$conf.low  <= effect_adult$logRSS))
stopifnot(all(effect_adult$conf.high >= effect_adult$logRSS))

# ── Build rug data frames ────────────────────────────────────────────────────
rug_df_sub <- OH_subadult_rsf_data %>%
  mutate(
    radiance_bt = avg_radiance_scl * radiance_sd + radiance_mean,
    point_type  = ifelse(use == 1, "Used", "Available")
  ) %>%
  select(radiance_bt, point_type)

rug_df_adult <- OH_adult_rsf_data %>%
  mutate(
    radiance_bt = avg_radiance_scl * radiance_sd + radiance_mean,
    point_type  = ifelse(use == 1, "Used", "Available")
  ) %>%
  select(radiance_bt, point_type)

# ── Panel N: Subadult radiance logRSS (spline, 3 knots, df = 2) ──────────────
p2 <- ggplot(effect_sub, aes(x = x_bt, y = logRSS)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.8) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
              fill = col_subadult, alpha = 0.3) +
  geom_line(color = col_subadult, linewidth = 1) +
  geom_rug(data = filter(rug_df_sub, point_type == "Available"),
           aes(x = radiance_bt, color = point_type),
           inherit.aes = FALSE, alpha = 1, linewidth = 0.3, sides = "b",
           length = unit(0.06, "npc")) +
  geom_rug(data = filter(rug_df_sub, point_type == "Used"),
           aes(x = radiance_bt, color = point_type),
           inherit.aes = FALSE, alpha = 1, linewidth = 0.3, sides = "t",
           length = unit(0.06, "npc")) +
  scale_color_manual(
    values = c("Used" = "#FA0080", "Available" = "#A59837"),
    name   = NULL
  ) +
  guides(color = guide_legend(override.aes = list(linewidth = 2, alpha = 1))) +
  scale_x_continuous(breaks = seq(0, 90, by = 30)) +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.1)) +
  coord_cartesian(xlim = c(0, 90), ylim = shared_ylim) +
  labs(
    x     = "Average radiance (nW/cm²/sr)",
    y     = NULL,
    title = "N) Subadult"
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

# ── Panel M: Adult radiance logRSS (linear) ──────────────────────────────────
p3 <- ggplot(effect_adult, aes(x = x_bt, y = logRSS)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.8) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
              fill = col_adult, alpha = 0.3) +
  geom_line(color = col_adult, linewidth = 1) +
  geom_rug(data = filter(rug_df_adult, point_type == "Available"),
           aes(x = radiance_bt, color = point_type),
           inherit.aes = FALSE, alpha = 1, linewidth = 0.3, sides = "b",
           length = unit(0.06, "npc")) +
  geom_rug(data = filter(rug_df_adult, point_type == "Used"),
           aes(x = radiance_bt, color = point_type),
           inherit.aes = FALSE, alpha = 1, linewidth = 0.3, sides = "t",
           length = unit(0.06, "npc")) +
  scale_color_manual(
    values = c("Used" = "#FA0080", "Available" = "#A59837"),
    name   = NULL
  ) +
  guides(color = guide_legend(override.aes = list(linewidth = 2, alpha = 1))) +
  scale_x_continuous(breaks = seq(0, 90, by = 30)) +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.1)) +
  coord_cartesian(xlim = c(0, 90), ylim = shared_ylim) +
  labs(
    x     = "Average radiance (nW/cm²/sr)",
    y     = "log-RSS",
    title = "M) Adult"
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
    title = "Ohio",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 22))
  )
combined_plot

ggsave("Ohio_ALAN_logRSS_111626.pdf", combined_plot,
       width = 10, height = 5.5, device = "pdf")
ggsave("Ohio_ALAN_logRSS_111626.png", combined_plot,
       width = 10, height = 5.5, device = "png", dpi = 300, bg = "white")
