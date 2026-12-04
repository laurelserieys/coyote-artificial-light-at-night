# =============================================================================
# Chicago_Forest_Plot.R
#
#   Render the coefficient forest plot for this study area.
#
# Study area    : Chicago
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

load(file.path(data_root, "Coyote_RSF_Rdata_Files", "Chicago", "Chicago_Adult_Hyp3.rdata"))
load(file.path(data_root, "Coyote_RSF_Rdata_Files", "Chicago", "Chicago_Subadult_Hyp2.rdata"))

# NOTE: The two age classes use DIFFERENT ALAN hypotheses:
#       Adult    = Hyp3 (spline)    -> Chicago_adult_hyp3
#       Subadult = Hyp2 (quadratic) -> Chicago_subadult_hyp2
#       Both fit with glmmTMB with (1|year) + (1|id).
#
#       Only the subadult ALAN terms (linear + quadratic) are plotted. The
#       adult spline basis coefficients are dropped from this figure; the adult
#       ALAN response is shown in the effect plot instead. All other covariates
#       are plotted for both age classes.

# ── Colour palette ───────────────────────────────────────────────────────────
col_subadult <- "#3D737A"   # teal
col_adult    <- "#7A3D5D"   # purple

# ── Inspect the raw coefficient names first ──────────────────────────────────
names(fixef(Chicago_adult_hyp3)$cond)
names(fixef(Chicago_subadult_hyp2)$cond)

# ── Term labels ──────────────────────────────────────────────────────────────
term_labels <- c(
  "dist_developed_log_scl" = "Distance to developed",
  "dist_wetland_log_scl"   = "Distance to wetland",
  "dist_water_log_scl"     = "Distance to water",
  "dist_road_log_scl"      = "Distance to roads",
  "ndvi_scl"               = "NDVI",
  "avg_radiance_scl"       = "ALAN (linear term)",
  "I(avg_radiance_scl^2)"  = "ALAN (quadratic term)"
)

# ── Pull fixed effects from each model ───────────────────────────────────────
# component == "cond" keeps the conditional model and drops any dispersion row.
# drop_alan = TRUE removes every avg_radiance term (used for the adult spline).
get_coefs <- function(model, label, drop_alan = FALSE) {
  out <- broom.mixed::tidy(model, effects = "fixed", conf.int = TRUE) %>%
    filter(component == "cond", !grepl("Intercept", term))
  if (drop_alan) out <- filter(out, !grepl("avg_radiance", term))
  out %>%
    mutate(
      age_class = label,
      term_raw  = term,
      term      = unname(term_labels[term])
    )
}

coef_subadult <- get_coefs(Chicago_subadult_hyp2, "Subadult")
coef_adult    <- get_coefs(Chicago_adult_hyp3,    "Adult", drop_alan = TRUE)

coef_df <- bind_rows(coef_subadult, coef_adult) %>%
  mutate(age_class = factor(age_class, levels = c("Subadult", "Adult")))

# Fail loudly if any coefficient did not get a label, rather than plotting a
# raw variable name or dropping it
unlabelled <- unique(coef_df$term_raw[is.na(coef_df$term)])
if (length(unlabelled))
  stop("These terms have no entry in term_labels: ",
       paste(unlabelled, collapse = ", "))

# ── Term ordering (bottom of panel to top) ───────────────────────────────────
# Only terms actually present in the models are kept, so nothing leaves a gap.
term_order_full <- c(
  "Distance to roads",
  "NDVI",
  "Distance to water",
  "Distance to wetland",
  "Distance to developed",
  "ALAN (quadratic term)",
  "ALAN (linear term)"
)
term_order <- term_order_full[term_order_full %in% coef_df$term]

# Dodge only rows that have both age classes; the ALAN rows (subadult only)
# sit centred on their row.
coef_df <- coef_df %>%
  mutate(
    term     = factor(term, levels = term_order),
    term_num = as.numeric(term)
  ) %>%
  group_by(term) %>%
  mutate(n_class = n_distinct(age_class)) %>%
  ungroup() %>%
  mutate(
    y_dodge = case_when(
      n_class == 1            ~ term_num,
      age_class == "Subadult" ~ term_num + 0.15,
      age_class == "Adult"    ~ term_num - 0.15
    )
  )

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
    title = "B) Chicago, Illinois"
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

# ── Check the plotted values before saving ───────────────────────────────────
coef_df %>%
  select(age_class, term_raw, term, estimate, conf.low, conf.high) %>%
  arrange(age_class, term) %>%
  print(n = Inf)

ggsave("Chicago_rsf_forest_plot_111026.pdf", p1,
       width = 8, height = 7, device = "pdf")
ggsave("Chicago_rsf_forest_plot_111026.png", p1,
       width = 8, height = 7, device = "png", dpi = 300, bg = "white")
