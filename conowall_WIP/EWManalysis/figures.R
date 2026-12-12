library(mgcv)
library(ggplot2)
library(dplyr)
library(scales)
library(patchwork)

# Helper: compute response-scale predictions + 95% CIs on the link scale
predict_gam_ci <- function(model, newdata) {
  pred <- predict(
    model,
    newdata = newdata,
    type = "link",
    se.fit = TRUE,
    exclude = c("s(DOW_parent)", "s(treatment_year)")
  )
  ilink <- family(model)$linkinv
  newdata %>%
    mutate(
      fit   = ilink(pred$fit),
      lower = ilink(pred$fit - 1.96 * pred$se.fit),
      upper = ilink(pred$fit + 1.96 * pred$se.fit)
    )
}

# Reference medians for holding non-plotted covariates constant
ref_vals <- list(
  yrs.post.tx    = median(pi.ewmlks$yrs.post.tx, na.rm = TRUE),
  prcnt_LZ       = median(pi.ewmlks$prcnt_LZ, na.rm = TRUE),
  preEWM_foo     = median(pi.ewmlks$preEWM_foo, na.rm = TRUE),
  YSI            = median(pi.ewmlks$YSI, na.rm = TRUE),
  cytrt          = median(pi.ewmlks$cytrt, na.rm = TRUE),
  DOW_parent     = pi.ewmlks$DOW_parent[1],
  treatment_year = pi.ewmlks$treatment_year[1]
)

# Observed survey-level EWM frequency
obs_df <- pi.ewmlks %>%
  mutate(obs_ewm_foo = myriophyllum_spicatum / station_count)

# ==============================================================================
# PANEL A: Years Post-Treatment Partial Curve (p = 0.033)
# ==============================================================================
grid_yrs <- data.frame(
  yrs.post.tx    = seq(min(pi.ewmlks$yrs.post.tx, na.rm = TRUE),
                       max(pi.ewmlks$yrs.post.tx, na.rm = TRUE), length.out = 100),
  prcnt_LZ       = ref_vals$prcnt_LZ,
  preEWM_foo     = ref_vals$preEWM_foo,
  YSI            = ref_vals$YSI,
  cytrt          = ref_vals$cytrt,
  DOW_parent     = ref_vals$DOW_parent,
  treatment_year = ref_vals$treatment_year
) %>% predict_gam_ci(ewm_6, .)

p_yrs <- ggplot(grid_yrs, aes(x = yrs.post.tx, y = fit)) +
  geom_jitter(
    data = obs_df,
    aes(x = yrs.post.tx, y = obs_ewm_foo),
    inherit.aes = FALSE,
    width = 0.1, alpha = 0.25, size = 1.5, color = "gray35"
  ) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#2b8cbe", alpha = 0.25) +
  geom_line(color = "#08589e", linewidth = 1.1) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, NA)) +
  labs(
    title = "A. Response n years after treatment (p = 0.033)",
    x = "Years Post-Treatment",
    y = "Predicted EWM FOO"
  ) +
  theme_minimal(base_size = 11)

# ==============================================================================
# PANEL B: Percent Littoral Zone Partial Curve (p = 0.055)
# ==============================================================================
grid_lz <- data.frame(
  yrs.post.tx    = ref_vals$yrs.post.tx,
  prcnt_LZ       = seq(min(pi.ewmlks$prcnt_LZ, na.rm = TRUE),
                       max(pi.ewmlks$prcnt_LZ, na.rm = TRUE), length.out = 100),
  preEWM_foo     = ref_vals$preEWM_foo,
  YSI            = ref_vals$YSI,
  cytrt          = ref_vals$cytrt,
  DOW_parent     = ref_vals$DOW_parent,
  treatment_year = ref_vals$treatment_year
) %>% predict_gam_ci(ewm_6, .)

p_lz <- ggplot(grid_lz, aes(x = prcnt_LZ, y = fit)) +
  geom_point(
    data = obs_df,
    aes(x = prcnt_LZ, y = obs_ewm_foo),
    inherit.aes = FALSE,
    alpha = 0.25, size = 1.5, color = "gray35"
  ) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#238b45", alpha = 0.25) +
  geom_line(color = "#005a32", linewidth = 1.1) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, NA)) +
  labs(
    title = "B. proportion of littoral zone treated (p = 0.055)",
    x = "Percent Littoral Zone",
    y = NULL
  ) +
  theme_minimal(base_size = 11)

# ==============================================================================
# PANEL C: Pre-Treatment EWM FOO Partial Curve (p = 0.053)
# ==============================================================================
grid_pre <- data.frame(
  yrs.post.tx    = ref_vals$yrs.post.tx,
  prcnt_LZ       = ref_vals$prcnt_LZ,
  preEWM_foo     = seq(min(pi.ewmlks$preEWM_foo, na.rm = TRUE),
                       max(pi.ewmlks$preEWM_foo, na.rm = TRUE), length.out = 100),
  YSI            = ref_vals$YSI,
  cytrt          = ref_vals$cytrt,
  DOW_parent     = ref_vals$DOW_parent,
  treatment_year = ref_vals$treatment_year
) %>% predict_gam_ci(ewm_6, .)

p_pre <- ggplot(grid_pre, aes(x = preEWM_foo, y = fit)) +
  geom_point(
    data = obs_df,
    aes(x = preEWM_foo, y = obs_ewm_foo),
    inherit.aes = FALSE,
    alpha = 0.25, size = 1.5, color = "gray35"
  ) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#d95f0e", alpha = 0.25) +
  geom_line(color = "#993404", linewidth = 1.1) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, NA)) +
  labs(
    title = "C. Initial EWM FOO (p = 0.053)",
    x = "Pre-Treatment EWM FOO",
    y = NULL
  ) +
  theme_minimal(base_size = 11)

# ==============================================================================
# COMBINE INTO 3-PANEL ROW
# ==============================================================================
fig_ewm_1d <- (p_yrs | p_lz | p_pre) +
  plot_annotation(
    title = "Drivers of post-treatment EWM occurrence (model = ewm_6)",
  )

print(fig_ewm_1d)
ggsave("conowall_WIP/figures/fig_ewm_6_1d.png", fig_ewm_1d, width = 12, height = 4.2, dpi = 300)

library(mgcv)
library(ggplot2)
library(dplyr)

library(mgcv)
library(ggplot2)
library(dplyr)

# Helper: response-scale predictions on the log link (random effects excluded)
predict_gam_resp <- function(model, newdata) {
  pred <- predict(
    model,
    newdata = newdata,
    type = "link",
    se.fit = FALSE,
    exclude = c("s(DOW_parent)", "s(treatment_year)")
  )
  ilink <- family(model)$linkinv
  newdata %>%
    mutate(fit = ilink(pred))
}

# 1. Build high-resolution 200 x 200 prediction grid
grid_nrich <- expand.grid(
  pre.richness   = seq(min(pi.ewmlks$pre.richness, na.rm = TRUE),
                       max(pi.ewmlks$pre.richness, na.rm = TRUE), length.out = 200),
  prcnt_LZ       = seq(min(pi.ewmlks$prcnt_LZ, na.rm = TRUE),
                       max(pi.ewmlks$prcnt_LZ, na.rm = TRUE), length.out = 200),
  preEWM_foo     = median(pi.ewmlks$preEWM_foo, na.rm = TRUE),
  cytrt          = median(pi.ewmlks$cytrt, na.rm = TRUE),
  yrs.post.tx    = median(pi.ewmlks$yrs.post.tx, na.rm = TRUE),
  station_count  = median(pi.ewmlks$station_count, na.rm = TRUE),
  survey_DOY     = median(pi.ewmlks$survey_DOY, na.rm = TRUE),
  DOW_parent     = pi.ewmlks$DOW_parent[1],
  treatment_year = pi.ewmlks$treatment_year[1]
)

# 2. Clip strictly to the outer convex hull of observed data (zero interior holes)
obs_xy   <- na.omit(pi.ewmlks[, c("pre.richness", "prcnt_LZ")])
hull_idx <- chull(obs_xy$pre.richness, obs_xy$prcnt_LZ)
hull_mat <- as.matrix(obs_xy[c(hull_idx, hull_idx[1]), ])

inside <- in.out(
  bnd = hull_mat,
  x   = as.matrix(grid_nrich[, c("pre.richness", "prcnt_LZ")])
)

grid_nrich <- grid_nrich[inside, ] %>%
  predict_gam_resp(nrich_6, .)

# 3. Plot smooth, hole-free heatmap
p_nrich_heat <- ggplot(grid_nrich, aes(x = pre.richness, y = prcnt_LZ, fill = fit)) +
  geom_raster(interpolate = TRUE) +
  geom_contour(aes(z = fit), color = "white", alpha = 0.85, bins = 7, linewidth = 0.45) +
  geom_point(
    data = pi.ewmlks,
    aes(x = pre.richness, y = prcnt_LZ, size = station_count),
    inherit.aes = FALSE,
    shape = 21, fill = "white", color = "black", alpha = 0.65, stroke = 0.5
  ) +
  scale_fill_viridis_c(
    option = "viridis",
    name = "Predicted\nNative Richness"
  ) +
  scale_size_continuous(range = c(1.3, 3.8), name = "Stations") +
  labs(
    title = "Baseline Native Richness × Littoral Zone Interaction (nrich_6)",
    subtitle = "Expected native species count within observed covariate hull (other predictors held at medians)",
    x = "Pre-Treatment Native Species Richness (pre.richness)",
    y = "Percent Littoral Zone (prcnt_LZ)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    legend.position = "right"
  )

print(p_nrich_heat)
# ggsave("fig_nrich_6_heatmap.png", p_nrich_heat, width = 7.5, height = 5.5, dpi = 300)