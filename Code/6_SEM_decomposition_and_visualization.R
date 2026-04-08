################################################################################
# Structural Equation Model: Effect Decomposition and Visualization
# songbird vocal activity ~ Stub treatment + vegetation mediators
#
# Author: ILT
# Date: 2026-01-06
#
# This script extracts coefficients from fitted piecewiseSEM models and
# generates decomposition tables and visualizations.
#
################################################################################

# =============================================================================
# SECTION 0: SETUP AND PACKAGES
# =============================================================================

library(piecewiseSEM)
library(lme4)
library(glmmTMB)
library(emmeans)
library(ggplot2)
library(ggdag)
library(dagitty)
library(dplyr)
library(tidyr)
library(patchwork)
library(boot)
library(broom.mixed)
library(readr)

# Set consistent theme for all plots
theme_set(theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  ))

# =============================================================================
# SECTION 0.1: MODEL SELECTION
# =============================================================================

# Select which model to analyze (change this to process different models)
# Options: "ALFL_150m", "LISP_50m", "LISP_150m", "DEJU_50m", "DEJU_150m"
MODEL_NAME <- "LISP_500m"

# Parse species and distance from model name
species_code <- sub("_.*", "", MODEL_NAME)
distance_buffer <- sub(".*_", "", MODEL_NAME)
distance_display <- ifelse(distance_buffer == "500m", "Unlimited distance", distance_buffer)

# Species full names for plot titles
species_names <- c(
  "ALFL" = "Alder Flycatcher",
  "LISP" = "Lincoln's Sparrow",
  "DEJU" = "Dark-eyed Junco",
  "CCSP" = "Clay-colored Sparrow"
)
species_full_name <- species_names[species_code]

cat(sprintf(
  "Processing model: %s (%s at %s buffer)\n",
  MODEL_NAME, species_full_name, distance_display
))

# =============================================================================
# SECTION 0.2: LOAD MODEL AND DATA
# =============================================================================

# Load the fitted piecewiseSEM model
model_path <- sprintf("2_Output/Model fits/%s_eco.rds", MODEL_NAME)
path_mod <- readRDS(model_path)

summary(path_mod)

# Load corresponding scaled covariate data
data_path <- sprintf("0_Data/Processed/VAR_covs_scaled_%s_per_loc.csv", distance_buffer)
model_data <- read_csv(data_path, show_col_types = FALSE)
cat(sprintf("Loaded data from: %s\n", data_path))
head(model_data)
# Ensure STB is a factor (required for emmeans)
model_data$STB <- factor(model_data$STB)

# Load unscaled original vegetation data for reference
original_veg_data <- read_csv(
  "0_Data/vegetation_covariates.csv",
  show_col_types = FALSE
)

# Create output directory if it doesn't exist
output_dir <- sprintf("2_Output/%s/%s", species_code, distance_buffer)
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
  cat(sprintf("Created output directory: %s\n", output_dir))
}

# =============================================================================
# SECTION 1: EXTRACT COEFFICIENTS FROM MODEL OUTPUT
# =============================================================================

# Extract coefficients dynamically from the piecewiseSEM model object.
# For categorical STB, the "effect" is the DIFFERENCE between levels.

# -----------------------------------------------------------------------------
# 1.0 Helper functions for coefficient extraction
# -----------------------------------------------------------------------------

#' Extract estimated marginal means for STB from a mediator model
#' @param model An lmer model object from the psem
#' @param mediator_name Name of the mediator variable (for labeling)
#' @param data The data frame used to fit the model (required for RDS models)
#' @param psem_coefs Coefficient table from piecewiseSEM (for p-values)
#' @return A tibble with STB=0 and STB=1 marginal means, SEs, and p-value
extract_mediator_emmeans <- function(model, mediator_name, data, psem_coefs) {
  emm <- emmeans(model, specs = "STB", data = data)
  emm_df <- as.data.frame(emm)

  # Get p-value from emmeans contrast (STB=1 vs STB=0)
  emm_contrast <- contrast(emm, method = "pairwise")
  contrast_summary <- summary(emm_contrast)
  p_val <- contrast_summary$p.value[1]

  tibble(
    mediator = mediator_name,
    stb_0 = emm_df$emmean[emm_df$STB == "0"],
    se_0 = emm_df$SE[emm_df$STB == "0"],
    stb_1 = emm_df$emmean[emm_df$STB == "1"],
    se_1 = emm_df$SE[emm_df$STB == "1"],
    p_value = p_val
  )
}

#' Extract estimated marginal means for STB from outcome (glmmTMB) model
#' @param model A glmmTMB model object
#' @param data The data frame used to fit the model (required for RDS models)
#' @return A list with STB=0 and STB=1 estimates on log scale
extract_outcome_emmeans <- function(model, data) {
  emm <- emmeans(model, specs = "STB", type = "link", data = data)
  emm_df <- as.data.frame(emm)

  list(
    stb_0 = emm_df$emmean[emm_df$STB == "0"],
    stb_1 = emm_df$emmean[emm_df$STB == "1"],
    se_0 = emm_df$SE[emm_df$STB == "0"],
    se_1 = emm_df$SE[emm_df$STB == "1"]
  )
}

#' Extract fixed effect coefficients from outcome model
#' @param model A glmmTMB model object
#' @param predictors Vector of predictor names to extract
#' @return A tibble with estimates, SEs, and p-values
extract_outcome_coefficients <- function(model, predictors) {
  # Get coefficient table from model summary
  coef_table <- summary(model)$coefficients$cond

  # Extract rows for specified predictors
  results <- lapply(predictors, function(pred) {
    if (pred %in% rownames(coef_table)) {
      tibble(
        predictor = pred,
        estimate = coef_table[pred, "Estimate"],
        se = coef_table[pred, "Std. Error"],
        p_value = coef_table[pred, "Pr(>|z|)"]
      )
    } else {
      warning(sprintf("Predictor '%s' not found in model", pred))
      NULL
    }
  })

  bind_rows(results)
}

# -----------------------------------------------------------------------------
# 1.1 Identify model components
# -----------------------------------------------------------------------------

# The psem object contains individual models as list elements
# Identify which model is which by checking response variables
cat("\nModel components in psem object:\n")
for (i in seq_along(path_mod)) {
  if (inherits(path_mod[[i]], "lm") || inherits(path_mod[[i]], "glmmTMB")) {
    response <- as.character(formula(path_mod[[i]])[[2]])
    cat(sprintf(
      "  [[%d]]: %s model for %s\n", i,
      class(path_mod[[i]])[1], response
    ))
  }
}

# Extract mediator models (lmer) and outcome model (glmmTMB)
mediator_models <- list()
outcome_model <- NULL
mediator_names <- c("shrub", "bare", "vol_late", "vol_early", "grass_forb", "leaf_litter")
mediator_proper <- c("shrub", "bare", "vol decayed CWD", "vol new CWD", "grass-forb", "leaf litter")
mediator_lookup <- setNames(mediator_proper, mediator_names)

for (i in seq_along(path_mod)) {
  if (inherits(path_mod[[i]], "lm")) {
    response <- as.character(formula(path_mod[[i]])[[2]])
    if (response %in% mediator_names) {
      mediator_models[[response]] <- path_mod[[i]]
    }
  } else if (inherits(path_mod[[i]], "glmmTMB")) {
    outcome_model <- path_mod[[i]]
  }
}

cat(sprintf(
  "\nFound %d mediator models and 1 outcome model\n",
  length(mediator_models)
))

# Extract piecewiseSEM coefficient table (contains p-values for all paths)
psem_coefs <- coefs(path_mod)
cat("\nPiecewiseSEM coefficient table:\n")
print(psem_coefs)

# -----------------------------------------------------------------------------
# 1.2 Mediator equations: STB effects on vegetation covariates
# -----------------------------------------------------------------------------

# Extract estimated marginal means at each STB level using emmeans
cat("\nExtracting mediator effects (a paths)...\n")
mediator_effects <- bind_rows(
  lapply(names(mediator_models), function(med_name) {
    extract_mediator_emmeans(mediator_models[[med_name]], med_name, model_data, psem_coefs)
  })
) %>%
  mutate(
    # Effect of STB on mediator (difference in means)
    a_path = stb_1 - stb_0,
    # SE of difference (assuming independence, conservative)
    a_se = sqrt(se_0^2 + se_1^2)
  )

# print(mediator_effects)
# write_csv(mediator_effects, file.path(
#   output_dir,
#   sprintf("mediator_effects_table_%s.csv", species_code)
# ))

# # -----------------------------------------------------------------------------
# 1.3 Outcome equation: Effects on species (Poisson, log-link)
# -----------------------------------------------------------------------------

# Extract continuous mediator effects (b paths) - slopes on log-count scale
b_path_predictors <- c(
  "shrub", "bare", "grass_forb", "leaf_litter", "vol_late", "vol_early", "doy"
)
b_paths <- extract_outcome_coefficients(outcome_model, b_path_predictors)

# Get emmeans and contrast p-value for the outcome model
stb_emm_outcome <- emmeans(outcome_model, specs = "STB", type = "link", data = model_data)
stb_emm_df <- as.data.frame(stb_emm_outcome)

# Get p-value from emmeans contrast (STB=1 vs STB=0)
stb_contrast <- contrast(stb_emm_outcome, method = "pairwise")
stb_contrast_summary <- summary(stb_contrast)
stb_direct_pval <- stb_contrast_summary$p.value[1]

stb_direct <- list(
  stb_0 = stb_emm_df$emmean[stb_emm_df$STB == "0"],
  stb_1 = stb_emm_df$emmean[stb_emm_df$STB == "1"],
  effect = stb_emm_df$emmean[stb_emm_df$STB == "1"] - stb_emm_df$emmean[stb_emm_df$STB == "0"],
  se_0 = stb_emm_df$SE[stb_emm_df$STB == "0"],
  se_1 = stb_emm_df$SE[stb_emm_df$STB == "1"],
  se_diff = sqrt(stb_emm_df$SE[stb_emm_df$STB == "0"]^2 + stb_emm_df$SE[stb_emm_df$STB == "1"]^2),
  p_value = stb_direct_pval
)


# =============================================================================
# SECTION 2: INDIRECT EFFECT CALCULATIONS
# =============================================================================

# For categorical X with continuous mediators:
# Indirect effect via mediator M = (mean_M|STB=1 - mean_M|STB=0) × β_M
# This is: a_path × b_path

# -----------------------------------------------------------------------------
# 2.1 Calculate indirect effects
# -----------------------------------------------------------------------------

indirect_effects <- mediator_effects %>%
  left_join(b_paths, by = c("mediator" = "predictor")) %>%
  mutate(
    # Indirect effect = a × b
    indirect = a_path * estimate,

    # SE of indirect effect using Sobel formula:
    # SE(ab) = sqrt(a²×SE(b)² + b²×SE(a)²)
    indirect_se = sqrt(a_path^2 * se^2 + estimate^2 * a_se^2),

    # Rate ratio for indirect effect
    indirect_rr = exp(indirect),

    # 95% CI (Wald)
    indirect_lower = indirect - 1.96 * indirect_se,
    indirect_upper = indirect + 1.96 * indirect_se,
    indirect_rr_lower = exp(indirect_lower),
    indirect_rr_upper = exp(indirect_upper),

    # Z-score and p-value
    z = indirect / indirect_se,
    p = 2 * pnorm(-abs(z))
  )

# -----------------------------------------------------------------------------
# 2.2 Effect decomposition summary
# -----------------------------------------------------------------------------

# Total indirect effect
total_indirect <- sum(indirect_effects$indirect)
total_indirect_se <- sqrt(sum(indirect_effects$indirect_se^2)) # Assumes independence

# Total effect = direct + total indirect
total_effect <- stb_direct$effect + total_indirect
total_effect_se <- sqrt(stb_direct$se_diff^2 + total_indirect_se^2)

# Create decomposition table (using species_code for dynamic labeling)

decomposition_table <- bind_rows(
  # Direct effect
  tibble(
    effect_type = "Direct",
    path = sprintf("STB → %s", species_code),
    beta_log = stb_direct$effect,
    se = stb_direct$se_diff,
    rate_ratio = exp(stb_direct$effect),
    ci_lower = exp(stb_direct$effect - 1.96 * stb_direct$se_diff),
    ci_upper = exp(stb_direct$effect + 1.96 * stb_direct$se_diff)
  ),

  # Individual indirect effects
  indirect_effects %>%
    transmute(
      effect_type = "Indirect",
      path = sprintf("STB → %s → %s", mediator_lookup[mediator], species_code),
      beta_log = indirect,
      se = indirect_se,
      rate_ratio = indirect_rr,
      ci_lower = indirect_rr_lower,
      ci_upper = indirect_rr_upper
    ),

  # Total indirect
  tibble(
    effect_type = "Total Indirect",
    path = "Sum of all indirect paths",
    beta_log = total_indirect,
    se = total_indirect_se,
    rate_ratio = exp(total_indirect),
    ci_lower = exp(total_indirect - 1.96 * total_indirect_se),
    ci_upper = exp(total_indirect + 1.96 * total_indirect_se)
  ),

  # Total effect
  tibble(
    effect_type = "Total",
    path = "Direct + All Indirect",
    beta_log = total_effect,
    se = total_effect_se,
    rate_ratio = exp(total_effect),
    ci_lower = exp(total_effect - 1.96 * total_effect_se),
    ci_upper = exp(total_effect + 1.96 * total_effect_se),
  )
)

# Convert b-paths to rate ratios with CIs for forest plot
b_path_table <- b_paths %>%
  mutate(
    proper_name = ifelse(predictor %in% names(mediator_lookup),
      mediator_lookup[predictor], predictor
    )
  ) %>%
  transmute(
    effect_type = "Mediator",
    path = sprintf("%s → %s", proper_name, species_code),
    beta_log = estimate,
    se = se,
    rate_ratio = exp(estimate),
    ci_lower = exp(estimate - 1.96 * se),
    ci_upper = exp(estimate + 1.96 * se)
  )

# Add b-paths to decomposition table (insert after Direct, before Indirect)
decomposition_table <- decomposition_table %>%
  bind_rows(b_path_table) %>%
  mutate(
    effect_type = factor(effect_type,
      levels = c("Direct", "Mediator", "Indirect", "Total Indirect", "Total")
    )
  ) %>%
  arrange(effect_type)

# =============================================================================
# SECTION 3: FOREST PLOT
# =============================================================================

# Prepare data for forest plot
forest_data <- decomposition_table %>%
  mutate(
    effect_type = factor(effect_type,
      levels = c("Direct", "Mediator", "Indirect", "Total Indirect", "Total")
    ),
    path = factor(path, levels = rev(path)),
    significant = ci_lower > 1 | ci_upper < 1
  )

# Create forest plot
forest_plot <- ggplot(forest_data, aes(x = rate_ratio, y = path)) +
  # Reference line at null effect (RR = 1)
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +

  # Confidence intervals
  geom_errorbarh(
    aes(xmin = ci_lower, xmax = ci_upper, color = effect_type),
    height = 0.2, linewidth = 0.8
  ) +

  # Point estimates
  geom_point(aes(color = effect_type, shape = significant), size = 4) +

  # Facet by effect type
  facet_grid(effect_type ~ ., scales = "free_y", space = "free_y") +

  # Log scale for rate ratios
  scale_x_log10(
    breaks = c(0.1, 0.25, 0.5, 1, 2, 4),
    labels = c("0.1", "0.25", "0.5", "1", "2", "4")
  ) +

  # Colors
  scale_color_manual(values = c(
    "Direct" = "#2166AC",
    "Mediator" = "#D95F02",
    "Indirect" = "#4DAC26",
    "Total Indirect" = "#762A83",
    "Total" = "#1B1B1B"
  )) +
  scale_shape_manual(values = c("FALSE" = 1, "TRUE" = 16)) +

  # Labels (dynamic based on species)
  labs(
    x = "Rate Ratio (95% CI)",
    y = NULL,
    title = sprintf(
      "%s (%s)",
      species_full_name, distance_display
    )
  ) +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(size = 12, face = "bold"),
    plot.caption = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    strip.text.y = element_text(angle = 0, hjust = 0, size = 13, face = "bold"),
    legend.position = "none",
    panel.grid.major.y = element_blank()
  )

print(forest_plot)

# Save forest plot to dynamic output directory
forest_plot_path <- file.path(
  output_dir,
  sprintf("full_forest_plot_%s.png", species_code)
)
ggsave(forest_plot_path, forest_plot, width = 7, height = 4, dpi = 300)


# =============================================================================
# SECTION 6: MARGINAL EFFECTS PLOTS
# =============================================================================

# Extract coefficients dynamically from b_paths for marginal effect calculations

# -----------------------------------------------------------------------------
# 6.0 Extract coefficients and compute reference values from data
# -----------------------------------------------------------------------------

# Extract beta coefficients from b_paths (already extracted from model)
beta_shrub <- b_paths$estimate[b_paths$predictor == "shrub"]
beta_bare <- b_paths$estimate[b_paths$predictor == "bare"]
beta_grass_forb <- b_paths$estimate[b_paths$predictor == "grass_forb"]
beta_leaf_litter <- b_paths$estimate[b_paths$predictor == "leaf_litter"]

beta_vol <- b_paths$estimate[b_paths$predictor == "vol"]
beta_vol_early <- b_paths$estimate[b_paths$predictor == "vol_early"]
beta_vol_late <- b_paths$estimate[b_paths$predictor == "vol_late"]

beta_doy <- b_paths$estimate[b_paths$predictor == "doy"]

# Extract standard errors for CI calculation
se_shrub <- b_paths$se[b_paths$predictor == "shrub"]
se_bare <- b_paths$se[b_paths$predictor == "bare"]
se_vol_early <- b_paths$se[b_paths$predictor == "vol_early"]
se_vol_late <- b_paths$se[b_paths$predictor == "vol_late"]
se_leaf_litter <- b_paths$se[b_paths$predictor == "leaf_litter"]
se_grass_forb <- b_paths$se[b_paths$predictor == "grass_forb"]


# Compute reference values (means) from the model data
ref_shrub <- mean(model_data$shrub, na.rm = TRUE)
ref_bare <- mean(model_data$bare, na.rm = TRUE)
ref_grass_forb <- mean(model_data$grass_forb, na.rm = TRUE)
ref_vol <- mean(model_data$vol, na.rm = TRUE)
ref_vol_early <- mean(model_data$vol_early, na.rm = TRUE)
ref_vol_late <- mean(model_data$vol_late, na.rm = TRUE)
ref_leaf_litter <- mean(model_data$leaf_litter, na.rm = TRUE)
ref_doy <- mean(model_data$doy, na.rm = TRUE)

cat("\nReference values (means from data):\n")
cat(sprintf(
  "  shrub: %.3f, bare: %.3f, grass: %.3f, vol: %.3f, doy: %.3f\n",
  ref_shrub, ref_bare, ref_grass_forb, ref_vol, ref_doy
))

# STB intercepts (from extracted emmeans)
intercept_stb0 <- stb_direct$stb_0
intercept_stb1 <- stb_direct$stb_1

# -----------------------------------------------------------------------------
# 6.1 Effect of shrub cover on outcome
# -----------------------------------------------------------------------------

# Generate prediction data
shrub_range <- seq(0, 0.7834, length.out = 100)

pred_data_shrub <- expand.grid(
  shrub = shrub_range,
  STB = factor(c("0", "1"))
) %>%
  mutate(
    # Base linear predictor (without intercepts)
    eta_base = beta_shrub * shrub +
      beta_doy * ref_doy,
    # Add STB-specific intercept
    eta = case_when(
      STB == "0" ~ intercept_stb0 + eta_base,
      STB == "1" ~ intercept_stb1 + eta_base
    ),
    # SE for the slope component (simplified: only accounts for shrub slope uncertainty)
    eta_se = se_shrub * abs(shrub - ref_shrub),
    # Predicted count with 95% CI
    predicted = exp(eta),
    ci_lower = exp(eta - 1.96 * eta_se),
    ci_upper = exp(eta + 1.96 * eta_se)
  )

# Determine effect direction for subtitle
shrub_effect_dir <- ifelse(beta_shrub < 0, "negative", "positive")
shrub_stb_dir <- ifelse(
  mediator_effects$a_path[mediator_effects$mediator == "shrub"] > 0,
  "increases", "decreases"
)

# Plot
shrub_effect_plot <- ggplot(
  pred_data_shrub,
  aes(x = shrub, y = predicted, color = STB, fill = STB)
) +
  coord_cartesian(ylim = c(min(pred_data_shrub$predicted), max(pred_data_shrub$predicted))) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(
    values = c("0" = "#E66101", "1" = "#5E3C99"),
    labels = c("No stubs", "Stubs"),
    name = NULL
  ) +
  scale_fill_manual(
    values = c("0" = "#E66101", "1" = "#5E3C99"),
    labels = c("No stubs", "Stubs"),
    name = NULL
  ) +
  labs(
    x = "Shrub (proportion)",
    y = sprintf("Predicted %s VAR", species_code),
    title = sprintf("%s (%s)", species_full_name, distance_display),
  ) +
  theme(
    legend.position = c(0.8, 0.8),
    legend.text = element_text(size = 14),
    text = element_text(size = 14),
    plot.title = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black")
  )

print(shrub_effect_plot)
ggsave(
  file.path(output_dir, sprintf("shrub_effect_%s.png", species_code)),
  shrub_effect_plot,
  width = 5, height = 4, dpi = 300
)

# -----------------------------------------------------------------------------
# 6.3 Effect of late-decay CWD volume on outcome
# -----------------------------------------------------------------------------

# Get unscaled vol values for late decay class from original data
original_vol_late <- original_veg_data %>%
  filter(decayclass == "late") %>%
  pull(vol)

# Calculate scaling parameters from model_data to back-transform
# The scaled vol_late in model_data corresponds to unscaled vol for late decay
vol_late_mean <- mean(original_vol_late, na.rm = TRUE)
vol_late_sd <- sd(original_vol_late, na.rm = TRUE)

# Use actual unscaled data range for vol_late
vol_late_unscaled_range <- seq(min(original_vol_late, na.rm = TRUE),
  max(original_vol_late, na.rm = TRUE),
  length.out = 100
)

# Convert unscaled to scaled for predictions
vol_late_scaled_range <- (vol_late_unscaled_range - vol_late_mean) / vol_late_sd

pred_data_vol_late <- expand.grid(
  vol_late_scaled = vol_late_scaled_range,
  STB = factor(c("0", "1"))
) %>%
  mutate(
    # Back-transform to unscaled for plotting
    vol_late_unscaled = vol_late_scaled * vol_late_sd + vol_late_mean,
    eta_base = beta_leaf_litter * ref_leaf_litter +
      beta_vol_early * ref_vol_early +
      beta_vol_late * vol_late_scaled +
      beta_doy * ref_doy,
    eta = case_when(
      STB == "0" ~ intercept_stb0 + eta_base,
      STB == "1" ~ intercept_stb1 + eta_base
    ),
    eta_se = se_vol_late * abs(vol_late_scaled - ref_vol_late),
    predicted = exp(eta),
    ci_lower = exp(eta - 1.96 * eta_se),
    ci_upper = exp(eta + 1.96 * eta_se)
  )

vol_late_effect_plot <- ggplot(
  pred_data_vol_late,
  aes(x = vol_late_unscaled, y = predicted, color = STB, fill = STB)
) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(
    values = c("0" = "#E66101", "1" = "#5E3C99"),
    labels = c("No stubs", "Stubs"),
    name = NULL
  ) +
  scale_fill_manual(
    values = c("0" = "#E66101", "1" = "#5E3C99"),
    labels = c("No stubs", "Stubs"),
    name = NULL
  ) +
  labs(
    x = expression(paste("Late-decay CWD volume (", m^3, "/ha)")),
    y = sprintf("Predicted %s VAR", species_code),
    title = sprintf("%s (%s)", species_full_name, distance_display)
  ) +
  theme(
    legend.position = c(0.8, 0.8),
    text = element_text(size = 14),
    legend.text = element_text(size = 14),
    plot.title = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black")
  )
print(vol_late_effect_plot)

ggsave(
  file.path(output_dir, sprintf("vol_late_effect_%s.png", species_code)),
  vol_late_effect_plot,
  width = 5, height = 4, dpi = 300
)

# -----------------------------------------------------------------------------
# 6.3.1 Effect of leaf litter on outcome (DEJU)
# -----------------------------------------------------------------------------

# Extract beta and SE for leaf_litter
beta_leaf_litter <- b_paths$estimate[b_paths$predictor == "leaf_litter"]
se_leaf_litter <- b_paths$se[b_paths$predictor == "leaf_litter"]
ref_leaf_litter <- mean(model_data$leaf_litter, na.rm = TRUE)

# Extract vol_early and vol_late coefficients (specific to DEJU model)
beta_vol_early <- b_paths$estimate[b_paths$predictor == "vol_early"]
beta_vol_late <- b_paths$estimate[b_paths$predictor == "vol_late"]
ref_vol_early <- mean(model_data$vol_early, na.rm = TRUE)
ref_vol_late <- mean(model_data$vol_late, na.rm = TRUE)

# Use actual data range for leaf_litter
leaf_litter_range <- seq(0, 0.8334, length.out = 100)

pred_data_leaf_litter <- expand.grid(
  leaf_litter = leaf_litter_range,
  STB = factor(c("0", "1"))
) %>%
  mutate(
    # Only use predictors in the DEJU model: leaf_litter, vol_early, vol_late, doy
    eta_base = beta_leaf_litter * leaf_litter +
      beta_vol_early * ref_vol_early +
      beta_vol_late * ref_vol_late +
      beta_doy * ref_doy,
    eta = case_when(
      STB == "0" ~ intercept_stb0 + eta_base,
      STB == "1" ~ intercept_stb1 + eta_base
    ),
    eta_se = se_leaf_litter * abs(leaf_litter - ref_leaf_litter),
    predicted = exp(eta),
    ci_lower = exp(eta - 1.96 * eta_se),
    ci_upper = exp(eta + 1.96 * eta_se)
  )

leaf_litter_effect_plot <- ggplot(
  pred_data_leaf_litter,
  aes(x = leaf_litter, y = predicted, color = STB, fill = STB)
) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(
    values = c("0" = "#E66101", "1" = "#5E3C99"),
    labels = c("No stubs", "Stubs"),
    name = NULL
  ) +
  scale_fill_manual(
    values = c("0" = "#E66101", "1" = "#5E3C99"),
    labels = c("No stubs", "Stubs"),
    name = NULL
  ) +
  labs(
    x = "Leaf litter (proportion)",
    y = sprintf("Predicted %s VAR", species_code),
    title = sprintf("%s (%s)", species_full_name, distance_display)
  ) +
  theme(
    legend.position = c(0.8, 0.8),
    legend.text = element_text(size = 14),
    text = element_text(size = 14),
    plot.title = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black")
  )

print(leaf_litter_effect_plot)

ggsave(
  file.path(output_dir, sprintf("leaf_litter_effect_%s.png", species_code)),
  leaf_litter_effect_plot,
  width = 5, height = 4, dpi = 300
)

# -----------------------------------------------------------------------------
# 6.4 Combined marginal effects panel
# -----------------------------------------------------------------------------

combined_marginal <- shrub_effect_plot +
  # (bare_effect_plot + theme(axis.title.y = element_blank())) +
  (vol_late_effect_plot + theme(axis.title.y = element_blank())) +
  plot_layout(guides = "collect") +
  plot_annotation() &
  theme(legend.position = "bottom")

print(combined_marginal)

marginal_plot_path <- file.path(
  output_dir,
  sprintf("marginal_effects_%s.png", species_code)
)
ggsave(marginal_plot_path, combined_marginal, width = 6, height = 3, dpi = 300)

# =============================================================================
# SECTION 7: DIRECT TREATMENT EFFECT VISUALIZATION
# =============================================================================

# This shows the direct effect of STB, holding mediators at their mean values

stb_direct_plot <- tibble(
  STB = factor(c("0", "1"), levels = c("0", "1")),
  estimate = c(stb_direct$stb_0, stb_direct$stb_1),
  se = c(stb_direct$se_0, stb_direct$se_1)
) %>%
  mutate(
    predicted = exp(estimate +
      beta_shrub * ref_shrub +
      beta_bare * ref_bare +
      beta_grass * ref_grass),
    ci_lower = exp((estimate - 1.96 * se) +
      beta_shrub * ref_shrub +
      beta_bare * ref_bare +
      beta_grass * ref_grass),
    ci_upper = exp((estimate + 1.96 * se) +
      beta_shrub * ref_shrub +
      beta_bare * ref_bare +
      beta_grass * ref_grass)
  ) %>%
  ggplot(aes(x = STB, y = predicted, fill = STB)) +
  geom_col(width = 0.6, color = "black") +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0.2) +
  scale_fill_manual(
    values = c("0" = "#E66101", "1" = "#5E3C99"),
    labels = c("No stubs", "Stubs")
  ) +
  labs(
    y = sprintf("Predicted %s VAR", species_code),
    title = sprintf("Direct effect, %s (%s)", species_full_name, distance_display)
  ) +
  scale_x_discrete(labels = c("0" = "No stub", "1" = "Stub"), name = NULL) +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 12, face = "bold"),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black")
  )

print(stb_direct_plot)

direct_plot_path <- file.path(
  output_dir,
  sprintf("direct_effect_%s.png", species_code)
)
ggsave(direct_plot_path, stb_direct_plot, width = 4, height = 3, dpi = 300)

# =============================================================================
# SECTION 8: SUPPRESSION VISUALIZATION
# =============================================================================

# Demonstrate the suppression/consistency effect visually
# Determine if suppression pattern exists
is_suppression <- sign(stb_direct$effect) != sign(total_indirect)

# Calculate annotation y position based on data
annot_y <- max(abs(stb_direct$effect), abs(total_indirect)) * 0.8

suppression_plot <- decomposition_table %>%
  filter(effect_type %in% c("Direct", "Total Indirect", "Total")) %>%
  mutate(
    effect_type = factor(effect_type,
      levels = c("Direct", "Total Indirect", "Total")
    ),
    bar_color = case_when(
      beta_log > 0 ~ "positive",
      beta_log < 0 ~ "negative"
    )
  ) %>%
  ggplot(aes(x = effect_type, y = beta_log, fill = bar_color)) +
  geom_col(width = 0.6, color = "black") +
  geom_hline(yintercept = 0, linetype = "solid", color = "black") +
  geom_errorbar(
    aes(ymin = beta_log - 1.96 * se, ymax = beta_log + 1.96 * se),
    width = 0.2
  ) +
  scale_fill_manual(
    values = c("positive" = "#2166AC", "negative" = "#B2182B"),
    guide = "none"
  ) +
  labs(
    x = NULL,
    y = "Effect size (log scale)",
    title = sprintf("%s (%s)", species_full_name, distance_display)
  ) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    axis.text.x = element_text(size = 13),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

print(suppression_plot)

suppression_plot_path <- file.path(
  output_dir,
  sprintf("suppression_%s.png", species_code)
)
ggsave(suppression_plot_path, suppression_plot, width = 5, height = 4, dpi = 300)

# =============================================================================
# SECTION 9: EXPORT DECOMPOSITION TABLE
# =============================================================================

# Format table for publication
pub_table <- decomposition_table %>%
  mutate(
    across(c(beta_log, se), ~ sprintf("%.3f", .)),
    rate_ratio = sprintf("%.2f", rate_ratio),
    ci_95 = sprintf("[%.2f, %.2f]", ci_lower, ci_upper)
  ) %>%
  select(
    `Effect Type` = effect_type,
    Path = path,
    `β (log)` = beta_log,
    SE = se,
    `Rate Ratio` = rate_ratio,
    `95% CI` = ci_95
  )

print(pub_table, n = Inf)

# Write to CSV in output directory
decomp_table_path <- file.path(
  output_dir,
  sprintf("decomposition_table_%s.csv", species_code)
)
write.csv(pub_table, decomp_table_path, row.names = FALSE)
