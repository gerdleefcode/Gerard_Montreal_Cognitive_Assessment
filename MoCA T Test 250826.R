# ------------------------------------------------------------
# MoCA T Test for "T Test Cleaned 22vs23.csv"
# RStudio: 2025.05.0+496
# By Lee Cheuk Man Gerard
# Date: 11th September, 2025
# ------------------------------------------------------------

# Divert output to a file named "Gerard_CFA_Output.txt"
sink("Gerard_MoCA_T_Test_Y14&N16_Output_250918.txt")

library(tidyverse)
library(car)         # Levene's test
library(effectsize)  # d, g, Glass' delta + CIs
library(janitor)     # clean names

# 1) Read data
dat_raw <- readr::read_csv("T Test Cleaned 14vs16.csv", show_col_types = FALSE)

# Clean column names to safe snake_case (matches code below)
dat <- dat_raw |> clean_names()

# Ensure Group is a factor with Y first (so differences are Y - N)
dat <- dat |>
  mutate(group = factor(group, levels = c("Y", "N")))

# Variables to analyze in this order
vars <- c(
  "adjusted_r1_mo_ca_marks",
  "adjusted_r2_mo_ca_marks",
  "adjusted_r3_mo_ca_marks",
  "r2_r1_adjusted",
  "r3_r2_adjusted",
  "r3_r1_adjusted"
)

# Helper to pull vectors by variable name
v <- function(var) dat[[var]]

# 2) Group Statistics
group_stats <- purrr::map_dfr(vars, function(var) {
  dat |>
    group_by(group) |>
    summarise(
      N    = sum(!is.na(.data[[var]])),
      Mean = mean(.data[[var]], na.rm = TRUE),
      SD   = sd(.data[[var]],   na.rm = TRUE),
      SE   = SD / sqrt(N),
      .groups = "drop"
    ) |>
    mutate(Variable = var, .before = 1)
})

# 3) Independent Samples Test (Levene + t-tests) -----------------------------
ind_tests <- purrr::map_dfr(vars, function(var) {
  y <- v(var)
  g <- dat$group
  
  # Descriptives per group
  y1 <- y[g == "Y"]; y2 <- y[g == "N"]
  n1 <- sum(!is.na(y1)); n2 <- sum(!is.na(y2))
  m1 <- mean(y1, na.rm = TRUE); m2 <- mean(y2, na.rm = TRUE)
  s1 <- sd(y1,   na.rm = TRUE); s2 <- sd(y2,   na.rm = TRUE)
  mdiff <- m1 - m2
  
  # Levene's test
  lev <- car::leveneTest(y ~ g, center = mean)
  F_lev <- lev[1, "F value"]
  p_lev <- lev[1, "Pr(>F)"]
  
  # Equal variances assumed (Student)
  sp2 <- ((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / (n1 + n2 - 2)
  sp  <- sqrt(sp2)
  se_equal <- sp * sqrt(1/n1 + 1/n2)
  t_equal  <- mdiff / se_equal
  df_equal <- n1 + n2 - 2
  p_equal  <- 2 * pt(-abs(t_equal), df_equal)
  ci_equal <- mdiff + qt(0.975, df_equal) * c(-se_equal, se_equal)
  
  # Equal variances NOT assumed (Welch)
  tt_welch <- t.test(y ~ g, var.equal = FALSE, conf.level = 0.95)
  t_welch  <- as.numeric(tt_welch$statistic)
  df_welch <- unname(tt_welch$parameter)
  p_welch  <- tt_welch$p.value
  ci_welch <- as.numeric(tt_welch$conf.int)
  se_welch <- abs(mdiff / t_welch)
  
  tibble(
    Variable = var,
    `Levene_F` = F_lev,
    `Levene_p` = p_lev,
    Assumption = "Equal variances assumed",
    t = t_equal, df = df_equal, p_two_tailed = p_equal,
    Mean_Difference = mdiff, Std_Error_Difference = se_equal,
    CI_Lower = ci_equal[1], CI_Upper = ci_equal[2]
  ) |>
    bind_rows(
      tibble(
        Variable = var,
        `Levene_F` = F_lev,
        `Levene_p` = p_lev,
        Assumption = "Equal variances not assumed",
        t = t_welch, df = df_welch, p_two_tailed = p_welch,
        Mean_Difference = mdiff, Std_Error_Difference = se_welch,
        CI_Lower = ci_welch[1], CI_Upper = ci_welch[2]
      )
    )
})

# 4) Effect sizes
# - Cohen's d: pooled SD
# - Hedges' g: small-sample correction to d
# - Glass's delta: SD of control group (N) as denominator
effect_sizes <- purrr::map_dfr(vars, function(var) {
  # Means/SDs for the standardizers
  y <- v(var); g <- dat$group
  y1 <- y[g == "Y"]; y2 <- y[g == "N"]
  n1 <- sum(!is.na(y1)); n2 <- sum(!is.na(y2))
  s1 <- sd(y1, na.rm = TRUE); s2 <- sd(y2, na.rm = TRUE)
  sp <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / (n1 + n2 - 2))
  
  # Cohen's d
  d_obj <- effectsize::cohens_d(
    as.formula(paste0(var, " ~ group")),
    data = dat, pooled_sd = TRUE, hedges.correction = FALSE, ci = 0.95
  )
  # Hedges' g
  g_obj <- effectsize::hedges_g(
    as.formula(paste0(var, " ~ group")),
    data = dat, ci = 0.95
  )
  # Glass's delta (use N as control/baseline)
  gl_obj <- effectsize::glass_delta(
    as.formula(paste0(var, " ~ group")),
    data = dat, baseline = "N", ci = 0.95
  )
  
  bind_rows(
    tibble(
      Variable = var, Measure = "Cohen's d",
      Standardizer = sp,
      Point_Estimate = d_obj$Cohens_d,
      CI_Lower = d_obj$CI_low, CI_Upper = d_obj$CI_high
    ),
    tibble(
      Variable = var, Measure = "Hedges' correction",
      # Hedges' g uses the pooled SD with J correction to the estimate,
      # report the pooled SD as the "Standardizer".
      Standardizer = sp * (1),  # display pooled SD; estimate is corrected
      Point_Estimate = g_obj$Hedges_g,
      CI_Lower = g_obj$CI_low, CI_Upper = g_obj$CI_high
    ),
    tibble(
      Variable = var, Measure = "Glass's delta",
      Standardizer = s2,  # SD of control group (N)
      Point_Estimate = gl_obj$Glass_delta,
      CI_Lower = gl_obj$CI_low, CI_Upper = gl_obj$CI_high
    )
  )
})

# 5) Nicely formatted output -------------------------------------------------
round3 <- function(x) signif(x, 3)

group_stats_out <- group_stats |>
  mutate(across(where(is.numeric), round3)) |>
  arrange(match(Variable, vars), group)

ind_tests_out <- ind_tests |>
  mutate(across(where(is.numeric), round3)) |>
  arrange(match(Variable, vars),
          factor(Assumption, levels = c("Equal variances assumed",
                                        "Equal variances not assumed")))

effect_sizes_out <- effect_sizes |>
  mutate(across(where(is.numeric), round3)) |>
  arrange(match(Variable, vars),
          factor(Measure, levels = c("Cohen's d",
                                     "Hedges' correction",
                                     "Glass's delta")))

# Print to console
cat("\n=== Group Statistics ===\n")
print(group_stats_out, n = Inf)

cat("\n=== Independent Samples Test ===\n")
print(ind_tests_out, n = Inf)

cat("\n=== Independent Samples Effect Sizes ===\n")
print(effect_sizes_out, n = Inf)

# Optionally, write to CSVs:
# readr::write_csv(group_stats_out, "group_statistics.csv")
# readr::write_csv(ind_tests_out, "independent_samples_test.csv")
# readr::write_csv(effect_sizes_out, "independent_samples_effect_sizes.csv")

# Stop diverting output and return to the console
sink()