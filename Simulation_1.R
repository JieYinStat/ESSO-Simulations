rm(list = ls())
library(tidyverse)
library(furrr)
library(ESSO)
library(glue)
library(latex2exp)
library(patchwork)
source("Auxiliary_Functions.R")
options(dplyr.summarise.inform = FALSE)

# Simulation 1
N = 100000; p <- 10; Sigma = matrix(2.5, p, p) + diag(2.5, p); sigma = 1;
beta_true <-  rep(1, 1 + p + p + choose(p, 2));
times <- 500; cores <- 25; seed <- 123; set.seed(seed);
n_seq = seq(from = 200, to = 1000, by = 200);
Method_seq <- c("ESSO", "IBOSS_Second", "OSS", "LEV", "UNIF", "OSUMC")
settings <- expand_grid(distribute = c("LogNormal", "t", "Mix", "Uniform")) %>%
  slice(rep(1:n(), times = times))
settings <- settings[sample.int(nrow(settings)), ]

plan(multisession, workers = cores)
(before_time <- Sys.time())
result_origin_n <- furrr::future_pmap(settings, function(distribute)
  get_metric_single_simulation(
    N = N,
    p = p,
    Sigma = Sigma,
    sigma = sigma,
    beta_true = beta_true,
    distribute = distribute,
    n_seq = n_seq,
    Method_seq = Method_seq,
    beta_true_type = NULL
  ), .options = furrr_options(seed = seed), .progress = TRUE)
(n_total_time <- Sys.time() - before_time)

result_raw_n <- result_origin_n %>%
  list_rbind() %>%
  mutate(
    across(c(Method, n, distribute), as.factor),
    Method = fct_recode(Method, "SIBOSS" = "IBOSS_Second"),
    Method = fct_relevel(Method, c(
      "ESSO", "SIBOSS", "OSS", "LEV", "OSUMC", "UNIF"
    )),
    Distribute = fct_relevel(distribute, c("Uniform", "t", "LogNormal", "Mix"))
  )

result_scalar_n  <- result_raw_n %>%
  group_by(Method, n, Distribute) %>%
  summarise(MSE = mean(mse, na.rm = TRUE),
            MSE_quad_intercept = mean(mse_quad_intercept, na.rm = TRUE),
            BIAS = mean(BIAS, na.rm = TRUE),
            ESE = mean(ESE, na.rm = TRUE),
            CP = mean(CP, na.rm = TRUE))

result_se_n <- result_raw_n |>
  select(
    Method, n, Distribute,
    starts_with("beta_hat_")
  ) |>
  pivot_longer(
    starts_with("beta_hat_"),
    names_to = "term",
    values_to = "beta_hat"
  ) |>
  group_by(Method, n, Distribute, term) |>
  summarise(
    SE_j = sd(beta_hat, na.rm = TRUE),
    R_eff = sum(!is.na(beta_hat)),
    .groups = "drop"
  ) |>
  group_by(Method, n, Distribute) |>
  summarise(
    SE = mean(SE_j, na.rm = TRUE),
    R_min = min(R_eff),
    .groups = "drop"
  )

result_multi_n <- result_scalar_n |>
  left_join(
    result_se_n,
    by = c("Method", "n", "Distribute")
  )

fig_estimate_log_multi_different_n <- result_multi_n |>
  filter(Distribute %in% c("Uniform", "t", "LogNormal", "Mix")) |>
  ggplot(aes(x = n, y = log(MSE), color = Method, group = Method, shape = Method)) +
  facet_wrap(vars(Distribute), ncol = 4, scales = "free") +
  geom_line() +
  geom_point() +
  theme_bw(base_size = 14) +
  theme(
    plot.margin = margin(0, 0, 0, 0),
    plot.background  = element_blank(),
    panel.background = element_blank(),
    text = element_text(size = 14),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text = element_text(size = 12),
    plot.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    legend.position = "none",
    legend.title = element_text(size = 14),
    strip.text = element_text(size = 14),
    panel.spacing = unit(1, "lines")
  ) +
  xlab("")

fig_estimate_log_multi_different_n_quad_intercept <- result_multi_n |>
  filter(Distribute %in% c("Uniform", "t", "LogNormal", "Mix")) |>
  ggplot(aes(x = n, y = log(MSE_quad_intercept), color = Method, group = Method, shape = Method)) +
  facet_wrap(vars(Distribute), ncol = 4, scales = "free") +
  geom_line() +
  geom_point() +
  theme_bw(base_size = 14) +
  theme(
    plot.margin = margin(0, 0, 0, 0),
    plot.background  = element_blank(),
    panel.background = element_blank(),
    text = element_text(size = 14),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text = element_text(size = 12),
    plot.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    legend.position = "bottom",
    legend.box.margin = margin(t = 0, r = 0, b = 0, l = 0),
    legend.margin      = margin(4, 4, 4, 4),
    legend.title = element_text(size = 14),
    strip.text = element_text(size = 14),
    panel.spacing = unit(1, "lines")
  ) +
  guides(color = guide_legend(nrow = 1), shape = guide_legend(nrow = 1)) +
  ylab(TeX("$log$ ($MSE_Q$)")) +
  xlab(TeX("$n$"))
fig_n <- fig_estimate_log_multi_different_n /
  fig_estimate_log_multi_different_n_quad_intercept

ggsave(paste0("Figure_3", ".pdf"), fig_n, width = 9, height = 5, dpi = 600)

# Table 1
fmt_math <- function(x, digits = 3) {
  sprintf("$%.*f$", digits, x)
}
fmt_bias  <- function(x) fmt_math(x, digits = 3)
fmt_other <- function(x) fmt_math(x, digits = 3)
make_block <- function(df_n) {
  make_row <- function(var, fmt_fun, label = var) {
    values <- df_n %>%
      pull({{var}}) %>%
      fmt_fun()
    paste("&", label, "&", paste(values, collapse = " & "), "\\\\")
  }
  c(
    make_row("BIAS", fmt_bias,  "BIAS ($\\times 10^{-4}$)"),
    make_row("SE",   fmt_other),
    make_row("ESE",  fmt_other),
    make_row("CP",   fmt_other)
  )
}

## Uniform Distribution
dat_uni <- result_multi_n %>%
  filter(Distribute == "Uniform") %>%
  mutate(
    BIAS   = BIAS * 1e4
  ) %>%
  arrange(n, Method)

latex_body <- dat_uni %>%
  split(.$n) %>%
  lapply(function(df_n) {
    n_val <- unique(df_n$n)
    rows  <- make_block(df_n)

    c(
      sprintf("\\multirow{4}{*}{$%s$}", n_val),
      rows,
      "\\midrule"
    )
  }) %>%
  unlist()
cat(paste(latex_body, collapse = "\n"))

## t Distribution
dat_t <- result_multi_n %>%
  filter(Distribute == "t") %>%
  mutate(
    BIAS   = BIAS * 1e4
  ) %>%
  arrange(n, Method)
latex_body <- dat_t %>%
  split(.$n) %>%
  lapply(function(df_n) {
    n_val <- unique(df_n$n)
    rows  <- make_block(df_n)

    c(
      sprintf("\\multirow{4}{*}{$%s$}", n_val),
      rows,
      "\\midrule"
    )
  }) %>%
  unlist()
cat(paste(latex_body, collapse = "\n"))
