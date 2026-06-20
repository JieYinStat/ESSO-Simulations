rm(list = ls())
library(tidyverse)
library(furrr)
library(ESSO)
library(latex2exp)
source("Auxiliary_Functions.R")
options(dplyr.summarise.inform = FALSE)

# Q-Q plot
N = 100000; p <- 10; Sigma = matrix(2.5, p, p) + diag(2.5, p); sigma = 1;
beta_true <-  rep(1, 1 + p + p + choose(p, 2));
times <- 500; cores <- 25; seed <- 123; set.seed(seed);
n <- 500;


distribute <- "Uniform"
plan(multisession, workers = cores)
beta_hat_Uniform <- furrr::future_map_dfr(1:times, function(s){
  data <- gene_data(N = N, p = p, Sigma = Sigma, sigma = sigma, beta_true = beta_true, distribute = distribute)
  X <- data[["X"]]; Model_X <- data[["Model_X"]]; y <- data[["y"]];
  index <- ESSO(X, n = n, q = 3, t = 4, scale = TRUE);
  Model_X_sub <- Model_X[index, ]; y_sub <- y[index];
  lm.fit(x = Model_X_sub, y = y_sub)$coefficients
}, .options = furrr_options(seed = seed), .progress = TRUE)

result_qqplot <- beta_hat_Uniform |>
  select(c(X1, `X3:X4`, `I(X9^2)`)) |>
  pivot_longer(cols = everything(), names_to = "Variable", values_to = "Estimate") |>
  mutate(Variable = factor(Variable, levels = c("X1", "X3:X4", "I(X9^2)")),
         Variable = recode(Variable,
                           "X1" = "beta[1]", "X3:X4" = "beta[34]",
                           "I(X9^2)" = "beta[99]"))

fig_qq <- result_qqplot |> ggplot(aes(sample = Estimate)) +
  facet_wrap(vars(Variable), ncol = 3, scales = "free",
             labeller = label_parsed) +
  stat_qq() +
  stat_qq_line(color = "red", linetype = "dashed") +
  labs(
    x = "Theoretical Quantiles",
    y = "Sample Quantiles"
  ) +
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
  )

ggsave(paste0("Figure_2", ".pdf"), fig_qq, width = 9, height = 3, dpi = 600)
