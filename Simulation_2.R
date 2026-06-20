rm(list = ls())
library(tidyverse)
library(furrr)
library(ESSO)
library(latex2exp)
library(patchwork)
source("Auxiliary_Functions.R")
options(dplyr.summarise.inform = FALSE)

N_seq <- seq(from = 100000, to = 500000, by = 100000);
n <- 1000; p <- 10; Sigma = matrix(2.5, p, p) + diag(2.5, p); sigma = 1;
beta_true <-  rep(1, 1 + p + p + choose(p, 2));
times <- 500; cores = 25; seed <- 123; set.seed(seed);
Method_seq <- c("ESSO", "IBOSS_Second", "OSS", "LEV", "UNIF", "OSUMC")
settings <- expand_grid(distribute =  c("LogNormal", "t", "Mix", "Uniform"),
                        N = N_seq) %>%
  slice(rep(1:n(), times = times))
settings <- settings[sample.int(nrow(settings)), ]
plan(multisession, workers = cores)

(before_time <- Sys.time())
result_multi_N_origin <- furrr::future_pmap(settings, function(distribute, N)
  cbind(get_metric_single_simulation(N = N, test_number = test_number, p = p,
                                  Sigma = Sigma, sigma = sigma,
                                  beta_true = beta_true, distribute = distribute,
                                  n_seq = n, Method_seq = Method_seq),
        N = N),
  .options = furrr_options(seed = seed),
  .progress = TRUE)

result_multi_N <- result_multi_N_origin %>%
  list_rbind() %>%
  mutate(across(c(Method, distribute), as.factor),
         Method = fct_recode(Method, "SIBOSS" = "IBOSS_Second"),
         Method = fct_relevel(Method, c("ESSO", "SIBOSS", "OSS", "LEV", "OSUMC", "UNIF")),
         Distribute = fct_relevel(distribute,  c("Uniform", "t", "LogNormal", "Mix"))) %>%
  group_by(Method, N, Distribute) %>%
  summarise(MSE = mean(mse, na.rm = TRUE),
            MSE_quad_intercept = mean(mse_quad_intercept, na.rm = TRUE)) |>
  mutate(N = as.numeric(N))
(N_time <- Sys.time() - before_time)


fig_estimate_log_multi_different_N <- result_multi_N |>
  filter(Distribute %in% c("Uniform", "t", "LogNormal", "Mix")) |>
  ggplot(aes(x = N, y = log(MSE), color = Method, group = Method, shape = Method)) +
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
  scale_x_continuous(
    breaks = c(1e5, 2e5, 3e5, 4e5,5e5),
    labels = c(1, 2, 3, 4, 5)) +
  xlab("")

fig_estimate_log_multi_different_N_quad_intercept <- result_multi_N |>
  filter(Distribute %in% c("Uniform", "t", "LogNormal", "Mix")) |>
  ggplot(aes(x = N, y = log(MSE_quad_intercept), color = Method, group = Method, shape = Method)) +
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
  scale_x_continuous(
    breaks = c(1e5, 2e5, 3e5, 4e5, 5e5),
    labels = c(1, 2, 3, 4, 5)) +
  ylab(TeX("log ($MSE_Q$)")) +
  xlab(TeX("N ($\\times 10^{5}$)"))

fig_N <- fig_estimate_log_multi_different_N / fig_estimate_log_multi_different_N_quad_intercept

ggsave(paste0("Figure_4", ".pdf"), fig_N, width = 9, height = 5, dpi = 600)
