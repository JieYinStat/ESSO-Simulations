rm(list = ls())
library(tidyverse)
library(furrr)
library(ESSO)
library(latex2exp)
library(patchwork)
source("Auxiliary_Functions.R")
options(dplyr.summarise.inform = FALSE)

N = 100000; p <- 10; Sigma = matrix(2.5, p, p) + diag(2.5, p); sigma = 1;
times <- 500; cores <- 25; seed <- 123; set.seed(seed);
n_seq = seq(from = 200, to = 1000, by = 200);
Method_seq <- c("ESSO", "IBOSS_Second", "OSS", "LEV", "UNIF", "OSUMC")

list(generate_beta_true(p, setting = 1), generate_beta_true(p, setting = 2),
     generate_beta_true(p, setting = 3), generate_beta_true(p, setting = 4),
     generate_beta_true(p, setting = 5))
settings <- expand_grid(distribute = c("LogNormal", "t", "Mix", "Uniform"),
                        beta_true_type = c("Type-1", "Type-2", "Type-3", "Type-4")) %>%
  slice(rep(1:n(), times = times))
settings <- settings[sample.int(nrow(settings)), ]

plan(multisession, workers = cores)
(before_time <- Sys.time())
result_origin_n <- furrr::future_pmap(settings, function(distribute, beta_true_type)
  get_metric_single_simulation(
    N = N,
    p = p,
    Sigma = Sigma,
    sigma = sigma,
    beta_true = NULL,
    distribute = distribute,
    n_seq = n_seq,
    Method_seq = Method_seq,
    beta_true_type = beta_true_type
  ), .options = furrr_options(seed = seed), .progress = TRUE)
(n_total_time <- Sys.time() - before_time)

result_variable_selection <- result_origin_n %>%
  list_rbind() %>%
  mutate(
    across(c(Method, n, distribute, beta_true_type), as.factor),
    Method = fct_recode(Method, "SIBOSS" = "IBOSS_Second"),
    Method = fct_relevel(Method, c(
      "ESSO", "SIBOSS", "OSS", "LEV", "OSUMC", "UNIF"
    )),
    Distribute = fct_relevel(distribute, c("Uniform", "t", "LogNormal", "Mix"))
  )%>%
  select(Method, n, distribute, beta_true_type, mse,sensitivity, specificity) |> 
  rename(Distribute = distribute,
         MSE = mse,
         Sensitivity = sensitivity,
         Specificity = specificity) |> 
  filter(Distribute == "Uniform", n == "400", beta_true_type %in% c("Type-1", "Type-2", "Type-3", "Type-4")) |> 
  pivot_longer(cols = c("Sensitivity", "Specificity", "MSE"), names_to= "Metric", values_to = "Value") |> 
  mutate(Metric = fct_relevel(Metric, c("Sensitivity", "Specificity", "MSE")),
         beta_true_type = fct_recode(beta_true_type,
                                 "Setting 1" = "Type-1",
                                 "Setting 2" = "Type-2",
                                 "Setting 3" = "Type-3",
                                 "Setting 4" = "Type-4"))

fig_variable_selection <- result_variable_selection |> 
  ggplot(aes(
    x = Method,
    y = Value,
    color = Method,
    group = Method
  )) + 
  facet_grid(rows = vars(Metric), cols = vars(beta_true_type), scales = "free") +
  geom_boxplot() +
  theme_bw(base_size = 14) +
  theme(
    plot.margin = margin(0, 0, 0, 0),
    plot.background  = element_blank(),
    panel.background = element_blank(),
    text = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text = element_text(size = 12),
    plot.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 14),
    strip.text = element_text(size = 14),
    panel.spacing = unit(1, "lines"),
    legend.position = "bottom",
    legend.box.margin = margin(t = 0, r = 0, b = 0, l = 0),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank()
  ) +
  guides(color = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))
fig_variable_selection


ggsave(paste0("Figure_5", ".pdf"), fig_variable_selection, width = 8, height = 6, dpi = 600)
