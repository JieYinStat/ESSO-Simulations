# Power Consumption of Tetouan City
# https://archive.ics.uci.edu/dataset/849/power+consumption+of+tetouan+city
rm(list = ls())
library(tidyverse)
library(furrr)
library(ESSO)
library(latex2exp)
library(kableExtra)
options(dplyr.summarise.inform = FALSE)

data_origin <- read_csv("power.csv") |>
  select(!c(DateTime)) |>
  rename(y = `Zone 2  Power Consumption`) |>
  select(!c(`Zone 1 Power Consumption`, `Zone 3  Power Consumption`))

X <- scale(as.matrix(select(data_origin, !y)))
y <- scale(data_origin[["y"]])

attributes(X) <- attributes(X)["dim"]
colnames(X) <- c(paste0("X", 1:ncol(X)))

ch_square <- purrr::map_chr(colnames(X), \(x) paste0("I(", x, "^2)"))
ch_square <- purrr::reduce(ch_square, function(x, y) paste0(x, " + ", y))
ch_formula <- paste0("~ ", ch_square, " + ", "(.)^2")

Model_X <- model.matrix(as.formula(ch_formula), data.frame(X))
attributes(Model_X) <- attributes(Model_X)["dim"]

n_seq <- c(seq(from = 200, to = 2000, by = 100))
times <- 500; seed = 123; cores = 25;
full_beta <- lm.fit(x = Model_X, y = y)$coefficients


mse <- function(true_beta, estimate_beta) {
  mean((true_beta - estimate_beta) ^ 2)
}

get_mse_real <- function(X, Model_X, y, n, Method, beta_true) {
  if (Method == "OSUMC") {
    r0 <- max(n / 5, 100)
    Model_X0 <- Model_X[sample(1:nrow(Model_X), r0, replace = TRUE), ]
    pi_OSUMC <- sqrt(colSums((MASS::ginv(crossprod(Model_X0) / r0) %*% t(Model_X))^2) / ncol(Model_X0))
    pi_OSUMC <- pi_OSUMC / sum(pi_OSUMC)

    index <- sample(1:nrow(X), n, TRUE, pi_OSUMC)
    Model_X_sub <- Model_X[index, ] / sqrt(pi_OSUMC[index] * nrow(X));
    y_sub <- y[index] / sqrt(pi_OSUMC[index] * nrow(X));
  } else if (Method == "LEV") {
    shrinkage_alpha <- 0.9
    lev_prob <- shrinkage_alpha * apply(svd(Model_X)[["u"]] , 1, crossprod) / ncol(Model_X) + (1 - shrinkage_alpha) / nrow(Model_X)
    lev_prob[which(lev_prob > 1)] <- 1
    index <- sample.int(nrow(Model_X), size = n, replace = TRUE, prob = lev_prob)
    Model_X_sub <- Model_X[index, ] / sqrt(n) / sqrt(lev_prob[index]); y_sub <- y[index] / sqrt(n) / sqrt(lev_prob[index])
  } else {
    temp_X <- scale_uniform(X) * 2 - 1
    index <- switch(
      Method,
      ESSO = ESSO(temp_X, n, q = 3, t = 4, scale = FALSE),
      IBOSS_Second = IBOSS_Second(temp_X, n),
      OSS = OSS(temp_X, n, scale = FALSE),
      UNIF = Unif(nrow(temp_X), n)
    )


    Model_X_sub <- Model_X[index, ]; y_sub <- y[index]
  }
  p <- ncol(X)
  sub_beta <- lm.fit(x = Model_X[index,], y = y[index])$coefficients
  return(data.frame(
    mse = mse(beta_true, sub_beta),
    mse_quad_intercept = mse(beta_true[1:(p+1)], sub_beta[1:(p+1)]),
    Method = Method,
    n = n
  ))
}
method_seq <- c("ESSO", "IBOSS_Second", "OSS", "LEV", "UNIF", "OSUMC")
settings <- expand_grid(Method = method_seq, n = n_seq) %>%
  slice(rep(1:n(), times = times))
settings <- settings[sample.int(nrow(settings)),]

plan(multisession, workers = cores)
(before_time <- Sys.time())
result_origin_power <- furrr::future_pmap(settings, function(Method, n)
  get_mse_real(X = X, Model_X = Model_X, y = y,
               n = n, Method = Method, beta_true = full_beta),
  .options = furrr_options(seed = seed),
  .progress = TRUE) %>%
  list_rbind()
(power_time <- Sys.time() - before_time)

result_power <- result_origin_power |>
  mutate(across(c(Method, n), as.factor),
         Method = fct_recode(Method, "SIBOSS" = "IBOSS_Second"),
         Method = fct_relevel(Method, c(
           "ESSO", "SIBOSS", "OSS", "LEV", "OSUMC", "UNIF"
         ))) %>%
  group_by(Method, n) %>%
  select(Method, n, mse, mse_quad_intercept) |>
  summarise(MSE = mean(mse, na.rm = TRUE),
            MSE_quad_intercept = mean(mse_quad_intercept, na.rm = TRUE)) |>
  pivot_longer(cols = c("MSE", "MSE_quad_intercept"), names_to= "Metric", values_to = "Value") |>
  mutate(Metric = fct_relevel(Metric, c("MSE", "MSE_quad_intercept")))

fig_estimate_power <- result_power |>
  filter(n %in% c(500, 700, 900, 1100, 1300)) |>
  ggplot(aes(x = n, y = log(Value), color = Method, group = Method, shape = Method)) +
  facet_wrap(vars(Metric), scales = "free",
             labeller = labeller(Metric = c(
                 MSE   = "log(MSE)",
                 MSE_quad_intercept = "log(MSE_Q)"))) +
  geom_line() +
  geom_point() +
  theme_bw(base_size = 14) +
  theme(
    plot.margin = margin(0, 0, 0, 0),
    plot.background  = element_blank(),
    panel.background = element_blank(),
    text = element_text(size = 14),
    axis.title.x = element_text(size = 13),
    axis.title.y = element_text(size = 14),
    axis.text = element_text(size = 12),
    plot.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 14),
    strip.text = element_text(size = 14),
    panel.spacing = unit(1, "lines"),
    legend.position = "bottom",
    legend.box.margin = margin(t = 0, r = 0, b = 0, l = 0)
  ) +
  guides(color = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))
fig_estimate_power

ggsave(paste0("Figure_7", ".pdf"), fig_estimate_power, width = 9, height = 3.5, dpi = 600)
