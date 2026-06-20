# Bohachevsky
# https://www.sfu.ca/~ssurjano/boha.html
rm(list = ls())
library(tidyverse)
library(furrr)
library(ESSO)
library(latex2exp)
library(patchwork)
options(dplyr.summarise.inform = FALSE)

gene_Bohachevsky_data <- function(N) {
  x1 <- runif(N, -100, 100)
  x2 <- runif(N, -100, 100)
  
  y <- x1^2 + 2*x2^2 - 0.3*cos(3*pi*x1)*cos(4*pi*x2) + 0.3
  
  X <- cbind(x1, x2)
  p <- dim(X)[2]
  attributes(X) <- attributes(X)["dim"]
  colnames(X) <- paste0("X", 1:p)
  
  ch_square <- purrr::map_chr(1:p, \(x) paste0("I(X", x, "^2)"))
  ch_square <-
    purrr::reduce(ch_square, function(x, y)
      paste0(x, " + ", y))
  ch_formula <- paste0("~ ", ch_square, " + ", "(.)^2")
  
  Model_X <- apply(model.matrix(as.formula(ch_formula), data.frame(X)), 2, as.numeric)
  attributes(Model_X) <- attributes(Model_X)["dim"]
  list(
    X = X,
    Model_X = Model_X,
    y = y,
    N = N
  )
}
gene_Bohachevsky_grid <- function(one_dim_length) {
  X <- expand_grid(x1 = seq(-100, 100, length.out = one_dim_length),
                   x2 = seq(-100, 100, length.out = one_dim_length))
  y <- mutate(X, y = x1^2 + 2*x2^2 - 0.3*cos(3*pi*x1)*cos(4*pi*x2) + 0.3)[["y"]]
  X <- as.matrix(X)
  p <- dim(X)[2]
  attributes(X) <- attributes(X)["dim"]
  colnames(X) <- paste0("X", 1:p)
  
  ch_square <- purrr::map_chr(1:p, \(x) paste0("I(X", x, "^2)"))
  ch_square <-
    purrr::reduce(ch_square, function(x, y)
      paste0(x, " + ", y))
  ch_formula <- paste0("~ ", ch_square, " + ", "(.)^2")
  
  Model_X <- apply(model.matrix(as.formula(ch_formula), data.frame(X)), 2, as.numeric)
  attributes(Model_X) <- attributes(Model_X)["dim"]
  list(
    X = X,
    Model_X = Model_X,
    y = y,
    N = N
  )
}
get_mspe_simulation <- function(X, Model_X, y, n, Method, data_test, y_true) {
    if (Method == "OSUMC") {
      temp_Model_X <- scale_uniform(Model_X) * 2 - 1
      r0 <- max(n / 5, 100)
      temp_Model_X0 <- temp_Model_X[sample(1:nrow(temp_Model_X), r0, replace = TRUE), ]
      pi_OSUMC <- sqrt(colSums((MASS::ginv(crossprod(temp_Model_X0) / r0) %*% t(temp_Model_X))^2) / ncol(temp_Model_X))
      pi_OSUMC <- pi_OSUMC / sum(pi_OSUMC)
      index <- sample(1:nrow(X), n, TRUE, pi_OSUMC)

      Model_X_sub <- Model_X[index, ] / sqrt(pi_OSUMC[index] * nrow(X)); 
      y_sub <- y[index] / sqrt(pi_OSUMC[index] * nrow(X));
    } else if (Method == "LEV") {
      temp_Model_X <- scale_uniform(Model_X)*2 - 1
      shrinkage_alpha <- 0.9
      lev_prob <- shrinkage_alpha * apply(svd(temp_Model_X)[["u"]] , 1, crossprod) / ncol(temp_Model_X) + (1 - shrinkage_alpha) / nrow(temp_Model_X)
      lev_prob[which(lev_prob > 1)] <- 1
      index <- sample.int(nrow(Model_X), size = n, replace = TRUE, prob = lev_prob)
      Model_X_sub <- Model_X[index, ] / sqrt(n) / sqrt(lev_prob[index]); y_sub <- y[index] / sqrt(n) / sqrt(lev_prob[index])
    } else {
      temp_X <- scale_uniform(X) * 2 - 1
      index <- switch(
        Method,
        Full = 1:nrow(temp_X),
        ESSO = ESSO(temp_X, n, q = 3, t = 4, scale = FALSE),
        IBOSS_Second = IBOSS_Second(temp_X, n),
        OSS = OSS(temp_X, n, scale = FALSE),
        UNIF = Unif(nrow(temp_X), n)
      )
      Model_X_sub <- Model_X[index, ]; y_sub <- y[index];
    }

    p <- ncol(X)
    sub_beta <- lm.fit(x = Model_X_sub, y = y_sub)$coefficients
    sub_predict <- data_test %*% sub_beta
    return(data.frame(
      Method = Method,
      n = n,
      mspe = mean((sub_predict - y_true)^2)
    ))
}
get_mspe_single_simulation <- function(N, n_seq, data_test, y_true) {
  data <- gene_Bohachevsky_data(N)
  
  settings_single <-
    expand_grid(Method = c("ESSO", "IBOSS_Second", "OSUMC", "OSS", "LEV", "UNIF"),
                n = n_seq)
  
  result_single <- pmap_dfr(settings_single, function(Method, n)
    get_mspe_simulation(
      X = data[["X"]],
      Model_X = data[["Model_X"]],
      y = data[["y"]],
      n = n,
      Method = Method,
      data_test, 
      y_true
    ))
  return(result_single)
}

# Bohachevsky
N = 100000; times <- 500; cores <- 25; seed <- 123; set.seed(seed);
n_seq = seq(from = 200, to = 1000, by = 200);

N_test <- 10000
test_random_data <- gene_Bohachevsky_data(N_test)
data_random <- test_random_data[["Model_X"]]
y_random_true <- test_random_data[["y"]]

data_random <- apply(data_random, 2, as.numeric)
attributes(data_random) <- attributes(data_random)["dim"]

plan(multisession, workers = cores)
(before_time <- Sys.time())
result_origin_n <- furrr::future_map(1:times, \(x)
                                     get_mspe_single_simulation(N, n_seq, data_random, y_random_true),
                                     .options = furrr_options(seed = seed),
                                     .progress = TRUE)
(n_total_time <- Sys.time() - before_time)

result_multi_n <- result_origin_n %>%
  list_rbind() %>%
  mutate(
    across(c(Method, n), as.factor),
    Method = fct_recode(Method, "SIBOSS" = "IBOSS_Second"),
    Method = fct_relevel(Method, c("ESSO", "SIBOSS", "OSS", "LEV", "OSUMC", "UNIF")),
  ) %>%
  group_by(Method, n) %>%
  summarise(MSPE = mean(mspe, na.rm = TRUE))

fig_mspe <- result_multi_n |> 
  filter(!Method %in% c("OSS")) |>
  ggplot(aes(x = n, y = MSPE, color = Method, group = Method, shape = Method)) +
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
    legend.text = element_text(size = 13),
    legend.position = "right",
    legend.title = element_text(size = 14),
    strip.text = element_text(size = 14),
    panel.spacing = unit(1, "lines")
  ) +
  xlab(TeX("$n$"))
fig_mspe

ggsave(paste0("Figure_6", ".pdf"), fig_mspe, width = 7, height = 2.5, dpi = 600)

