# Toy example
gene_X_ModelX <- function(N, p, Sigma, distribute) {
  X <- switch(
    distribute,
    t = mvtnorm::rmvt(N, Sigma, rep(0, p), df = 2),
    LogNormal = compositions::rlnorm.rplus(N, rep(0, p), Sigma),
    Mix = rbind(
      MASS::mvrnorm(N / 5, rep(1, p), Sigma),
      mvtnorm::rmvt(N / 5, Sigma, rep(1, p), df = 2),
      mvtnorm::rmvt(N / 5, Sigma, rep(1, p), df = 3),
      compositions::rlnorm.rplus(N / 5, rep(0, p), Sigma),
      matrix(runif(N / 5 * p, 0, 2), N / 5, p)
    )[sample.int(N),],
    Uniform = matrix(runif(N * p, 0, 2), N, p)
  )
  attributes(X) <- attributes(X)["dim"]
  colnames(X) <- paste0("X", 1:p)

  ch_square <- purrr::map_chr(1:p, \(x) paste0("I(X", x, "^2)"))
  ch_square <-
    purrr::reduce(ch_square, function(x, y)
      paste0(x, " + ", y))
  ch_formula <- paste0("~ ", ch_square, " + ", "(.)^2")

  Model_X <- model.matrix(as.formula(ch_formula), data.frame(X))
  return(list(X = X, Model_X = Model_X))
}

get_index <- function(X, Model_X, Method, n, ...) {
  N <- nrow(X)
  index <- switch(
    Method,
    Full = 1:nrow(X),
    IBOSS_Second = IBOSS_Second(X, n),
    OSS = OSS(X, n, scale = TRUE),
    UNIF = Unif(nrow(X), n),
    ESSO = ESSO(X, n, q = 3, t = 4, scale = TRUE)
  )
  Selected <- rep("NOT", times = N)
  Selected[index] <- "YES"
  return(data.frame(
    X,
    Selected = factor(Selected),
    Method = factor(Method),
    n = factor(n)
  ))
}

# Simulation
mse <- function(true_beta, estimate_beta) {
  mean((true_beta - estimate_beta) ^ 2)
}

gene_X <- function(N, p, Sigma, distribute) {
  X <- switch(
    distribute,
    LogNormal = compositions::rlnorm.rplus(N, rep(0, p), Sigma),
    t = mvtnorm::rmvt(N, Sigma, rep(0, p), df = 2),
    Mix = rbind(
      MASS::mvrnorm(N / 5, rep(1, p), Sigma),
      mvtnorm::rmvt(N / 5, Sigma, rep(1, p), df = 2),
      mvtnorm::rmvt(N / 5, Sigma, rep(1, p), df = 3),
      compositions::rlnorm.rplus(N / 5, rep(0, p), Sigma),
      matrix(runif(N / 5 * p, 0, 2), N / 5, p)
    )[sample.int(N), ],
    Uniform = matrix(runif(N * p, 0, 2), N, p)
  )
  attributes(X) <- attributes(X)["dim"]
  colnames(X) <- paste0("X", 1:p)
  return(X)
}

gene_data <- function(N, p, Sigma, sigma, beta_true, distribute) {
  X <- gene_X(N, p, Sigma, distribute)

  ch_square <- purrr::map_chr(1:p, \(x) paste0("I(X", x, "^2)"))
  ch_square <-
    purrr::reduce(ch_square, function(x, y)
      paste0(x, " + ", y))
  ch_formula <- paste0("~ ", ch_square, " + ", "(.)^2")

  Model_X <- model.matrix(as.formula(ch_formula), data.frame(X))
  y <- Model_X %*% beta_true + rnorm(N, 0, sigma)
  list(
    X = X,
    Model_X = Model_X,
    y = y,
    N = N,
    distribute = distribute
  )
}

get_metric_simulation <-
  function(X,
           Model_X,
           y,
           n,
           Method,
           beta_true,
           distribute,
           beta_true_type,
           ...) {
    tryCatch({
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
        shrinkage_alpha <- 0.9
        lev_prob <- shrinkage_alpha * apply(svd(Model_X)[["u"]] , 1, crossprod) / ncol(Model_X) + (1 - shrinkage_alpha) / nrow(Model_X)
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
        Model_X_sub <- Model_X[index, ]; y_sub <- y[index]
      }

      df_step <- as.data.frame(Model_X_sub)
      df_step$y <- y_sub

      sub_lm <- lm(y ~ . - 1, data = df_step)
      sub_beta <- sub_lm$coefficients
      sub_rss <- sum(sub_lm$residuals^2)
      sub_sigma_hat <- sqrt(sub_rss / (nrow(Model_X_sub) - ncol(Model_X_sub)))

      Model_XtX_sub_inv <- tryCatch(
        solve(crossprod(Model_X_sub)),
        error = function(e) MASS::ginv(crossprod(Model_X_sub))
      )

      sub_se_hat <- sqrt(diag(Model_XtX_sub_inv) * sub_sigma_hat^2)

      z_quantile <- 1.96
      sub_cover <- abs(sub_beta - beta_true) <= z_quantile * sub_se_hat

      true_nonzero <- beta_true != 0
      true_zero    <- beta_true == 0

      beta_col_names <- sprintf("beta_hat_%03d", seq_len(ncol(Model_X)))

      if (!is.null(beta_true_type)) {
        step_lm <- step(sub_lm, direction = "both", trace = 0, k = 2)

        selected <- rep(FALSE, ncol(Model_X_sub))
        names(selected) <- colnames(Model_X_sub)

        mm_names <- colnames(model.matrix(step_lm))
        mm_names_clean <- gsub("`", "", mm_names)

        valid_names <- intersect(mm_names_clean, colnames(Model_X_sub))
        selected[valid_names] <- TRUE

        idx <- 2:length(beta_true)

        TP <- sum(selected[idx] & true_nonzero[idx])
        FN <- sum(!selected[idx] & true_nonzero[idx])
        TN <- sum(!selected[idx] & true_zero[idx])
        FP <- sum(selected[idx] & true_zero[idx])

        sensitivity  <- TP / (TP + FN)
        specificity  <- TN / (TN + FP)
        p <- ncol(X)
        output <- data.frame(
          mse = mse(beta_true, sub_beta),
          mse_quad_intercept = mse(beta_true[1:(p+1)], sub_beta[1:(p+1)]),
          BIAS = mean(sub_beta - beta_true),
          ESE = mean(sub_se_hat),
          CP = mean(sub_cover),
          sensitivity = sensitivity,
          specificity = specificity,
          Method = Method,
          n = n,
          distribute = distribute,
          beta_true_type = beta_true_type
        )
        output[beta_col_names] <- as.list(as.numeric(sub_beta))
        return(output)
      }

      output <- data.frame(
        mse = mse(beta_true, sub_beta),
        mse_quad_intercept = mse(beta_true[1:(p+1)], sub_beta[1:(p+1)]),
        BIAS = mean(sub_beta - beta_true),
        ESE = mean(sub_se_hat),
        CP = mean(sub_cover),
        Method = Method,
        n = n,
        distribute = distribute
      )
      output[beta_col_names] <- as.list(as.numeric(sub_beta))
      return(output)

    }, error = function(e) {
      if (!is.null(beta_true_type)) {
        output <- data.frame(
          mse = NA,
          mse_quad_intercept = NA,
          BIAS = NA,
          ESE = NA,
          CP = NA,
          sensitivity = NA,
          specificity = NA,
          Method = Method,
          n = n,
          distribute = distribute,
          beta_true_type = beta_true_type
        )
        output[beta_col_names] <- as.list(NA)
        return(output)
      } else {
        output <- data.frame(
          mse = NA,
          mse_quad_intercept = NA,
          BIAS = NA,
          ESE = NA,
          CP = NA,
          Method = Method,
          n = n,
          distribute = distribute
        )
        output[beta_col_names] <- as.list(NA)
        return(output)
      }
    })
  }

get_metric_single_simulation <-
  function(N,
           p,
           Sigma,
           sigma,
           beta_true = NULL,
           distribute,
           n_seq,
           Method_seq,
           beta_true_type = NULL,
           ...) {
    if (is.null(beta_true)) {
      beta_true <- switch(
        beta_true_type,
        "Type-1" = generate_beta_true(p, setting = 1),
        "Type-2" = generate_beta_true(p, setting = 2),
        "Type-3" = generate_beta_true(p, setting = 3),
        "Type-4" = generate_beta_true(p, setting = 4)
      )
    }
    data <- gene_data(N, p, Sigma, sigma, beta_true, distribute)

    settings_single <-
      expand_grid(Method = Method_seq,
                  n = n_seq)

    result_single <- pmap_dfr(settings_single, function(Method, n)
      get_metric_simulation(
        X = data[["X"]],
        Model_X = data[["Model_X"]],
        y = data[["y"]],
        n = n,
        Method = Method,
        beta_true = beta_true,
        distribute = data[["distribute"]],
        beta_true_type = beta_true_type,
        ...
      ))
    return(result_single)
  }

# Variable Seclection
interaction_index <- function(p) {
  combn(1:p, 2)
}

generate_beta_true <- function(p = 10, setting = 1) {

  beta <- numeric(1 + 2*p + p*(p-1)/2)

  # intercept
  beta[1] <- 0

  # index
  quad_idx <- 2:(p + 1)
  lin_idx  <- (p + 2):(2*p + 1)
  int_idx  <- (2*p + 2):length(beta)

  int_pairs <- combn(1:p, 2)

  #### Setting 1 ####
  if (setting == 1) {
    beta[lin_idx[1:5]]  <- 1
    beta[quad_idx[1:5]] <- 0.5
    beta[int_idx[1:10]] <- 0.5
  }

  #### Setting 2 ####
  if (setting == 2) {
    beta[lin_idx[1:2]] <- 5
    beta[lin_idx[3:5]] <- 1

    beta[quad_idx[1:2]] <- 2.5
    beta[quad_idx[3:5]] <- 0.5

    for (k in 1:ncol(int_pairs)) {
      i <- int_pairs[1, k]
      j <- int_pairs[2, k]
      if (i <= 2 && j <= 2) {
        beta[int_idx[k]] <- 2.5
      } else if (i <= 5 && j <= 5) {
        beta[int_idx[k]] <- 0.5
      }
    }
  }

  #### Setting 3 ####
  if (setting == 3) {
    beta[quad_idx[1:2]] <- 2.5
    beta[quad_idx[3:5]] <- 0.5

    for (k in 1:ncol(int_pairs)) {
      i <- int_pairs[1, k]
      j <- int_pairs[2, k]
      if (i <= 2 && j <= 2) {
        beta[int_idx[k]] <- 2.5
      } else if (i <= 5 && j <= 5) {
        beta[int_idx[k]] <- 0.5
      }
    }
  }

  #### Setting 4 ####
  if (setting == 4) {
    beta[lin_idx[1:7]]  <- 1
    beta[quad_idx[1:7]] <- 0.5

    for (k in 1:ncol(int_pairs)) {
      if (all(int_pairs[, k] <= 7)) {
        beta[int_idx[k]] <- 0.5
      }
    }
  }

  return(beta)
}

