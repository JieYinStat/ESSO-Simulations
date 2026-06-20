rm(list = ls())
library(tidyverse)
library(ESSO)
source("Auxiliary_Functions.R")

# toy example
N <- 10000
p <- 2
Sigma = matrix(2.5, p, p) + diag(2.5, p, p)
set.seed(123)

var1 <- "X1"
var2 <- "X2"
n <- 100

Method_seq <- c("ESSO", "IBOSS_Second", "OSS", "UNIF")
data <- gene_X_ModelX(N, p, Sigma, "Uniform")
data_all <- map_dfr(Method_seq, \(method) get_index(data[["X"]], data[["Model_X"]], Method = method, n = n)) |> 
  mutate(Method = fct_recode(Method, "SIBOSS" = "IBOSS_Second"),
         Method = fct_relevel(Method, c("ESSO", "SIBOSS", "OSS", "UNIF"))) 

toy_fig_uniform <- data_all |>
  ggplot() +
  facet_wrap(vars(Method), ncol = length(Method_seq)) +
  geom_point(
    filter(data_all, Selected == "NOT"),
    mapping = aes(x = get(var1), y = get(var2)),
    size = 0.3,
    color = "grey"
  ) +
  geom_point(
    filter(data_all, Selected == "YES"),
    mapping = aes(x = get(var1), y = get(var2)),
    size = 0.3,
    color = "black",
    shape = 8
  ) +
  xlab(var1) +
  ylab(var2) +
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
    strip.text = element_text(size = 14),
    panel.spacing = unit(1, "lines")
  )
toy_fig_uniform

ggsave("Figure_1.pdf", toy_fig_uniform, width = 11, height = 3.5, dpi = 600)
