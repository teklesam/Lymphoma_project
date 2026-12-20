# 00_setup.R: shared settings for the Bayesian models (sourced by 03-07)
suppressMessages({
  library(dplyr); library(tibble); library(tidyr); library(readr); library(stringr); library(purrr)
  library(brms); library(posterior); library(loo); library(ggplot2); library(patchwork)
})
options(brms.backend = "cmdstanr", mc.cores = 4, dplyr.summarise.inform = FALSE)
CHAINS <- 4; ITER <- 2000; WARMUP <- 1000; SEED <- 20261202
ana  <- readRDS("data/derived/lymphoma_analysis_n433.rds")
pop5 <- read_csv("data/external/eritrea_wpp2024_pop_2010_2025.csv", show_col_types = FALSE)
who  <- read_csv("data/external/who_world_standard_2000.csv", show_col_types = FALSE)
den  <- read_csv("data/derived/lab_workload_denominators.csv", show_col_types = FALSE)
age_breaks <- c(-Inf, 14, 29, 44, 59, Inf); age_labs <- c("0-14", "15-29", "30-44", "45-59", "60+")
band_of <- function(a) cut(a, age_breaks, labels = age_labs)
# Summaries: posterior median [95% CrI]
q3 <- function(x) c(med = median(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975)))
fmt <- function(m, l, h, d = 2) sprintf(paste0("%.", d, "f (%.", d, "f to %.", d, "f)"), m, l, h)
# Convergence table for a brmsfit (all parameters except latent/lp)
conv_table <- function(fit, model) {
  s <- summarise_draws(as_draws_df(fit), "rhat", "ess_bulk", "ess_tail") %>%
    filter(!str_detect(variable, "^(lp__|lprior|r_|z_|zs_|Intercept$|\\.)"))
  tibble(model = model, n_par = nrow(s), max_rhat = max(s$rhat, na.rm = TRUE),
         min_ess_bulk = min(s$ess_bulk, na.rm = TRUE), min_ess_tail = min(s$ess_tail, na.rm = TRUE),
         divergences = sum(nuts_params(fit) %>% filter(Parameter == "divergent__") %>% pull(Value)),
         pass = max_rhat < 1.01 & min_ess_bulk > 400 & min_ess_tail > 400)
}
theme_pub <- function() theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.title.position = "plot",
        strip.text = element_text(face = "bold"), legend.position = "bottom")
