# 04_model_yield.R: Model 2, is the rise disease or diagnosis? ---------------------------------
# Confirmed lymphomas per year relative to (a) lymphoma-suspected samples (binomial) and
# (b) all samples processed (Poisson-type NB with offset). 2015 missing (records lost).
source("analysis/R/00_setup.R")
yr <- ana %>% filter(!is.na(year)) %>% count(year, name = "cases") %>%
  right_join(den, by = "year") %>% filter(!is.na(samples_total)) %>%
  mutate(cases = coalesce(cases, 0L), yr10 = (year - 2017.5) / 10,
         era3 = factor(case_when(year <= 2020 ~ "pre2021", year <= 2023 ~ "2021_23", TRUE ~ "2024_25"),
                       levels = c("pre2021", "2021_23", "2024_25")),
         yield_susp = cases / suspected_total, per1000 = 1000 * cases / samples_total)
print(yr %>% select(year, cases, samples_total, suspected_total, yield_susp, per1000), n = 20)
write_csv(yr, "outputs/tables/m2_yield_data.csv")

# Workload itself: step at 2021?
pri_b <- c(prior(normal(-2, 1.5), class = Intercept), prior(normal(0, 0.5), class = b))
fit <- function(f, fam, pri, file) brm(f, data = yr, family = fam, prior = pri, chains = CHAINS, iter = ITER,
  warmup = WARMUP, seed = SEED, refresh = 0, control = list(adapt_delta = 0.95),
  file = file.path("outputs/models", file), file_refit = "on_change")
# (a) yield among lymphoma-suspected samples; beta-binomial allows year-level extra variation
m2a <- fit(bf(cases | trials(suspected_total) ~ yr10 + era3), beta_binomial(), c(pri_b, prior(exponential(0.1), class = phi)), "m2_yield_suspected")
# (b) lymphomas per sample processed
m2b <- fit(bf(cases ~ yr10 + era3 + offset(log(samples_total))), negbinomial(),
           c(prior(normal(-4.5, 1.5), class = Intercept), prior(normal(0, 0.5), class = b), prior(gamma(2, 0.1), class = shape)), "m2_yield_samples")
# (c) workload: samples processed per year (exposure for the "more testing" explanation)
m2c <- fit(bf(samples_total ~ yr10 + era3), negbinomial(),
           c(prior(normal(7.5, 1.5), class = Intercept), prior(normal(0, 0.5), class = b), prior(gamma(2, 0.1), class = shape)), "m2_workload")
m2d <- fit(bf(suspected_total ~ yr10 + era3), negbinomial(),
           c(prior(normal(5.5, 1.5), class = Intercept), prior(normal(0, 0.5), class = b), prior(gamma(2, 0.1), class = shape)), "m2_suspected")
fits <- list(yield_suspected = m2a, yield_per_sample = m2b, workload_all = m2c, workload_suspected = m2d)
conv <- imap_dfr(fits, conv_table); print(conv); write_csv(conv, "outputs/diagnostics/m2_convergence.csv")

eff <- imap_dfr(fits, function(f, nm) {
  d <- as_draws_df(f); lab <- if (nm == "yield_suspected") "Odds ratio" else "Rate ratio"
  bind_rows(
    tibble(model = nm, quantity = paste(lab, "2021-23 vs pre-2021"), !!!as.list(q3(exp(d$b_era32021_23))), p_gt1 = mean(d$b_era32021_23 > 0)),
    tibble(model = nm, quantity = paste(lab, "2024-25 vs pre-2021"), !!!as.list(q3(exp(d$b_era32024_25))), p_gt1 = mean(d$b_era32024_25 > 0)),
    tibble(model = nm, quantity = "Within-era annual % change", !!!as.list(q3(100 * (exp(d$b_yr10 / 10) - 1))), p_gt1 = mean(d$b_yr10 > 0)))
}) %>% mutate(across(med:hi, ~ round(.x, 2)), p_gt1 = round(p_gt1, 3))
print(eff, n = 20); write_csv(eff, "outputs/tables/m2_effects.csv")

# Decomposition of the 2021 step in case counts: cases = samples x yield-per-sample
# Posterior RR(cases) = RR(samples) x RR(yield per sample), from independent fits (approx.)
dc <- exp(as_draws_df(m2c)$b_era32021_23); dy <- exp(as_draws_df(m2b)$b_era32021_23)
decomp <- tibble(component = c("Samples processed (more testing)", "Lymphomas per sample (yield)", "Product"),
                 bind_rows(as_tibble_row(q3(dc)), as_tibble_row(q3(dy)), as_tibble_row(q3(dc * dy)))) %>% mutate(
                 share_of_log_step = c(median(log(dc) / log(dc * dy)), median(log(dy) / log(dc * dy)), 1))
print(decomp); write_csv(decomp, "outputs/tables/m2_decomposition_2021_step.csv")

# PPC: observed yearly cases inside 95% predictive interval?
yrep <- posterior_predict(m2b, draws = 2000)
ppc <- tibble(year = yr$year, obs = yr$cases, lo = apply(yrep, 2, quantile, .025), hi = apply(yrep, 2, quantile, .975)) %>%
  mutate(inside = obs >= lo & obs <= hi)
print(ppc); write_csv(ppc, "outputs/diagnostics/m2_ppc_per_sample.csv")
cat("LOO k max (yield_per_sample):", max(loo(m2b)$diagnostics$pareto_k), "\n")
