# 08_splines_incidence.R: Model 1 (v0.3), incidence with Bayesian penalised B-splines --------------
# Cells: year x sex x 5-year age group x type (HL vs NHL/NOS); negative binomial; offset log(pop).
# Year and age enter as penalised B-splines (P-splines; Eilers & Marx 1996; Lang & Brezger 2004):
# cubic B-spline basis, 2nd-order difference penalty, written as a random effect with sd 'sds'
# (brms/mgcv s(bs = "ps")). The penalty shrinks each curve toward a straight line unless the
# data insist, so wiggles have to be earned. Three year structures are compared by PSIS-LOO:
#   A  smooth year only (a continuous curve has to absorb the 2021 jump)
#   B  smooth year + era steps at 2021 and 2024 (known recording breaks; PRIMARY)
#   C  linear year + era steps (v0.2 structure, now with a smooth age curve)
# 2015 excluded (records lost). Undated / unknown-age cases excluded (capture sensitivity in v0.2).
source("analysis/R/00_setup.R")

pop <- pop5 %>% mutate(agem = if_else(age5_start == 85, 87.5, age5_start + 2.5))
cases <- ana %>% filter(!is.na(year), !is.na(age), year != 2015) %>%
  mutate(age5_start = pmin(5 * floor(age / 5), 85), type2 = if_else(lymphoma_type %in% "HL", "HL", "NHL/NOS")) %>%
  count(year, sex, age5_start, type2, name = "y")
grid <- expand_grid(year = setdiff(2010:2025, 2015), sex = c("Female", "Male"), age5_start = seq(0, 85, 5), type2 = c("HL", "NHL/NOS")) %>%
  left_join(pop, by = c("year", "sex", "age5_start")) %>% left_join(cases, by = c("year", "sex", "age5_start", "type2")) %>%
  mutate(y = coalesce(y, 0L), lpop = log(pop), yr10 = (year - 2017.5) / 10,
         era3 = factor(case_when(year <= 2020 ~ "pre2021", year <= 2023 ~ "2021_23", TRUE ~ "2024_25"), levels = c("pre2021", "2021_23", "2024_25")),
         type2 = factor(type2), sex = factor(sex))
cat("Cells:", nrow(grid), " cases:", sum(grid$y), "\n")

# Priors. Intercept (brms centres the design, so this is log rate at the average covariate mix):
# lymphoma ~2-6/100,000 in East Africa (GLOBOCAN 2022) -> log(4e-5) = -10.1, sd 1.5.
# b: N(0, 1.5) (type, sex, interactions, linear parts of the splines).
# Era steps: N(0, 0.5) as in v0.2. Spline sds: half-N(0, 1); P(sd > 2) = 5%, which allows a
# 3-4-fold swing in rate over the range but prefers a straight line.
pri <- c(prior(normal(-10.1, 1.5), class = Intercept), prior(normal(0, 1.5), class = b),
         prior(normal(0, 1), class = sds), prior(gamma(2, 0.1), class = shape))
pri_era <- c(pri, prior(normal(0, 0.5), class = b, coef = "era32021_23"), prior(normal(0, 0.5), class = b, coef = "era32024_25"))
fA <- bf(y ~ type2 * sex + s(agem, by = type2, bs = "ps", k = 8) + s(year, bs = "ps", k = 8) + offset(lpop))
fB <- bf(y ~ type2 * sex + s(agem, by = type2, bs = "ps", k = 8) + s(year, bs = "ps", k = 8) + era3 + offset(lpop))
fC <- bf(y ~ type2 * sex + s(agem, by = type2, bs = "ps", k = 8) + yr10 + era3 + offset(lpop))
fit1 <- function(f, p, file, ...) brm(f, data = grid, family = negbinomial(), prior = p, chains = CHAINS, iter = ITER,
  warmup = WARMUP, seed = SEED, refresh = 0, control = list(adapt_delta = 0.99, max_treedepth = 12),
  file = file.path("outputs/models", file), file_refit = "on_change", ...)

# Prior predictive check: total cases implied by the priors alone
pB_prior <- fit1(fB, pri_era, "v03_m1B_prioronly", sample_prior = "only")
tp <- apply(suppressWarnings(posterior_predict(pB_prior, ndraws = 1000)), 1, sum); tp[!is.finite(tp)] <- Inf
ppc_prior <- tibble(observed_total = sum(grid$y), prior_median_total = median(tp), prior_q05 = quantile(tp, .05), prior_q95 = quantile(tp, .95, type = 1))
print(ppc_prior); write_csv(ppc_prior, "outputs/diagnostics/v03_m1_prior_predictive.csv")

mA <- fit1(fA, pri, "v03_m1A_smooth")
mB <- fit1(fB, pri_era, "v03_m1B_smooth_era")
mC <- fit1(fC, c(pri_era, prior(normal(0, 0.5), class = b, coef = "yr10")), "v03_m1C_linear_era")
fits <- list(A_smooth = mA, B_smooth_era = mB, C_linear_era = mC)
conv <- imap_dfr(fits, conv_table); print(conv); write_csv(conv, "outputs/diagnostics/v03_m1_convergence.csv")

# Posterior predictive checks on statistics fixed before fitting (same as v0.2 plus age peak)
T_stats <- function(yv) { yt <- tapply(yv, grid$year, sum); ya <- tapply(yv, grid$age5_start, sum)
  c(max_year = max(yt), mean_pre2021 = mean(yt[as.numeric(names(yt)) <= 2020]), mean_2021_25 = mean(yt[as.numeric(names(yt)) >= 2021]),
    hl_share = sum(yv[grid$type2 == "HL"]) / sum(yv), share_age_lt15 = sum(ya[1:3]) / sum(ya), share_age_60p = sum(ya[13:18]) / sum(ya)) }
ppc <- imap_dfr(fits, function(f, nm) { yr <- posterior_predict(f, ndraws = 2000); Tr <- t(apply(yr, 1, T_stats)); To <- T_stats(grid$y)
  tibble(model = nm, stat = names(To), observed = To, rep_median = apply(Tr, 2, median), rep_lo = apply(Tr, 2, quantile, .025),
         rep_hi = apply(Tr, 2, quantile, .975), p_ppc = colMeans(sweep(Tr, 2, To, ">="))) })
print(ppc, n = 30); write_csv(ppc, "outputs/diagnostics/v03_m1_ppc.csv")

loos <- map(fits, loo); lc <- as.data.frame(loo_compare(loos))
lc$model <- names(loos)[match(round(lc$elpd_loo, 4), round(sapply(loos, function(l) l$estimates["elpd_loo", 1]), 4))]; print(lc)  # loo_compare drops list names
write_csv(lc %>% select(model, elpd_diff, se_diff, elpd_loo, se_elpd_loo, p_loo), "outputs/diagnostics/v03_m1_loo.csv")
write_csv(imap_dfr(loos, ~ tibble(model = .y, max_k = max(.x$diagnostics$pareto_k), n_k_gt_0.7 = sum(.x$diagnostics$pareto_k > .7))),
          "outputs/diagnostics/v03_m1_pareto_k.csv")

# ---- Derived quantities ---------------------------------------------------------------------------
# Age-standardised rate (WHO World Standard, sexes weighted equally) for any newdata on the cell grid.
ND <- 2000
asr_draws <- function(fit, nd) {                       # returns draws x years matrix
  nd <- nd %>% mutate(lpop = 0) %>% left_join(who, by = "age5_start")
  r <- exp(posterior_linpred(fit, newdata = nd, ndraws = ND))           # rate per person-year
  w <- 1e5 * nd$w / 2
  yrs <- sort(unique(nd$year)); sapply(yrs, function(yy) as.vector(r[, nd$year == yy, drop = FALSE] %*% w[nd$year == yy]))
}
cells <- grid %>% select(year, sex, age5_start, agem, type2, era3)
yrs <- sort(unique(cells$year))
summ <- function(M, lab) tibble(year = yrs, series = lab, med = apply(M, 2, median), lo = apply(M, 2, quantile, .025), hi = apply(M, 2, quantile, .975))
# (1) Fitted ASR as recorded (era steps included)
asrB <- asr_draws(mB, cells); asrA <- asr_draws(mA, cells)
# (2) Underlying trend under constant recording: every year assigned the 2021-23 era (what the
#     laboratory would have recorded at post-residency capacity), so only the spline moves.
cf <- cells %>% mutate(era3 = factor("2021_23", levels = levels(grid$era3)))
asrB_cf <- asr_draws(mB, cf)
# Full-year grid incl. 2015 for the smooth curves (interpolated; no data that year)
cells_all <- expand_grid(year = 2010:2025, sex = levels(grid$sex), age5_start = seq(0, 85, 5), type2 = levels(grid$type2)) %>%
  mutate(agem = if_else(age5_start == 85, 87.5, age5_start + 2.5), era3 = factor("2021_23", levels = levels(grid$era3)))
yrs_all <- 2010:2025
asr_cf_all <- { nd <- cells_all %>% mutate(lpop = 0) %>% left_join(who, by = "age5_start")
  r <- exp(posterior_linpred(mB, newdata = nd, ndraws = ND)); w <- 1e5 * nd$w / 2
  sapply(yrs_all, function(yy) as.vector(r[, nd$year == yy, drop = FALSE] %*% w[nd$year == yy])) }
asr_tab <- bind_rows(summ(asrB, "B: smooth + recording steps (as recorded)"), summ(asrA, "A: smooth only"),
                     tibble(year = yrs_all, series = "B: underlying trend at constant (2021-23) recording",
                            med = apply(asr_cf_all, 2, median), lo = apply(asr_cf_all, 2, quantile, .025), hi = apply(asr_cf_all, 2, quantile, .975)))
write_csv(asr_tab, "outputs/tables/v03_m1_asr_by_year.csv")

# Average annual % change of the underlying curve, 2010 -> 2025 and within 2016 -> 2025
aapc <- function(a, b) 100 * ((asr_cf_all[, yrs_all == b] / asr_cf_all[, yrs_all == a])^(1 / (b - a)) - 1)
dB <- as_draws_df(mB)
key <- bind_rows(
  tibble(quantity = "Underlying AAPC 2010-2025 (%/yr)", !!!as.list(q3(aapc(2010, 2025))), p_gt0 = mean(aapc(2010, 2025) > 0)),
  tibble(quantity = "Underlying AAPC 2016-2025 (%/yr)", !!!as.list(q3(aapc(2016, 2025))), p_gt0 = mean(aapc(2016, 2025) > 0)),
  tibble(quantity = "Recording step 2021-23 vs pre-2021 (RR)", !!!as.list(q3(exp(dB$b_era32021_23))), p_gt0 = mean(dB$b_era32021_23 > 0)),
  tibble(quantity = "Recording step 2024-25 vs pre-2021 (RR)", !!!as.list(q3(exp(dB$b_era32024_25))), p_gt0 = mean(dB$b_era32024_25 > 0)),
  tibble(quantity = "Year-spline wiggliness sd (sds_syear_1)", !!!as.list(q3(dB$sds_syear_1)), p_gt0 = NA_real_))
# Male:female rate ratio by type (at the reference cell structure; age curves shared by sex)
mf <- function(type) { nd <- tibble(year = 2023, sex = factor(c("Female", "Male")), agem = 42.5, type2 = factor(type, levels = levels(grid$type2)),
                                    era3 = factor("2021_23", levels = levels(grid$era3)), lpop = 0)
  r <- exp(posterior_linpred(mB, newdata = nd, ndraws = ND)); r[, 2] / r[, 1] }
key <- bind_rows(key, tibble(quantity = "Male:female rate ratio, NHL/NOS", !!!as.list(q3(mf("NHL/NOS"))), p_gt0 = mean(mf("NHL/NOS") > 1)),
                 tibble(quantity = "Male:female rate ratio, HL", !!!as.list(q3(mf("HL"))), p_gt0 = mean(mf("HL") > 1)))
print(key); write_csv(key, "outputs/tables/v03_m1_key_quantities.csv")

# Age-specific incidence curves by sex and type, 2021-25 recording (year 2023), per 100,000
age_nd <- expand_grid(agem = seq(1, 87.5, by = 1), sex = levels(grid$sex), type2 = levels(grid$type2)) %>%
  mutate(year = 2023, era3 = factor("2021_23", levels = levels(grid$era3)), lpop = 0)
ra <- 1e5 * exp(posterior_linpred(mB, newdata = age_nd, ndraws = ND))
age_tab <- age_nd %>% mutate(med = apply(ra, 2, median), lo = apply(ra, 2, quantile, .025), hi = apply(ra, 2, quantile, .975))
write_csv(age_tab %>% select(agem, sex, type2, med, lo, hi), "outputs/tables/v03_m1_age_curves.csv")
# Observed age-specific rates 2021-2025 (pooled) for overlay
obs_age <- grid %>% filter(year >= 2021) %>% group_by(agem, sex, type2) %>% summarise(y = sum(y), py = sum(pop)) %>%
  mutate(rate = 1e5 * y / py, lo = 1e5 * qgamma(.025, y) / py, hi = 1e5 * qgamma(.975, y + 1) / py)
write_csv(obs_age, "outputs/tables/v03_m1_age_observed_2021_25.csv")
saveRDS(list(grid = grid), "outputs/models/v03_m1_objects.rds")

# ---- Prior sensitivity: the primary prior predictive was far too wide (median ~1,000x the observed
# total), driven by the spline and interaction terms. Tighter priors: b N(0, 0.75), sds half-N(0, 0.5),
# intercept sd 1. Check the prior predictive again and whether the key quantities move.
pri_t <- c(prior(normal(-10.1, 1), class = Intercept), prior(normal(0, 0.75), class = b), prior(normal(0, 0.5), class = sds),
           prior(gamma(2, 0.1), class = shape), prior(normal(0, 0.5), class = b, coef = "era32021_23"), prior(normal(0, 0.5), class = b, coef = "era32024_25"))
pB_t_prior <- fit1(fB, pri_t, "v03_m1B_tight_prioronly", sample_prior = "only")
tp2 <- apply(suppressWarnings(posterior_predict(pB_t_prior, ndraws = 1000)), 1, sum); tp2[!is.finite(tp2)] <- Inf
write_csv(bind_rows(ppc_prior %>% mutate(prior = "primary"), tibble(observed_total = sum(grid$y), prior_median_total = median(tp2),
  prior_q05 = quantile(tp2, .05), prior_q95 = quantile(tp2, .95, type = 1), prior = "tight")), "outputs/diagnostics/v03_m1_prior_predictive.csv")
mB_t <- fit1(fB, pri_t, "v03_m1B_tight")
cf_t <- exp(posterior_linpred(mB_t, newdata = cells_all %>% mutate(lpop = 0), ndraws = ND))
wv <- 1e5 * (cells_all %>% left_join(who, by = "age5_start"))$w / 2
asr_t <- sapply(yrs_all, function(yy) as.vector(cf_t[, cells_all$year == yy, drop = FALSE] %*% wv[cells_all$year == yy]))
aapc_t <- function(a, b) 100 * ((asr_t[, yrs_all == b] / asr_t[, yrs_all == a])^(1 / (b - a)) - 1)
dT <- as_draws_df(mB_t)
sens <- bind_rows(key %>% mutate(prior = "primary"), tibble(prior = "tight", quantity = c("Underlying AAPC 2010-2025 (%/yr)", "Underlying AAPC 2016-2025 (%/yr)",
  "Recording step 2021-23 vs pre-2021 (RR)", "Recording step 2024-25 vs pre-2021 (RR)"),
  med = c(median(aapc_t(2010, 2025)), median(aapc_t(2016, 2025)), median(exp(dT$b_era32021_23)), median(exp(dT$b_era32024_25))),
  lo = c(quantile(aapc_t(2010, 2025), .025), quantile(aapc_t(2016, 2025), .025), quantile(exp(dT$b_era32021_23), .025), quantile(exp(dT$b_era32024_25), .025)),
  hi = c(quantile(aapc_t(2010, 2025), .975), quantile(aapc_t(2016, 2025), .975), quantile(exp(dT$b_era32021_23), .975), quantile(exp(dT$b_era32024_25), .975))))
print(sens); print(conv_table(mB_t, "B_tight")); write_csv(sens, "outputs/diagnostics/v03_m1_prior_sensitivity.csv")
