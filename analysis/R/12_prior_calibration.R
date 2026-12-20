# 12_prior_calibration.R: calibrated (tightened) priors for the v0.3 B-spline models -> v0.4 ---------
# Why: the v0.3 incidence prior predictive put the median 2010-25 total at ~400,000 cases (observed 418).
# Diagnosis (standata): the linear (null-space) columns of each P-spline span ~3.3 units, so the
# N(0, 1.5) 'b' prior allowed log effects of +/-10 across age or time (a factor of >20,000), and the
# spline wiggle sds half-N(0, 1) on ~6-unit-range Zs added more. Each prior is now set on the scale of
# a quantity we can reason about BEFORE seeing the data, then checked by prior predictive simulation
# (Gabry et al. 2019; Gelman et al. 2020, Bayesian workflow).
#
# INCIDENCE (log rate per person-year)
#  Intercept (log rate at average covariate mix): N(-12, 1). Chosen by prior predictive simulation so that
#     the prior median total for 2010-25 (~1,800 cases; 90% 285-21,000) matches the GLOBOCAN-implied
#     ~2,000 (148/yr x 14 dated years). Tried -10.5 (median 10,000) and -11.5 (3,800): too high.
#  type NHL vs HL: N(1.5, 1). NHL typically 3-10x HL in SSA registries (Parkin, Cancer in SSA 2019).
#  sex (M:F) N(0, 0.5): ratio 0.37-2.7; interaction N(0, 0.35).
#  age, linear part (per Xs unit; range 3.3): N(0, 0.75) -> up to ~exp(5) = 140x across ages at 2 sd;
#     NHL rises ~50-150x from childhood to 75+ in registry data.
#  year, linear part: N(0, 0.15) -> +/-1 log unit over 2010-25 at 2 sd (about +/-7%/yr).
#  sds: age half-N(0, 0.4); year half-N(0, 0.25) (bends beyond the line must be modest a priori).
#  recording steps: N(0, 0.75), deliberately NEUTRAL (RR 0.23-4.4). A prior centred on a rise would
#     presuppose the capacity artefact the analysis is meant to test.
#  NB shape: gamma(2, 0.1) unchanged.
# BODY MAP (categorical log-odds vs head & neck nodes)
#  Intercepts N(-2.2, 1): neck nodes are the commonest presenting site (~40-60%) in published series;
#     prior predictive neck share 48% (90% 28-68%), any other region <27% at q95.
#  sex, HL: N(0, 0.5) (odds ratio 0.37-2.7).  Spline linear parts: N(0, 0.2); sds: half-N(0, 0.25).
#     Prior predictive: P(some region's share moves >30 points 2010->2025) = 0.28, so real shifts are
#     allowed but not expected. (Tried looser settings; see v04_m3_prior_predictive_comparison.csv.)
source("analysis/R/00_setup.R")
TAG <- "v04"; ND <- 2000
fit_inc <- function(f, p, file, ...) brm(f, data = grid, family = negbinomial(), prior = p, chains = CHAINS, iter = ITER,
  warmup = WARMUP, seed = SEED, refresh = 0, control = list(adapt_delta = 0.99, max_treedepth = 12),
  file = file.path("outputs/models", file), file_refit = "on_change", ...)
grid <- readRDS("outputs/models/v03_m1_objects.rds")$grid
fB <- bf(y ~ type2 * sex + s(agem, by = type2, bs = "ps", k = 8) + s(year, bs = "ps", k = 8) + era3 + offset(lpop))
pri_v03 <- c(prior(normal(-10.1, 1.5), class = Intercept), prior(normal(0, 1.5), class = b), prior(normal(0, 1), class = sds),
             prior(gamma(2, 0.1), class = shape), prior(normal(0, 0.5), class = b, coef = "era32021_23"), prior(normal(0, 0.5), class = b, coef = "era32024_25"))
pri_cal <- c(prior(normal(-12, 1), class = Intercept),
             prior(normal(1.5, 1), class = b, coef = "type2NHLDNOS"), prior(normal(0, 0.5), class = b, coef = "sexMale"),
             prior(normal(0, 0.35), class = b, coef = "type2NHLDNOS:sexMale"),
             prior(normal(0, 0.75), class = b, coef = "sagem:type2HL_1"), prior(normal(0, 0.75), class = b, coef = "sagem:type2NHLDNOS_1"),
             prior(normal(0, 0.15), class = b, coef = "syear_1"),
             prior(normal(0, 0.75), class = b, coef = "era32021_23"), prior(normal(0, 0.75), class = b, coef = "era32024_25"),
             prior(normal(0, 0.4), class = sds, coef = "s(agem, by = type2, bs = \"ps\", k = 8)"),
             prior(normal(0, 0.25), class = sds, coef = "s(year, bs = \"ps\", k = 8)"),
             prior(gamma(2, 0.1), class = shape))

# ---- Prior predictive: old vs calibrated -------------------------------------------------------------
pp <- list(v03 = fit_inc(fB, pri_v03, "v03_m1B_prioronly", sample_prior = "only"),
           v04 = fit_inc(fB, pri_cal, "v04_m1B_prioronly", sample_prior = "only"))
pp_tab <- imap_dfr(pp, function(f, nm) {
  yr <- suppressWarnings(posterior_predict(f, ndraws = 2000)); tot <- rowSums(yr); tot[!is.finite(tot)] <- Inf
  lp <- posterior_linpred(f, newdata = grid %>% mutate(lpop = 0), ndraws = 2000)
  rate_ratio_age <- exp(lp[, grid$agem == 77.5 & grid$type2 == "NHL/NOS" & grid$sex == "Male" & grid$year == 2022] -
                        lp[, grid$agem == 7.5 & grid$type2 == "NHL/NOS" & grid$sex == "Male" & grid$year == 2022])
  rr_year <- exp(lp[, grid$agem == 42.5 & grid$type2 == "NHL/NOS" & grid$sex == "Male" & grid$year == 2025] -
                 lp[, grid$agem == 42.5 & grid$type2 == "NHL/NOS" & grid$sex == "Male" & grid$year == 2010])
  tibble(prior = nm, observed_total = sum(grid$y),
         total_q05 = quantile(tot, .05), total_median = median(tot), total_q95 = quantile(tot, .95, type = 1),
         p_total_gt_10x_obs = mean(tot > 10 * sum(grid$y)), p_total_lt_tenth_obs = mean(tot < sum(grid$y) / 10),
         nhl_age75_vs_age5_median = median(rate_ratio_age), nhl_age75_vs_age5_q95 = quantile(rate_ratio_age, .95),
         rate_2025_vs_2010_q05 = quantile(rr_year, .05), rate_2025_vs_2010_q95 = quantile(rr_year, .95)) })
print(t(pp_tab)); write_csv(pp_tab, "outputs/diagnostics/v04_m1_prior_predictive_comparison.csv")

# ---- Posterior with calibrated priors -----------------------------------------------------------------
mB <- fit_inc(fB, pri_cal, "v04_m1B_smooth_era")
mA <- fit_inc(bf(y ~ type2 * sex + s(agem, by = type2, bs = "ps", k = 8) + s(year, bs = "ps", k = 8) + offset(lpop)),
              pri_cal[!grepl("era3", pri_cal$coef), ], "v04_m1A_smooth")
mC <- fit_inc(bf(y ~ type2 * sex + s(agem, by = type2, bs = "ps", k = 8) + yr10 + era3 + offset(lpop)),
              c(pri_cal[!grepl("syear|s\\(year", pri_cal$coef), ], prior(normal(0, 0.5), class = b, coef = "yr10")), "v04_m1C_linear_era")
conv <- bind_rows(conv_table(mB, "B_smooth_era"), conv_table(mA, "A_smooth"), conv_table(mC, "C_linear_era")); print(conv)
write_csv(conv, "outputs/diagnostics/v04_m1_convergence.csv")
loos <- list(A_smooth = loo(mA), B_smooth_era = loo(mB), C_linear_era = loo(mC)); lc <- as.data.frame(loo_compare(loos))
lc$model <- names(loos)[match(round(lc$elpd_loo, 4), round(sapply(loos, function(l) l$estimates["elpd_loo", 1]), 4))]; print(lc)
write_csv(lc %>% select(model, elpd_diff, se_diff, elpd_loo, se_elpd_loo, p_loo), "outputs/diagnostics/v04_m1_loo.csv")
T_stats <- function(yv) { yt <- tapply(yv, grid$year, sum); ya <- tapply(yv, grid$age5_start, sum)
  c(max_year = max(yt), mean_pre2021 = mean(yt[as.numeric(names(yt)) <= 2020]), mean_2021_25 = mean(yt[as.numeric(names(yt)) >= 2021]),
    hl_share = sum(yv[grid$type2 == "HL"]) / sum(yv), share_age_lt15 = sum(ya[1:3]) / sum(ya), share_age_60p = sum(ya[13:18]) / sum(ya)) }
yr <- posterior_predict(mB, ndraws = 2000); Tr <- t(apply(yr, 1, T_stats)); To <- T_stats(grid$y)
ppc <- tibble(stat = names(To), observed = To, rep_median = apply(Tr, 2, median), p_ppc = colMeans(sweep(Tr, 2, To, ">="))); print(ppc)
write_csv(ppc, "outputs/diagnostics/v04_m1_ppc.csv")

# Derived quantities (same definitions as 08) ---------------------------------------------------------------
cells_all <- expand_grid(year = 2010:2025, sex = levels(grid$sex), age5_start = seq(0, 85, 5), type2 = levels(grid$type2)) %>%
  mutate(agem = if_else(age5_start == 85, 87.5, age5_start + 2.5), era3 = factor("2021_23", levels = levels(grid$era3)), lpop = 0)
wv <- 1e5 * (cells_all %>% left_join(who, by = "age5_start"))$w / 2; yrs_all <- 2010:2025
asr_of <- function(fit, nd, years) { r <- exp(posterior_linpred(fit, newdata = nd, ndraws = ND)); w <- 1e5 * (nd %>% left_join(who, by = "age5_start"))$w / 2
  sapply(years, function(yy) as.vector(r[, nd$year == yy, drop = FALSE] %*% w[nd$year == yy])) }
cells <- grid %>% select(year, sex, age5_start, agem, type2, era3) %>% mutate(lpop = 0); yrs <- sort(unique(cells$year))
asr_rec <- asr_of(mB, cells, yrs); asr_cf <- asr_of(mB, cells_all, yrs_all)
sm <- function(M, years, lab) tibble(year = years, series = lab, med = apply(M, 2, median), lo = apply(M, 2, quantile, .025), hi = apply(M, 2, quantile, .975))
write_csv(bind_rows(sm(asr_rec, yrs, "B: smooth + recording steps (as recorded)"), sm(asr_cf, yrs_all, "B: underlying trend at constant (2021-23) recording")),
          "outputs/tables/v04_m1_asr_by_year.csv")
aapc <- function(a, b) 100 * ((asr_cf[, yrs_all == b] / asr_cf[, yrs_all == a])^(1 / (b - a)) - 1)
dB <- as_draws_df(mB)
mf <- function(type) { nd <- tibble(year = 2023, sex = factor(c("Female", "Male")), agem = 42.5, type2 = factor(type, levels = levels(grid$type2)),
                                    era3 = factor("2021_23", levels = levels(grid$era3)), lpop = 0)
  r <- exp(posterior_linpred(mB, newdata = nd, ndraws = ND)); r[, 2] / r[, 1] }
row <- function(q, x, null = 0) tibble(quantity = q, !!!as.list(q3(x)), p_gt0 = mean(x > null))
key <- bind_rows(row("Underlying AAPC 2010-2025 (%/yr)", aapc(2010, 2025)), row("Underlying AAPC 2016-2025 (%/yr)", aapc(2016, 2025)),
                 row("Recording step 2021-23 vs pre-2021 (RR)", exp(dB$b_era32021_23), 1), row("Recording step 2024-25 vs pre-2021 (RR)", exp(dB$b_era32024_25), 1),
                 tibble(quantity = "Year-spline wiggliness sd (sds_syear_1)", !!!as.list(q3(dB$sds_syear_1)), p_gt0 = NA_real_),
                 row("Male:female rate ratio, NHL/NOS", mf("NHL/NOS"), 1), row("Male:female rate ratio, HL", mf("HL"), 1))
print(key); write_csv(key, "outputs/tables/v04_m1_key_quantities.csv")
cmp <- bind_rows(read_csv("outputs/tables/v03_m1_key_quantities.csv", show_col_types = FALSE) %>% mutate(prior = "v0.3 (wide)"), key %>% mutate(prior = "v0.4 (calibrated)"))
write_csv(cmp, "outputs/diagnostics/v04_m1_prior_comparison.csv")
ndi <- tibble(year = 2010:2025, sex = factor("Female", levels = c("Female", "Male")), agem = 42.5, type2 = factor("NHL/NOS", levels = c("HL", "NHL/NOS")),
              era3 = factor("2021_23", levels = levels(grid$era3)), lpop = 0)
li <- posterior_linpred(mB, newdata = ndi, ndraws = 4000); idx <- exp(li - li[, ndi$year == 2022])
write_csv(tibble(year = ndi$year, med = apply(idx, 2, median), lo = apply(idx, 2, quantile, .025), hi = apply(idx, 2, quantile, .975),
                 lo80 = apply(idx, 2, quantile, .10), hi80 = apply(idx, 2, quantile, .90)), "outputs/tables/v04_m1_underlying_index.csv")
age_nd <- expand_grid(agem = seq(1, 87.5, by = 1), sex = levels(grid$sex), type2 = levels(grid$type2)) %>%
  mutate(year = 2023, era3 = factor("2021_23", levels = levels(grid$era3)), lpop = 0)
ra <- 1e5 * exp(posterior_linpred(mB, newdata = age_nd, ndraws = ND))
write_csv(age_nd %>% mutate(med = apply(ra, 2, median), lo = apply(ra, 2, quantile, .025), hi = apply(ra, 2, quantile, .975)) %>% select(agem, sex, type2, med, lo, hi),
          "outputs/tables/v04_m1_age_curves.csv")
file.copy("outputs/tables/v03_m1_age_observed_2021_25.csv", "outputs/tables/v04_m1_age_observed_2021_25.csv", overwrite = TRUE)

# ======================= BODY MAP ==========================================================================
d <- readRDS("outputs/models/presentation_data.rds"); regions7 <- levels(d$region7)
dm <- d %>% filter(!is.na(region7)) %>% mutate(y = as.integer(region7))
fS <- bf(y ~ male + hl + s(year, bs = "ps", k = 6) + s(age, bs = "ps", k = 6))
pri_bm <- function(int_mu, int_sd, b_sd, lin_sd, sds_sd) do.call(c, lapply(2:7, function(i) { dp <- paste0("mu", i); c(
  prior_string(sprintf("normal(%s, %s)", int_mu, int_sd), class = "Intercept", dpar = dp),
  prior_string(sprintf("normal(0, %s)", b_sd), class = "b", dpar = dp),
  prior_string(sprintf("normal(0, %s)", lin_sd), class = "b", coef = "syear_1", dpar = dp),
  prior_string(sprintf("normal(0, %s)", lin_sd), class = "b", coef = "sage_1", dpar = dp),
  prior_string(sprintf("normal(0, %s)", sds_sd), class = "sds", dpar = dp)) }))
pri_bm_v03 <- pri_bm(0, 2, 1, 1, 1); pri_bm_cal <- pri_bm(-2.2, 1, 0.5, 0.2, 0.25)
fit_bm <- function(p, file, ...) brm(fS, data = dm, family = categorical(refcat = 1), prior = p, chains = CHAINS, iter = ITER, warmup = WARMUP,
  seed = SEED, refresh = 0, control = list(adapt_delta = 0.99, max_treedepth = 12), file = file.path("outputs/models", file), file_refit = "on_change", ...)
marg <- function(fit, nd) { pr <- posterior_epred(fit, newdata = nd, ndraws = ND); m <- apply(pr, c(1, 3), mean); colnames(m) <- regions7; m }
ppb <- list(v03 = fit_bm(pri_bm_v03, "v03_m3_prioronly", sample_prior = "only"), v04 = fit_bm(pri_bm_cal, "v04_m3_prioronly", sample_prior = "only"))
ppb_tab <- imap_dfr(ppb, function(f, nm) { a <- marg(f, dm %>% mutate(year = 2010)); b <- marg(f, dm %>% mutate(year = 2025))
  tibble(prior = nm, neck_share_q05 = quantile(a[, 1], .05), neck_share_median = median(a[, 1]), neck_share_q95 = quantile(a[, 1], .95),
         p_any_region_moves_gt_30pts = mean(apply(abs(b - a), 1, max) > .30), p_some_region_gt_80pct = mean(apply(a, 1, max) > .8)) })
print(ppb_tab); write_csv(ppb_tab, "outputs/diagnostics/v04_m3_prior_predictive_comparison.csv")
mS <- fit_bm(pri_bm_cal, "v04_m3_bodymap_splines")
print(conv_table(mS, "v04_bodymap")); write_csv(conv_table(mS, "v04_bodymap"), "outputs/diagnostics/v04_m3_convergence.csv")
summ <- function(m) tibble(region = regions7, med = apply(m, 2, median), lo = apply(m, 2, quantile, .025), hi = apply(m, 2, quantile, .975))
sx <- list(Female = marg(mS, dm %>% mutate(male = 0L)), Male = marg(mS, dm %>% mutate(male = 1L)))
write_csv(bind_rows(summ(sx$Female) %>% mutate(sex = "Female"), summ(sx$Male) %>% mutate(sex = "Male")) %>%
            left_join(dm %>% count(sex, region = as.character(region7)) %>% group_by(sex) %>% mutate(obs = n / sum(n), N = sum(n)), by = c("sex", "region")),
          "outputs/tables/v04_m3_shares_by_sex.csv")
dd_ <- sx$Male - sx$Female
write_csv(tibble(region = regions7, med = apply(dd_, 2, median), lo = apply(dd_, 2, quantile, .025), hi = apply(dd_, 2, quantile, .975),
                 p_male_higher = colMeans(dd_ > 0)), "outputs/tables/v04_m3_sex_difference.csv")
yr_draws <- map(2010:2025, ~ marg(mS, dm %>% mutate(year = .x)))
write_csv(imap_dfr(yr_draws, ~ summ(.x) %>% mutate(year = 2009 + .y)), "outputs/tables/v04_m3_shares_by_year.csv")
file.copy("outputs/tables/v03_m3_observed_by_4yr.csv", "outputs/tables/v04_m3_observed_by_4yr.csv", overwrite = TRUE)
chg <- yr_draws[[16]] - yr_draws[[1]]
chg_tab <- tibble(region = regions7, med = apply(chg, 2, median), lo = apply(chg, 2, quantile, .025), hi = apply(chg, 2, quantile, .975), p_increase = colMeans(chg > 0))
print(chg_tab); write_csv(chg_tab, "outputs/tables/v04_m3_change_2010_2025.csv")
write_csv(bind_rows(read_csv("outputs/tables/v03_m3_change_2010_2025.csv", show_col_types = FALSE) %>% mutate(prior = "v0.3 (wide)"), chg_tab %>% mutate(prior = "v0.4 (calibrated)")),
          "outputs/diagnostics/v04_m3_prior_comparison.csv")
age_tab <- map_dfr(seq(2, 85, by = 3), function(a) bind_rows(
  summ(marg(mS, dm %>% mutate(age = a, male = 0L))) %>% mutate(sex = "Female"),
  summ(marg(mS, dm %>% mutate(age = a, male = 1L))) %>% mutate(sex = "Male")) %>% mutate(age = a))
write_csv(age_tab, "outputs/tables/v04_m3_shares_by_age_sex.csv")
yr3 <- posterior_predict(mS, ndraws = 1000); blk <- cut(dm$year, c(2009, 2013, 2017, 2021, 2025))
ppc3 <- map_dfr(levels(blk), function(b) { i <- blk == b; map_dfr(seq_along(regions7), function(k) {
  r <- rowSums(yr3[, i, drop = FALSE] == k); tibble(block = b, region = regions7[k], obs = sum(dm$y[i] == k), lo = quantile(r, .025), hi = quantile(r, .975)) }) }) %>%
  mutate(inside = obs >= lo & obs <= hi)
cat("Body-map PPC inside 95% PI:", sum(ppc3$inside), "/", nrow(ppc3), "\n"); write_csv(ppc3, "outputs/diagnostics/v04_m3_ppc.csv")
l3 <- list(v04_splines = loo(mS), v03_linear = loo(readRDS("outputs/models/v03_m3_bodymap_linear.rds"))); lc3 <- as.data.frame(loo_compare(l3))
lc3$model <- names(l3)[match(round(lc3$elpd_loo, 4), round(sapply(l3, function(l) l$estimates["elpd_loo", 1]), 4))]; print(lc3)
write_csv(lc3 %>% select(model, elpd_diff, se_diff, elpd_loo, p_loo), "outputs/diagnostics/v04_m3_loo.csv")
