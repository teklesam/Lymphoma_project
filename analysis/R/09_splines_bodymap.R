# 09_splines_bodymap.R: body map (v0.3) with penalised B-splines in year and age ------------------
# Categorical model of the sampled body region (7 regions; reference = head & neck nodes).
# Each non-reference region gets its own P-spline in year and in age (bs = "ps", k = 6), plus sex
# and HL/NHL. Sparse regions (fluid n = 8, deep nodes n = 18) are protected by the penalty: their
# curves shrink to straight lines unless the data say otherwise.
# Outputs are standardised (marginal) shares: each case's covariates are kept and only the
# quantity of interest is changed (sex, year or age), then predictions are averaged over cases.
# Comparison by PSIS-LOO with the v0.2 structure (period factor + age bands).
source("analysis/R/00_setup.R")
d <- readRDS("outputs/models/presentation_data.rds")
regions7 <- levels(d$region7)
dm <- d %>% filter(!is.na(region7)) %>% mutate(y = as.integer(region7), year_c = year)
cat("n =", nrow(dm), "\n"); print(table(dm$region7, dm$sex))

pri <- do.call(c, lapply(2:7, function(i) c(
  prior_string("normal(0, 2)", class = "Intercept", dpar = paste0("mu", i)),
  prior_string("normal(0, 1)", class = "b", dpar = paste0("mu", i)),
  prior_string("normal(0, 1)", class = "sds", dpar = paste0("mu", i)))))
pri_lin <- do.call(c, lapply(2:7, function(i) c(
  prior_string("normal(0, 2)", class = "Intercept", dpar = paste0("mu", i)),
  prior_string("normal(0, 1)", class = "b", dpar = paste0("mu", i)))))
fitc <- function(f, p, file, data = dm) brm(f, data = data, family = categorical(refcat = 1), prior = p, chains = CHAINS,
  iter = ITER, warmup = WARMUP, seed = SEED, refresh = 0, control = list(adapt_delta = 0.99, max_treedepth = 12),
  file = file.path("outputs/models", file), file_refit = "on_change")

mS <- fitc(bf(y ~ male + hl + s(year, bs = "ps", k = 6) + s(age, bs = "ps", k = 6)), pri, "v03_m3_bodymap_splines")
mL <- fitc(bf(y ~ male + hl + yr10 + age_band), pri_lin, "v03_m3_bodymap_linear")       # simpler comparator
conv <- bind_rows(conv_table(mS, "splines"), conv_table(mL, "linear")); print(conv)
write_csv(conv, "outputs/diagnostics/v03_m3_convergence.csv")
l3 <- list(splines = loo(mS), linear = loo(mL)); lc <- as.data.frame(loo_compare(l3))
lc$model <- names(l3)[match(round(lc$elpd_loo, 4), round(sapply(l3, function(l) l$estimates["elpd_loo", 1]), 4))]; print(lc)
write_csv(lc %>% select(model, elpd_diff, se_diff, elpd_loo, p_loo), "outputs/diagnostics/v03_m3_loo.csv")

# Prior sensitivity: tighter / looser spline sds and coefficient priors
sens_pri <- function(sd_b, sd_s) do.call(c, lapply(2:7, function(i) c(
  prior_string("normal(0, 2)", class = "Intercept", dpar = paste0("mu", i)),
  prior_string(sprintf("normal(0, %s)", sd_b), class = "b", dpar = paste0("mu", i)),
  prior_string(sprintf("normal(0, %s)", sd_s), class = "sds", dpar = paste0("mu", i)))))
mS_t <- fitc(bf(y ~ male + hl + s(year, bs = "ps", k = 6) + s(age, bs = "ps", k = 6)), sens_pri(0.5, 0.5), "v03_m3_bodymap_splines_tight")
mS_w <- fitc(bf(y ~ male + hl + s(year, bs = "ps", k = 6) + s(age, bs = "ps", k = 6)), sens_pri(2.5, 2), "v03_m3_bodymap_splines_wide")

ND <- 2000
marg <- function(fit, nd) { pr <- posterior_epred(fit, newdata = nd, ndraws = ND); m <- apply(pr, c(1, 3), mean); colnames(m) <- regions7; m }
summ <- function(m) tibble(region = regions7, med = apply(m, 2, median), lo = apply(m, 2, quantile, .025), hi = apply(m, 2, quantile, .975))

# (1) Shares by sex (standardised to the pooled year, age and type mix)
sx <- list(Female = marg(mS, dm %>% mutate(male = 0L)), Male = marg(mS, dm %>% mutate(male = 1L)))
sex_tab <- bind_rows(summ(sx$Female) %>% mutate(sex = "Female"), summ(sx$Male) %>% mutate(sex = "Male")) %>%
  left_join(dm %>% count(sex, region = as.character(region7)) %>% group_by(sex) %>% mutate(obs = n / sum(n), N = sum(n)), by = c("sex", "region"))
dd_ <- sx$Male - sx$Female
diff_tab <- tibble(region = regions7, med = apply(dd_, 2, median), lo = apply(dd_, 2, quantile, .025), hi = apply(dd_, 2, quantile, .975),
                   p_male_higher = colMeans(sx$Male > sx$Female))
print(sex_tab); print(diff_tab)
write_csv(sex_tab, "outputs/tables/v03_m3_shares_by_sex.csv"); write_csv(diff_tab, "outputs/tables/v03_m3_sex_difference.csv")

# (2) Shares by calendar year (standardised; sexes pooled) and change 2010 -> 2025
yr_draws <- map(2010:2025, ~ marg(mS, dm %>% mutate(year = .x)))
yr_tab <- imap_dfr(yr_draws, ~ summ(.x) %>% mutate(year = 2009 + .y))
obs_yr <- dm %>% mutate(period = cut(year, c(2009, 2013, 2017, 2021, 2025), labels = c("2010-13", "2014-17", "2018-21", "2022-25")),
                        mid = c(2011.5, 2015.5, 2019.5, 2023.5)[as.integer(period)]) %>%
  count(mid, region = as.character(region7)) %>% group_by(mid) %>% mutate(N = sum(n), obs = n / N) %>% ungroup() %>%
  complete(mid, region = regions7, fill = list(n = 0L)) %>% group_by(mid) %>% mutate(N = max(N, na.rm = TRUE), obs = n / N)
write_csv(yr_tab, "outputs/tables/v03_m3_shares_by_year.csv"); write_csv(obs_yr, "outputs/tables/v03_m3_observed_by_4yr.csv")
chg <- yr_draws[[16]] - yr_draws[[1]]
chg_tab <- tibble(region = regions7, med = apply(chg, 2, median), lo = apply(chg, 2, quantile, .025), hi = apply(chg, 2, quantile, .975),
                  p_increase = colMeans(chg > 0))
# same change under the prior-sensitivity fits
chg_s <- imap_dfr(list(tight = mS_t, primary = mS, wide = mS_w), function(f, nm) {
  c2 <- marg(f, dm %>% mutate(year = 2025)) - marg(f, dm %>% mutate(year = 2010))
  tibble(prior = nm, region = regions7, med = apply(c2, 2, median), p_increase = colMeans(c2 > 0)) })
print(chg_tab); write_csv(chg_tab, "outputs/tables/v03_m3_change_2010_2025.csv"); write_csv(chg_s, "outputs/diagnostics/v03_m3_prior_sensitivity.csv")

# (3) Shares by age, separately for women and men (standardised to the pooled year and type mix)
age_tab <- map_dfr(seq(2, 85, by = 3), function(a) bind_rows(
  summ(marg(mS, dm %>% mutate(age = a, male = 0L))) %>% mutate(sex = "Female"),
  summ(marg(mS, dm %>% mutate(age = a, male = 1L))) %>% mutate(sex = "Male")) %>% mutate(age = a))
write_csv(age_tab, "outputs/tables/v03_m3_shares_by_age_sex.csv")

# PPC: observed region counts by 4-year block inside the 95% predictive interval?
yr3 <- posterior_predict(mS, ndraws = 1000)
blk <- cut(dm$year, c(2009, 2013, 2017, 2021, 2025))
ppc <- map_dfr(levels(blk), function(b) { i <- blk == b; map_dfr(seq_along(regions7), function(k) {
  r <- rowSums(yr3[, i, drop = FALSE] == k); tibble(block = b, region = regions7[k], obs = sum(dm$y[i] == k), lo = quantile(r, .025), hi = quantile(r, .975)) }) }) %>%
  mutate(inside = obs >= lo & obs <= hi)
cat("PPC cells inside 95% PI:", sum(ppc$inside), "/", nrow(ppc), "\n"); write_csv(ppc, "outputs/diagnostics/v03_m3_ppc.csv")
