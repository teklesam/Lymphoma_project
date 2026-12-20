# 03_model_incidence.R: Model 1, minimum incidence and its trend --------------------------
# Counts by year x sex x age band x type (HL vs NHL/NOS), NB likelihood, offset log(pop).
# 2015 excluded (records lost; Meron 28 Nov 2026). Undated (8) / unknown-age (5) cases are
# excluded from the cell counts; a capture-scaling sensitivity reports their impact.
source("analysis/R/00_setup.R")

popb <- pop5 %>% mutate(age_band = band_of(age5_start + 2)) %>%
  group_by(year, sex, age_band) %>% summarise(pop = sum(pop))
cases <- ana %>% filter(!is.na(year), !is.na(age), year != 2015) %>%
  mutate(age_band = band_of(age), type2 = if_else(lymphoma_type %in% "HL", "HL", "NHL/NOS")) %>%
  count(year, sex, age_band, type2, name = "y")
grid <- expand_grid(year = setdiff(2010:2025, 2015), sex = c("Female", "Male"),
                    age_band = factor(age_labs, levels = age_labs), type2 = c("HL", "NHL/NOS")) %>%
  left_join(popb, by = c("year", "sex", "age_band")) %>%
  left_join(cases, by = c("year", "sex", "age_band", "type2")) %>%
  mutate(y = coalesce(y, 0L), yr10 = (year - 2017.5) / 10,
         era3 = factor(case_when(year <= 2020 ~ "pre2021", year <= 2023 ~ "2021_23", TRUE ~ "2024_25"),
                       levels = c("pre2021", "2021_23", "2024_25")),
         lpop = log(pop))
cat("Cells:", nrow(grid), " cases used:", sum(grid$y), " of", nrow(ana), "\n")

# ---- EDA: statistics fixed now for the posterior predictive checks ---------------------
yr_tot <- grid %>% group_by(year) %>% summarise(y = sum(y))
eda <- list(var_mean_cells = var(grid$y) / mean(grid$y), zero_share = mean(grid$y == 0),
            max_year = max(yr_tot$y), era_means = tapply(yr_tot$y, yr_tot$year >= 2021, mean))
print(eda)
T_stats <- function(yrep_vec) {      # applied per draw to a replicated vector aligned to grid
  yt <- tapply(yrep_vec, grid$year, sum)
  c(max_year = max(yt), zero_share = mean(yrep_vec == 0),
    mean_pre2021 = mean(yt[as.numeric(names(yt)) <= 2020]),
    mean_2021_25 = mean(yt[as.numeric(names(yt)) >= 2021]),
    hl_share = sum(yrep_vec[grid$type2 == "HL"]) / sum(yrep_vec))
}

# ---- Priors ------------------------------------------------------------------------------
# Intercept: reference cell (female, 0-14, HL, 2017.5). East Africa HL ASR ~1/100,000
# (GLOBOCAN 2022) -> log(1e-5) = -11.5; sd 1.5 spans ~0.05x to 20x.
# Age-band and type effects can be large (NHL rises >10-fold with age): N(0, 1.5).
# Trend per decade and era steps (effects of interest): weakly informative N(0, 0.5)
# (Gelman et al. 2008): a decade RR between 0.37 and 2.7 at +/-2 sd.
pri_wi <- c(prior(normal(-11.5, 1.5), class = Intercept),
            prior(normal(0, 1.5), class = b),
            prior(normal(0, 0.5), class = b, coef = yr10),
            prior(gamma(2, 0.1), class = shape))
pri_vague <- c(prior(normal(-11.5, 10), class = Intercept), prior(normal(0, 10), class = b),
               prior(gamma(0.01, 0.01), class = shape))
# Literature-informed: SSA lymphoma incidence trends +1 to +3%/yr (Hamdi et al. 2021 Lancet Oncol
# ASR trends; Parkin et al. 2021 Int J Cancer, African Cancer Registry Network) -> per decade
# log-RR ~ 0.2 (0.1-0.3); sd 0.15.
pri_lit <- c(prior(normal(-11.5, 1.5), class = Intercept), prior(normal(0, 1.5), class = b),
             prior(normal(0.2, 0.15), class = b, coef = yr10), prior(gamma(2, 0.1), class = shape))
add_era_pri <- function(p, sd = 0.5) c(p, prior_string(sprintf("normal(0, %s)", sd), class = "b", coef = "era32021_23"),
                                         prior_string(sprintf("normal(0, %s)", sd), class = "b", coef = "era32024_25"))

f_trend <- bf(y ~ type2 * age_band + sex + yr10 + offset(lpop))
f_era   <- bf(y ~ type2 * age_band + sex + yr10 + era3 + offset(lpop))
f_eraS  <- bf(y ~ type2 * age_band + sex + era3 + era3:yr10 + offset(lpop))   # within-era slopes
f_smooth<- bf(y ~ type2 * age_band + sex + s(year, k = 8) + offset(lpop))
fitm <- function(f, pri, file, ...) brm(f, data = grid, family = negbinomial(), prior = pri,
  chains = CHAINS, iter = ITER, warmup = WARMUP, seed = SEED, refresh = 0,
  control = list(adapt_delta = 0.95), file = file.path("outputs/models", file), file_refit = "on_change", ...)

# ---- Prior predictive check (Gabry et al. 2019) --------------------------------------------
pp_prior <- fitm(f_era, add_era_pri(pri_wi), "m1_era_prioronly", sample_prior = "only")
pp_vague <- fitm(f_era, add_era_pri(pri_vague, 10), "m1_era_prioronly_vague", sample_prior = "only")
prior_tot <- function(fit) { yr <- suppressWarnings(posterior_predict(fit, draws = 1000)); t <- apply(yr, 1, sum); t[!is.finite(t)] <- Inf; t }  # overflow = impossible count
tw <- prior_tot(pp_prior); tv <- prior_tot(pp_vague)
ppc_prior <- tibble(prior = c("weakly informative", "vague"), observed_total = sum(grid$y),
  q50_total_cases = c(median(tw), median(tv)), q95_total_cases = c(quantile(tw, .95, type = 1), quantile(tv, .95, type = 1)),
  p_over_1e5_cases = c(mean(tw > 1e5), mean(tv > 1e5)))
print(ppc_prior); write_csv(ppc_prior, "outputs/diagnostics/m1_prior_predictive.csv")

# ---- Fits ---------------------------------------------------------------------------------
m_trend  <- fitm(f_trend, pri_wi, "m1_trend")
m_era    <- fitm(f_era, add_era_pri(pri_wi), "m1_era")
m_eraS   <- fitm(f_eraS, c(prior(normal(-11.5, 1.5), class = Intercept), prior(normal(0, 1.5), class = b),
                           prior(normal(0, 0.5), class = b, coef = "era3pre2021:yr10"),
                           prior(normal(0, 0.5), class = b, coef = "era32021_23:yr10"),
                           prior(normal(0, 0.5), class = b, coef = "era32024_25:yr10"),
                           prior(gamma(2, 0.1), class = shape)), "m1_era_slopes")
m_smooth <- fitm(f_smooth, c(prior(normal(-11.5, 1.5), class = Intercept), prior(normal(0, 1.5), class = b),
                             prior(normal(0, 1), class = sds), prior(gamma(2, 0.1), class = shape)), "m1_smooth")
m_era_v  <- fitm(f_era, add_era_pri(pri_vague, 10), "m1_era_vague")
m_era_l  <- fitm(f_era, add_era_pri(pri_lit), "m1_era_lit")
m_trend_l<- fitm(f_trend, pri_lit, "m1_trend_lit")
m_trend_v<- fitm(f_trend, pri_vague, "m1_trend_vague")
fits <- list(trend = m_trend, era = m_era, era_slopes = m_eraS, smooth = m_smooth,
             era_vague = m_era_v, era_lit = m_era_l, trend_lit = m_trend_l, trend_vague = m_trend_v)
conv <- imap_dfr(fits, conv_table); print(conv); write_csv(conv, "outputs/diagnostics/m1_convergence.csv")

# ---- Posterior predictive checks on the pre-specified statistics -----------------------
ppc_tab <- imap_dfr(fits[c("trend", "era", "era_slopes", "smooth")], function(fit, nm) {
  yrep <- posterior_predict(fit, draws = 2000)
  Tr <- t(apply(yrep, 1, T_stats)); To <- T_stats(grid$y)
  tibble(model = nm, stat = names(To), observed = To,
         rep_median = apply(Tr, 2, median), p_ppc = colMeans(sweep(Tr, 2, To, ">=")))
})
print(ppc_tab, n = 40); write_csv(ppc_tab, "outputs/diagnostics/m1_ppc.csv")

# ---- PSIS-LOO ------------------------------------------------------------------------------
loos <- map(fits[c("trend", "era", "era_slopes", "smooth")], loo)
lc <- loo_compare(loos); lc <- as.data.frame(lc); if (!"model" %in% names(lc)) lc$model <- rownames(lc); print(lc)
write_csv(tibble(model = if ("model" %in% colnames(lc)) lc[, "model"] else rownames(lc), elpd_diff = round(lc[, "elpd_diff"], 2), se_diff = round(lc[, "se_diff"], 2),
                 elpd_loo = round(lc[, "elpd_loo"], 2)),
          "outputs/diagnostics/m1_loo.csv")
khat <- imap_dfr(loos, ~ tibble(model = .y, max_k = max(.x$diagnostics$pareto_k),
                                n_k_gt_0.7 = sum(.x$diagnostics$pareto_k > 0.7)))
print(khat); write_csv(khat, "outputs/diagnostics/m1_pareto_k.csv")

# ---- Effects: trend (AAPC) and era steps, three prior tiers ----------------------------------
eff <- function(fit, nm) {
  d <- as_draws_df(fit); out <- list()
  if ("b_yr10" %in% names(d)) { a <- 100 * (exp(d$b_yr10 / 10) - 1)
    out$aapc <- tibble(model = nm, quantity = "Annual % change", !!!as.list(q3(a)), p_gt0 = mean(a > 0)) }
  for (v in grep("^b_era3", names(d), value = TRUE)) {
    if (str_detect(v, ":")) { a <- 100 * (exp(d[[v]] / 10) - 1)
      out[[v]] <- tibble(model = nm, quantity = paste("Annual % change within", str_remove_all(v, "b_era3|:yr10")), !!!as.list(q3(a)), p_gt0 = mean(a > 0))
    } else { r <- exp(d[[v]])
      out[[v]] <- tibble(model = nm, quantity = paste("Rate ratio, era", str_remove(v, "b_era3"), "vs pre-2021"), !!!as.list(q3(r)), p_gt0 = mean(r > 1)) }
  }
  bind_rows(out)
}
eff_tab <- imap_dfr(fits[names(fits) != "smooth"], eff) %>% mutate(across(med:hi, ~ round(.x, 2)), p_gt0 = round(p_gt0, 3))
print(eff_tab, n = 50); write_csv(eff_tab, "outputs/tables/m1_trend_effects.csv")

# ---- Prior-data conflict for the trend (Evans & Moshonov 2006; normal approx) ---------------
conf <- map_dfr(c(trend_only = "y ~ type2 * age_band + sex + yr10 + offset(lpop)",
                  with_era = "y ~ type2 * age_band + sex + yr10 + era3 + offset(lpop)"), function(f) {
  b <- coef(summary(MASS::glm.nb(as.formula(f), data = grid)))["yr10", ]
  tibble(param = "yr10 (log-RR per decade)", mle = b[1], se = b[2], prior_mu = 0.2, prior_sd = 0.15,
         z = (b[1] - 0.2) / sqrt(b[2]^2 + 0.15^2)) }, .id = "model")
print(conf); write_csv(conf, "outputs/diagnostics/m1_prior_data_conflict.csv")

# ---- Crude and age-standardised incidence per year (model-based, era-slopes model = best PSIS-LOO) ---------------
# Expected counts per 5-year age group: band-level rate from the model applied within band, then
# WHO-weighted. ASR uses 5-year WHO weights summed into the 5 broad bands.
whob <- who %>% mutate(age_band = band_of(age5_start + 2)) %>% group_by(age_band) %>% summarise(w = sum(w))
nd <- grid %>% mutate(lpop = 0)                      # rate per person-year
rate_draws <- exp(posterior_linpred(m_eraS, newdata = nd, draws = 2000))   # draws x cells
asr_fun <- function(type_sel) {
  idx <- which(nd$type2 %in% type_sel)
  keys <- nd[idx, ] %>% left_join(whob, by = "age_band")
  map_dfr(sort(unique(keys$year)), function(yy) {
    # sum over type within year x sex x band, average sexes (equal weights), weight bands
    k <- keys %>% mutate(j = idx) %>% filter(year == yy)
    r <- sapply(split(k, list(k$sex, k$age_band), drop = TRUE), function(g) rowSums(rate_draws[, g$j, drop = FALSE]))
    w <- sapply(split(k, list(k$sex, k$age_band), drop = TRUE), function(g) g$w[1]) / 2
    asr <- 1e5 * as.vector(r %*% w)
    tibble(year = yy, type = paste(type_sel, collapse = "+"), !!!as.list(q3(asr)))
  })
}
asr_mod <- bind_rows(asr_fun(c("HL", "NHL/NOS")), asr_fun("HL"), asr_fun("NHL/NOS"))
write_csv(asr_mod, "outputs/tables/m1_asr_model_by_year.csv")

# ---- Empirical crude & ASR (5-year bands, gamma intervals; Fay & Feuer 1997) ------------------
emp <- ana %>% filter(!is.na(year), !is.na(age), year != 2015) %>%
  mutate(age5_start = pmin(5 * floor(age / 5), 85), sex = sex) %>% count(year, sex, age5_start) %>%
  right_join(pop5 %>% filter(year != 2015), by = c("year", "sex", "age5_start")) %>% mutate(n = coalesce(n, 0L)) %>%
  left_join(who, by = "age5_start") %>% group_by(year) %>%
  summarise(asr = 1e5 * sum(w / 2 * n / pop),               # sexes weighted equally
            var = sum((1e5 * w / 2)^2 * n / pop^2), wm = max(1e5 * w / 2 / pop),
            cases = sum(n), pop_total = sum(pop), crude = 1e5 * cases / pop_total) %>%
  mutate(asr_lo = if_else(cases == 0, 0, var / (2 * asr) * qchisq(.025, 2 * asr^2 / var)),
         asr_hi = (var + wm^2) / (2 * (asr + wm)) * qchisq(.975, 2 * (asr + wm)^2 / (var + wm^2))) %>%
  select(-var, -wm)
print(emp %>% mutate(across(crude:asr_hi, ~ round(.x, 2))), n = 20)
write_csv(emp, "outputs/tables/m1_empirical_crude_asr_by_year.csv")

# Whole-period figures, overall and by era (persons-years denominators)
per <- ana %>% filter(!is.na(year), year != 2015) %>% mutate(era3 = as.character(era3)) %>% count(era3) %>%
  left_join(pop5 %>% filter(year != 2015) %>% mutate(era3 = case_when(year <= 2020 ~ "pre2021", year <= 2023 ~ "2021_23", TRUE ~ "2024_25")) %>%
              group_by(era3) %>% summarise(py = sum(pop)), by = "era3") %>%
  mutate(crude_per100k = 1e5 * n / py)
print(per); write_csv(per, "outputs/tables/m1_crude_by_era.csv")

# Capture sensitivity: add back undated/unknown-age cases proportionally (x 433 / used) and
# population +/-15% (WPP uncertainty for a country without a census since 1984? see plan).
used <- sum(grid$y); scale_missing <- (nrow(ana) - sum(ana$year == 2015, na.rm = TRUE)) / used
sens <- tibble(scenario = c("Primary", "Add back undated/unknown-age cases", "Population -15%", "Population +15%"),
               multiplier = c(1, scale_missing, 1 / 0.85, 1 / 1.15))
write_csv(sens, "outputs/tables/m1_capture_sensitivity_multipliers.csv"); print(sens)
saveRDS(list(grid = grid, asr_mod = asr_mod), "outputs/models/m1_objects.rds")
