# 15_robustness.R: robustness of the main (v0.4) results, plus symptom-duration analyses --------------
# Every refit keeps the main model's formula and calibrated priors (12_prior_calibration.R) and changes ONE
# thing. Headline quantities tracked: the 2021-23 and 2024-25 recording steps (RR), the underlying AAPC
# 2010-2025, the NHL male:female rate ratio, and the 2010->2025 change in the deep-node share.
#
# Incidence (negative binomial, P-splines):
#   I0 main                         I1 biopsy-confirmed cases only (cytology-only and fluid cases dropped)
#   I2 possible duplicates dropped  I3 2010-2023 only (before the 2024 laboratory system; one step)
#   I4 laboratory workload instead of steps: log(total samples) as a covariate, no era steps
#   I5 spline basis k = 6           I6 spline basis k = 12
#   I7 Poisson likelihood           I8 step placed at 2020 instead of 2021 (timing check by PSIS-LOO)
#   I9 step placed at 2022          I10 leave-one-year-out (influence of each year on the 2021-23 step)
#   I11 the cases with missing age or date added back (age imputed from the observed age distribution
#       of the same year and type; year imputed uniformly within the record source's years)
# Body map (categorical, P-splines):
#   B0 main  B1 biopsy-confirmed only  B2 duplicates dropped  B3 2014-2025 only (thin early years dropped)
# Symptom duration (log-normal; recorded for 225/433):
#   D1 determinants: age band, sex, type, residence outside Asmara, site group, era
#   D2 does a longer history go with more advanced presentation (B symptoms; disease on both sides of the
#      diaphragm; two or more nodal regions)? logistic regressions on log duration
#   D3 who has a recorded duration (missingness model), so the reader can judge selection
#   TB: descriptive case series of every record that mentions anti-tuberculosis treatment
source("analysis/R/00_setup.R")
ND <- 2000
dir.create("outputs/robustness", showWarnings = FALSE)
RB <- function(f) file.path("outputs/robustness", f)

# ---------------------------------------------------------------- incidence grid builder ----------------
pop <- pop5 %>% mutate(agem = if_else(age5_start == 85, 87.5, age5_start + 2.5))
make_grid <- function(cases_df, years = setdiff(2010:2025, 2015)) {
  cs <- cases_df %>% filter(!is.na(year), !is.na(age), year %in% years) %>%
    mutate(age5_start = pmin(5 * floor(age / 5), 85), type2 = if_else(lymphoma_type %in% "HL", "HL", "NHL/NOS")) %>%
    count(year, sex, age5_start, type2, name = "y")
  expand_grid(year = years, sex = c("Female", "Male"), age5_start = seq(0, 85, 5), type2 = c("HL", "NHL/NOS")) %>%
    left_join(pop, by = c("year", "sex", "age5_start")) %>% left_join(cs, by = c("year", "sex", "age5_start", "type2")) %>%
    left_join(den %>% select(year, samples_total), by = "year") %>%
    mutate(y = coalesce(y, 0L), lpop = log(pop), yr10 = (year - 2017.5) / 10,
           lwork = log(samples_total) - log(2000),
           era3 = factor(case_when(year <= 2020 ~ "pre2021", year <= 2023 ~ "2021_23", TRUE ~ "2024_25"), levels = c("pre2021", "2021_23", "2024_25")),
           era20 = factor(case_when(year <= 2019 ~ "pre2021", year <= 2023 ~ "2021_23", TRUE ~ "2024_25"), levels = c("pre2021", "2021_23", "2024_25")),
           era22 = factor(case_when(year <= 2021 ~ "pre2021", year <= 2023 ~ "2021_23", TRUE ~ "2024_25"), levels = c("pre2021", "2021_23", "2024_25")),
           type2 = factor(type2), sex = factor(sex))
}
pri_core <- function(k = 8) c(prior(normal(-12, 1), class = Intercept),
  prior(normal(1.5, 1), class = b, coef = "type2NHLDNOS"), prior(normal(0, 0.5), class = b, coef = "sexMale"),
  prior(normal(0, 0.35), class = b, coef = "type2NHLDNOS:sexMale"),
  prior(normal(0, 0.75), class = b, coef = "sagem:type2HL_1"), prior(normal(0, 0.75), class = b, coef = "sagem:type2NHLDNOS_1"),
  prior(normal(0, 0.15), class = b, coef = "syear_1"),
  prior_string("normal(0, 0.4)", class = "sds", coef = sprintf('s(agem, by = type2, bs = "ps", k = %d)', k)),
  prior_string("normal(0, 0.25)", class = "sds", coef = sprintf('s(year, bs = "ps", k = %d)', k)))
pri_steps <- function(v = "era3", two = TRUE) { p <- prior_string("normal(0, 0.75)", class = "b", coef = paste0(v, "2021_23"))
  if (two) p <- c(p, prior_string("normal(0, 0.75)", class = "b", coef = paste0(v, "2024_25"))); p }
form <- function(k = 8, steps = "era3") as.formula(sprintf(
  'y ~ type2 * sex + s(agem, by = type2, bs = "ps", k = %d) + s(year, bs = "ps", k = %d)%s + offset(lpop)', k, k, if (nzchar(steps)) paste0(" + ", steps) else ""))
fit_i <- function(f, data, p, file, fam = negbinomial()) {
  if (identical(fam$family, "negbinomial")) p <- c(p, prior(gamma(2, 0.1), class = shape))
  brm(bf(f), data = data, family = fam, prior = p, chains = CHAINS, iter = ITER, warmup = WARMUP, seed = SEED, refresh = 0,
      control = list(adapt_delta = 0.99, max_treedepth = 12), file = RB(file), file_refit = "on_change") }

# headline summaries for an incidence fit --------------------------------------------------------------
inc_draws <- function(fit, data, steps = "era3") {
  dr <- as_draws_df(fit)
  cells_all <- expand_grid(year = 2010:2025, sex = levels(data$sex), age5_start = seq(0, 85, 5), type2 = levels(data$type2)) %>%
    mutate(agem = if_else(age5_start == 85, 87.5, age5_start + 2.5), lpop = 0, yr10 = (year - 2017.5) / 10,
           lwork = median(data$lwork),
           era3 = "2021_23", era20 = "2021_23", era22 = "2021_23")
  yrs <- if (max(data$year) < 2025) 2010:max(data$year) else 2010:2025
  cells_all <- cells_all %>% filter(year %in% yrs)
  r <- exp(posterior_linpred(fit, newdata = cells_all, ndraws = ND)); w <- 1e5 * (cells_all %>% left_join(who, by = "age5_start"))$w / 2
  asr <- sapply(yrs, function(yy) as.vector(r[, cells_all$year == yy, drop = FALSE] %*% w[cells_all$year == yy]))
  aapc <- 100 * ((asr[, length(yrs)] / asr[, 1])^(1 / (max(yrs) - 2010)) - 1)
  nd <- tibble(year = 2023, sex = factor(c("Female", "Male")), agem = 42.5, type2 = factor("NHL/NOS", levels = levels(data$type2)),
               era3 = "2021_23", era20 = "2021_23", era22 = "2021_23", lpop = 0, yr10 = .55,
               lwork = median(data$lwork))
  nd <- nd %>% filter(TRUE); rr <- exp(posterior_linpred(fit, newdata = nd, ndraws = ND)); mf <- rr[, 2] / rr[, 1]
  g <- function(v) { nm <- grep(v, names(dr), value = TRUE); if (length(nm)) exp(dr[[nm[1]]]) else rep(NA_real_, nrow(dr)) }
  s21 <- g(paste0("^b_", steps, "2021_23$")); s24 <- g(paste0("^b_", steps, "2024_25$"))
  list(s21 = s21, s24 = s24, aapc = aapc, mf = mf)
}
summ_draws <- function(D, label) {
  row <- function(q, x, null) if (all(is.na(x))) NULL else tibble(analysis = label, quantity = q, med = median(x), lo = quantile(x, .025), hi = quantile(x, .975),
                                                         p_gt_null = mean(x > null))
  bind_rows(row("Step 2021-23 (RR)", D$s21, 1), row("Step 2024-25 (RR)", D$s24, 1), row("Underlying AAPC 2010 to end (%/yr)", D$aapc, 0),
            row("Male:female RR, NHL", D$mf, 1)) }
inc_summary <- function(fit, data, label, steps = "era3") {
  cv <- conv_table(fit, label)
  summ_draws(inc_draws(fit, data, steps), label) %>%
    mutate(n_cases = sum(data$y), max_rhat = cv$max_rhat, min_ess = min(cv$min_ess_bulk, cv$min_ess_tail), divergences = cv$divergences)
}

# ---------------------------------------------------------------- incidence refits ------------------------
g0 <- make_grid(ana)
g_bx <- make_grid(ana %>% filter(specimen %in% "Histology (biopsy)"))
g_dup <- make_grid(ana %>% filter(!dup_sensitivity_drop))
g_23 <- make_grid(ana, years = setdiff(2010:2023, 2015)) %>% mutate(era3 = droplevels(era3))
# I11: add back cases with missing age or year (multiple imputation, 10 completed datasets, draws pooled)
miss <- ana %>% filter(is.na(year) | is.na(age))
cat("Cases with missing year or age:", nrow(miss), "\n")
set.seed(SEED)
impute_once <- function() {
  obs <- ana %>% filter(!is.na(year), !is.na(age))
  m <- miss %>% rowwise() %>% mutate(
      year = if (is.na(year)) sample(setdiff(2010:2025, 2015), 1) else year,
      age = if (is.na(age)) { pool <- obs$age[obs$lymphoma_type %in% lymphoma_type & abs(obs$year - year) <= 2]
                              if (length(pool) < 5) pool <- obs$age; sample(pool, 1) } else age) %>% ungroup()
  bind_rows(obs, m) }

fits <- list()
fits$I0  <- list(fit_i(form(), g0, c(pri_core(), pri_steps()), "I0_main"), g0, "era3")
fits$I1  <- list(fit_i(form(), g_bx, c(pri_core(), pri_steps()), "I1_biopsy_only"), g_bx, "era3")
fits$I2  <- list(fit_i(form(), g_dup, c(pri_core(), pri_steps()), "I2_no_duplicates"), g_dup, "era3")
fits$I3  <- list(fit_i(form(), g_23, c(pri_core(), pri_steps(two = FALSE)), "I3_to_2023"), g_23, "era3")
fits$I4  <- list(fit_i(form(steps = "lwork"), g0, c(pri_core(), prior(normal(0, 1), class = b, coef = "lwork")), "I4_workload_covariate"), g0, "lwork")
fits$I5  <- list(fit_i(form(k = 6), g0, c(pri_core(6), pri_steps()), "I5_k6"), g0, "era3")
fits$I6  <- list(fit_i(form(k = 12), g0, c(pri_core(12), pri_steps()), "I6_k12"), g0, "era3")
fits$I7  <- list(fit_i(form(), g0, c(pri_core(), pri_steps()), "I7_poisson", fam = poisson()), g0, "era3")
fits$I8  <- list(fit_i(form(steps = "era20"), g0, c(pri_core(), pri_steps("era20")), "I8_step2020"), g0, "era20")
fits$I9  <- list(fit_i(form(steps = "era22"), g0, c(pri_core(), pri_steps("era22")), "I9_step2022"), g0, "era22")
labels <- c(I0 = "Main analysis", I1 = "Biopsy-confirmed cases only", I2 = "Possible duplicates removed", I3 = "2010-2023 only (one step)",
            I4 = "Laboratory workload instead of steps", I5 = "Spline basis k = 6", I6 = "Spline basis k = 12", I7 = "Poisson likelihood",
            I8 = "First step at 2020", I9 = "First step at 2022")
inc_rob <- imap_dfr(fits, ~ inc_summary(.x[[1]], .x[[2]], labels[[.y]], .x[[3]]) %>% mutate(id = .y))

# I11 multiple imputation: 10 datasets, pooled posterior draws
# Posterior draws from the 5 completed-data fits are pooled (mixing the posteriors propagates imputation uncertainty)
mi_fits <- map(1:5, function(m) { gm <- make_grid(impute_once()); f <- fit_i(form(), gm, c(pri_core(), pri_steps()), sprintf("I11_mi_%02d", m)); list(f, gm) })
mi_D <- map(mi_fits, ~ inc_draws(.x[[1]], .x[[2]])); mi_pool <- map(set_names(names(mi_D[[1]])), function(k) unlist(map(mi_D, k)))
mi_cv <- map_dfr(mi_fits, ~ conv_table(.x[[1]], "mi"))
mi_row <- summ_draws(mi_pool, "Missing age or year imputed (5 datasets)") %>%
  mutate(n_cases = sum(mi_fits[[1]][[2]]$y), max_rhat = max(mi_cv$max_rhat), min_ess = min(mi_cv$min_ess_bulk, mi_cv$min_ess_tail),
         divergences = sum(mi_cv$divergences), id = "I11")
inc_rob <- bind_rows(inc_rob, mi_row)
wk <- exp(as_draws_df(fits$I4[[1]])$b_lwork)
inc_rob <- bind_rows(inc_rob, tibble(analysis = labels[["I4"]], quantity = "Cases per doubling of laboratory workload (RR)", med = median(2^log(wk)),
  lo = quantile(2^log(wk), .025), hi = quantile(2^log(wk), .975), p_gt_null = mean(wk > 1), id = "I4"))
write_csv(inc_rob, "outputs/tables/robustness_incidence.csv"); print(inc_rob %>% select(id, quantity, med, lo, hi, n_cases, max_rhat), n = 100)

# Step timing: which break year do the data prefer? (PSIS-LOO; same data)
loo_t <- loo_compare(list(`2020` = loo(fits$I8[[1]]), `2021 (main)` = loo(fits$I0[[1]]), `2022` = loo(fits$I9[[1]]),
                          `Workload covariate` = loo(fits$I4[[1]]), `Poisson` = loo(fits$I7[[1]])))
loo_t <- as.data.frame(loo_t); loo_t <- tibble(model = rownames(loo_t), elpd_diff = loo_t$elpd_diff, se_diff = loo_t$se_diff); print(loo_t)
write_csv(loo_t, "outputs/tables/robustness_step_timing_loo.csv")

# I10 leave-one-year-out influence on the 2021-23 step and the AAPC
yrs_obs <- sort(unique(g0$year))
loyo <- map_dfr(yrs_obs, function(yy) { gy <- g0 %>% filter(year != yy)
  f <- fit_i(form(), gy, c(pri_core(), pri_steps()), sprintf("I10_drop_%d", yy))
  inc_summary(f, gy, sprintf("Without %d", yy)) %>% mutate(dropped = yy) })
write_csv(loyo, "outputs/tables/robustness_leave_one_year_out.csv")
print(loyo %>% filter(quantity == "Step 2021-23 (RR)") %>% select(dropped, med, lo, hi))

# ---------------------------------------------------------------- body map refits -------------------------
d <- readRDS("outputs/models/presentation_data.rds"); regions7 <- levels(d$region7)
fS <- bf(y ~ male + hl + s(year, bs = "ps", k = 6) + s(age, bs = "ps", k = 6))
pri_bm_k <- function(K) do.call(c, lapply(2:K, function(i) { dp <- paste0("mu", i); c(
  prior_string("normal(-2.2, 1)", class = "Intercept", dpar = dp), prior_string("normal(0, 0.5)", class = "b", dpar = dp),
  prior_string("normal(0, 0.2)", class = "b", coef = "syear_1", dpar = dp), prior_string("normal(0, 0.2)", class = "b", coef = "sage_1", dpar = dp),
  prior_string("normal(0, 0.25)", class = "sds", dpar = dp)) }))
fit_b <- function(data, file) brm(fS, data = data %>% mutate(y = as.integer(droplevels(region7))), family = categorical(refcat = 1), prior = pri_bm_k(nlevels(droplevels(data$region7))), chains = CHAINS, iter = ITER, warmup = WARMUP,
  seed = SEED, refresh = 0, control = list(adapt_delta = 0.99, max_treedepth = 12), file = RB(file), file_refit = "on_change")
dm0 <- d %>% filter(!is.na(region7)) %>% mutate(y = as.integer(region7))
bm_sets <- list(B0 = list("Main analysis", dm0),
                B1 = list("Biopsy-confirmed cases only", dm0 %>% filter(specimen %in% "Histology (biopsy)")),
                B2 = list("Possible duplicates removed", dm0 %>% filter(!dup_sensitivity_drop)),
                B3 = list("2014-2025 only", dm0 %>% filter(year >= 2014)))
marg <- function(fit, nd) { pr <- posterior_epred(fit, newdata = nd, ndraws = ND); m <- apply(pr, c(1, 3), mean); colnames(m) <- levels(droplevels(nd$region7)); m }
bm_rob <- imap_dfr(bm_sets, function(s, id) {
  f <- fit_b(s[[2]], paste0(id, "_bodymap")); dat <- s[[2]]; y0 <- if (id == "B3") 2014 else 2010
  a <- marg(f, dat %>% mutate(year = y0)); b <- marg(f, dat %>% mutate(year = 2025))
  sx <- marg(f, dat); cv <- conv_table(f, id)
  bind_rows(
    tibble(quantity = "Head & neck share (%)", x = list(100 * sx[, 1])),
    tibble(quantity = sprintf("Deep-node share change %d to 2025 (pts)", y0), x = list(100 * (b[, "Deep nodes (chest/abdomen)"] - a[, "Deep nodes (chest/abdomen)"]))),
    tibble(quantity = "Male minus female, head & neck share (pts)", x = list(100 * (marg(f, dat %>% mutate(male = 1L))[, 1] - marg(f, dat %>% mutate(male = 0L))[, 1])))) %>%
    mutate(analysis = s[[1]], id = id, n_cases = nrow(dat), med = map_dbl(x, median), lo = map_dbl(x, quantile, .025), hi = map_dbl(x, quantile, .975),
           p_lt0 = map_dbl(x, ~ mean(.x < 0)), max_rhat = cv$max_rhat, min_ess = min(cv$min_ess_bulk, cv$min_ess_tail), divergences = cv$divergences) %>% select(-x) })
write_csv(bm_rob, "outputs/tables/robustness_bodymap.csv"); print(bm_rob, width = 200)

# ---------------------------------------------------------------- symptom duration -----------------------
asmara <- function(z) str_detect(str_to_lower(coalesce(z, "")), "asmara|asmera|godaif|mai temenai|tiravolo|sembel|edaga hamus|paradiso|gejeret|akria|maekel|central")
dd <- d %>% mutate(residence = factor(case_when(is.na(zone_text) | zone_text == "" ~ "Not recorded", asmara(zone_text) ~ "Asmara",
                                                TRUE ~ "Outside Asmara"), levels = c("Asmara", "Outside Asmara", "Not recorded")),
                   site_grp = factor(case_when(region7 %in% "Head & neck nodes" ~ "Head & neck nodes",
                                               region7 %in% c("Axillary nodes", "Inguinal nodes") ~ "Other superficial nodes",
                                               region7 %in% c("Deep nodes (chest/abdomen)", "Serous effusion") ~ "Deep nodes or effusion",
                                               region7 %in% c("Extranodal: GI", "Extranodal: other organs/skin") ~ "Extranodal",
                                               TRUE ~ "Multiple or unspecified"),
                                     levels = c("Head & neck nodes", "Other superficial nodes", "Deep nodes or effusion", "Extranodal", "Multiple or unspecified")),
                   has_dur = as.integer(!is.na(duration_months) & duration_months > 0))
cat("Residence:\n"); print(table(dd$residence))
d5 <- dd %>% filter(has_dur == 1)
fit_dur <- brm(bf(duration_months ~ age_band + male + hl + residence + site_grp + era3), data = d5, family = lognormal(),
  prior = c(prior(normal(1.5, 1), class = Intercept), prior(normal(0, 0.5), class = b), prior(exponential(1), class = sigma)),
  chains = CHAINS, iter = ITER, warmup = WARMUP, seed = SEED, refresh = 0, control = list(adapt_delta = 0.95), file = RB("D1_duration"), file_refit = "on_change")
drd <- as_draws_df(fit_dur); bn <- grep("^b_(?!Intercept)", names(drd), value = TRUE, perl = TRUE)
dur_tab <- map_dfr(bn, ~ tibble(term = sub("^b_", "", .x), ratio = median(exp(drd[[.x]])), lo = quantile(exp(drd[[.x]]), .025),
                                hi = quantile(exp(drd[[.x]]), .975), p_longer = mean(drd[[.x]] > 0)))
print(dur_tab); write_csv(dur_tab, "outputs/tables/duration_determinants.csv")
write_csv(conv_table(fit_dur, "D1_duration"), "outputs/diagnostics/D1_duration_convergence.csv")
yrep <- posterior_predict(fit_dur, ndraws = 2000)
dur_ppc <- tibble(stat = c("median", "p75", "share_gt_12m"), observed = c(median(d5$duration_months), quantile(d5$duration_months, .75), mean(d5$duration_months > 12)),
                  p_ppc = c(mean(apply(yrep, 1, median) >= median(d5$duration_months)), mean(apply(yrep, 1, quantile, .75) >= quantile(d5$duration_months, .75)),
                            mean(rowMeans(yrep > 12) >= mean(d5$duration_months > 12))))
print(dur_ppc); write_csv(dur_ppc, "outputs/diagnostics/D1_duration_ppc.csv")
dur_desc <- d5 %>% summarise(n = n(), median = median(duration_months), q1 = quantile(duration_months, .25), q3 = quantile(duration_months, .75),
                             gt3 = mean(duration_months > 3), gt6 = mean(duration_months > 6), gt12 = mean(duration_months > 12))
print(dur_desc); write_csv(dur_desc, "outputs/tables/duration_descriptive.csv")

# D2: longer history -> more advanced presentation? (cases with a clinical history and a duration)
adv_fit <- function(outcome) {
  da <- d5 %>% filter(!is.na(.data[[outcome]])) %>% mutate(ldur = log2(duration_months), out = .data[[outcome]])
  f <- brm(bf(out ~ ldur + age_band + male + hl + era3), data = da, family = bernoulli(),
           prior = c(prior(normal(0, 1.5), class = Intercept), prior(normal(0, 1), class = b)), chains = CHAINS, iter = ITER, warmup = WARMUP,
           seed = SEED, refresh = 0, file = RB(paste0("D2_", outcome)), file_refit = "on_change")
  x <- exp(as_draws_df(f)$b_ldur)
  tibble(outcome = outcome, n = nrow(da), events = sum(da$out), or_per_doubling = median(x), lo = quantile(x, .025), hi = quantile(x, .975), p_gt1 = mean(x > 1),
         max_rhat = conv_table(f, outcome)$max_rhat) }
adv <- map_dfr(c("bsym", "both_sides", "multi_region"), adv_fit); print(adv); write_csv(adv, "outputs/tables/duration_vs_advanced.csv")

# D3: who has a recorded duration? (selection check)
fit_mis <- brm(bf(has_dur ~ age_band + male + hl + residence + site_grp + era3), data = dd, family = bernoulli(),
  prior = c(prior(normal(0, 1.5), class = Intercept), prior(normal(0, 1), class = b)), chains = CHAINS, iter = ITER, warmup = WARMUP,
  seed = SEED, refresh = 0, file = RB("D3_duration_missing"), file_refit = "on_change")
dm_ <- as_draws_df(fit_mis); bn <- grep("^b_(?!Intercept)", names(dm_), value = TRUE, perl = TRUE)
mis_tab <- map_dfr(bn, ~ tibble(term = sub("^b_", "", .x), or = median(exp(dm_[[.x]])), lo = quantile(exp(dm_[[.x]]), .025), hi = quantile(exp(dm_[[.x]]), .975)))
print(mis_tab); write_csv(mis_tab, "outputs/tables/duration_missingness.csv")

# TB case series (de-identified: year, type, age band, sex, site group, duration; no free text written out)
# "treated" = the note says anti-TB drugs or TB treatment were given; notes that only rule TB out ("no signs of TB",
# "no TB contact") are not counted.
tb <- dd %>% filter(str_detect(coalesce(clinical_text, ""), regex("anti.?tb|tb treatment|tb drugs|antituberc", ignore_case = TRUE))) %>%
  transmute(year, lymphoma_type, age_band, sex, site_grp, duration_months, specimen,
            no_response = str_detect(clinical_text, regex("no respon|resistant|not respon|no change|fail", ignore_case = TRUE)))
print(tb); write_csv(tb, "outputs/tables/tb_case_series_deidentified.csv")
cat("Done.\n")
