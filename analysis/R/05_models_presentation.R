# 05_models_presentation.R: Models 3-6 -----------------------------------------------------------
# 3a  Body-map multinomial: sampled site (Meron's 13-category scheme, same in all years)
#     collapsed to 7 body regions. "Multiple LN sites" (coded only from 2021) and
#     "Other/Unspecified" are excluded in the primary analysis (complete-case is valid under
#     MAR given the covariates in the model); sensitivity keeps "unspecified" as a category.
# 3b  Extranodal presentation (binary).
# 3c  Extent of disease from clinical text among cases WITH a documented history.
# 4   Age patterns (from 3a).   5  Symptom duration (log-normal).   6  Diagnostic quality.
source("analysis/R/00_setup.R")
regions7 <- c("Head & neck nodes", "Axillary nodes", "Inguinal nodes", "Deep nodes (chest/abdomen)",
              "Extranodal: GI", "Extranodal: other organs/skin", "Serous effusion")
d <- ana %>% filter(!is.na(year), !is.na(age)) %>%
  mutate(region7 = case_when(
           site_cat13 %in% c("Cervical LN", "Submandibular LN", "Supraclavicular LN") ~ regions7[1],
           site_cat13 == "Axillary LN" ~ regions7[2], site_cat13 == "Inguinal LN" ~ regions7[3],
           site_cat13 %in% c("Mediastinal/Thoracic LN", "Mesenteric/Abdominal LN") ~ regions7[4],
           site_cat13 == "Extranodal - GI" ~ regions7[5],
           site_cat13 %in% c("Extranodal - Other organs", "Skin / Soft tissue") ~ regions7[6],
           site_cat13 == "Fluid samples" ~ regions7[7], TRUE ~ NA_character_),
         region7 = factor(region7, levels = regions7),
         region8u = factor(coalesce(as.character(region7), if_else(site_cat13 == "Multiple LN sites", NA_character_, "Unspecified")),
                           levels = c(regions7, "Unspecified")),
         period = factor(cut(year, c(2009, 2014, 2019, 2022, 2025), labels = c("2010-14", "2015-19", "2020-22", "2023-25"))),
         age_band = band_of(age), hl = as.integer(lymphoma_type %in% "HL"), male = as.integer(sex == "Male"),
         yr10 = (year - 2017.5) / 10,
         fna = as.integer(specimen %in% "Cytology (FNA)"),
         extranodal = case_when(site_cat13 %in% c("Extranodal - GI", "Extranodal - Other organs", "Skin / Soft tissue", "Fluid samples") ~ 1L,
                                str_detect(site_cat13, "LN") ~ 0L, TRUE ~ NA_integer_),
         multi_region = as.integer(n_nodal_regions >= 2 | generalised_text),
         both_sides = as.integer(both_sides_diaph), bsym = as.integer(b_symptom_any), organo = as.integer(organomegaly))
saveRDS(d, "outputs/models/presentation_data.rds")
fitb <- function(f, data, fam, pri, file, ...) brm(f, data = data, family = fam, prior = pri, chains = CHAINS,
  iter = ITER, warmup = WARMUP, seed = SEED, refresh = 0, control = list(adapt_delta = 0.95),
  file = file.path("outputs/models", file), file_refit = "on_change", ...)

# ---- 3a multinomial ------------------------------------------------------------------------------
dm <- d %>% filter(!is.na(region7))
cat("Body-map model n =", nrow(dm), "\n"); print(table(dm$region7, dm$period))
# N(0,1) on every category-specific log-odds coefficient = shrinkage toward "no difference" that
# keeps the sparse cells (e.g. effusion, deep nodes) stable; intercepts N(0,2).
dp <- levels(dm$region7)[-1]; mu <- paste0("mu", make.names(seq_along(dp) + 1))
pri_cat <- prior(normal(0, 1), class = b) + prior(normal(0, 2), class = Intercept)
pri_cat <- do.call(c, lapply(seq_along(dp), function(i) c(
  prior_string("normal(0, 1)", class = "b", dpar = paste0("mu", i + 1)),
  prior_string("normal(0, 2)", class = "Intercept", dpar = paste0("mu", i + 1)))))
dm$y <- as.integer(dm$region7)
m3a <- fitb(bf(y ~ period + age_band + male + hl), dm, categorical(refcat = 1), pri_cat, "m3a_bodymap_period")
m3a_era <- fitb(bf(y ~ era3 + yr10 + age_band + male + hl), dm, categorical(refcat = 1), pri_cat, "m3a_bodymap_era")
du <- d %>% filter(!is.na(region8u)) %>% mutate(y = as.integer(region8u))
pri_cat8 <- do.call(c, lapply(2:8, function(i) c(prior_string("normal(0, 1)", class = "b", dpar = paste0("mu", i)),
  prior_string("normal(0, 2)", class = "Intercept", dpar = paste0("mu", i)))))
m3a_u <- fitb(bf(y ~ period + age_band + male + hl), du, categorical(refcat = 1), pri_cat8, "m3a_bodymap_with_unspecified")

# Marginal (population-averaged) probability of each region by period: set every case's period
# to p, predict, average over cases -> standardised to the pooled age/sex/type mix.
marg_period <- function(fit, data, levs, ndraw = 2000) {
  map_dfr(levels(data$period), function(p) {
    nd <- data %>% mutate(period = factor(p, levels = levels(data$period)))
    pr <- posterior_epred(fit, newdata = nd, ndraws = ndraw)         # draws x n x K
    pm <- apply(pr, c(1, 3), mean)                                    # draws x K
    colnames(pm) <- levs
    as_tibble(pm) %>% mutate(.draw = row_number(), period = p) })
}
mp <- marg_period(m3a, dm, regions7) %>% pivot_longer(all_of(regions7), names_to = "region", values_to = "p")
saveRDS(mp, "outputs/models/m3a_marginal_draws.rds")
bodymap_tab <- mp %>% group_by(period, region) %>% summarise(med = median(p), lo = quantile(p, .025), hi = quantile(p, .975))
obs_tab <- dm %>% count(period, region = as.character(region7)) %>% group_by(period) %>% mutate(obs = n / sum(n))
bodymap_tab <- bodymap_tab %>% left_join(obs_tab, by = c("period", "region"))
write_csv(bodymap_tab, "outputs/tables/m3a_bodymap_probabilities.csv"); print(bodymap_tab, n = 40)
change <- mp %>% filter(period %in% c("2010-14", "2023-25")) %>% pivot_wider(names_from = period, values_from = p) %>%
  mutate(diff = `2023-25` - `2010-14`) %>% group_by(region) %>%
  summarise(diff_med = median(diff), lo = quantile(diff, .025), hi = quantile(diff, .975), p_increase = mean(diff > 0))
print(change); write_csv(change, "outputs/tables/m3a_change_2010_14_to_2023_25.csv")

# Sensitivity: same quantity with "Unspecified" as a category (renormalised over known regions)
mpu <- marg_period(m3a_u, du, c(regions7, "Unspecified")) %>%
  mutate(across(all_of(regions7), ~ .x / (1 - Unspecified))) %>% select(-Unspecified) %>%
  pivot_longer(all_of(regions7), names_to = "region", values_to = "p")
chg_u <- mpu %>% filter(period %in% c("2010-14", "2023-25")) %>% pivot_wider(names_from = period, values_from = p) %>%
  mutate(diff = `2023-25` - `2010-14`) %>% group_by(region) %>% summarise(diff_med = median(diff), p_increase = mean(diff > 0))
write_csv(chg_u, "outputs/tables/m3a_change_sensitivity_unspecified.csv")

# Model 4: age pattern (marginal over period/sex/type)
ma <- map_dfr(levels(dm$age_band), function(a) {
  nd <- dm %>% mutate(age_band = factor(a, levels = levels(dm$age_band)))
  pm <- apply(posterior_epred(m3a, newdata = nd, ndraws = 2000), c(1, 3), mean); colnames(pm) <- regions7
  as_tibble(pm) %>% mutate(age_band = a) }) %>% pivot_longer(all_of(regions7), names_to = "region", values_to = "p") %>%
  group_by(age_band, region) %>% summarise(med = median(p), lo = quantile(p, .025), hi = quantile(p, .975))
write_csv(ma, "outputs/tables/m4_region_by_age.csv")

# ---- 3b-3c, 6: binary outcomes, common form ------------------------------------------------------
pri_l <- c(prior(normal(0, 1.5), class = Intercept), prior(normal(0, 1), class = b))
bin_models <- list(
  extranodal   = list(f = extranodal ~ era3 + yr10 + age_band + male + hl, sub = quote(!is.na(extranodal))),
  multi_region = list(f = multi_region ~ era3 + yr10 + age_band + male + hl + fna, sub = quote(has_clinical_text)),
  both_sides   = list(f = both_sides ~ era3 + yr10 + age_band + male + hl + fna, sub = quote(has_clinical_text)),
  b_symptoms   = list(f = bsym ~ era3 + yr10 + age_band + male + hl + fna, sub = quote(has_clinical_text & !is.na(bsym))),
  organomegaly = list(f = organo ~ era3 + yr10 + age_band + male + hl + fna, sub = quote(has_clinical_text & !is.na(organo))),
  fna_only     = list(f = fna ~ era3 + yr10 + age_band + male, sub = quote(!is.na(specimen))),
  nos          = list(f = nos ~ era3 + yr10 + age_band + male + fna, sub = quote(lymphoma_type != "HL" | is.na(lymphoma_type))),
  grade_recorded = list(f = graded ~ era3 + yr10 + age_band + male + fna, sub = quote(lymphoma_type %in% c("NHL", "Lymphoma, unspecified"))))
d <- d %>% mutate(nos = as.integer(lymphoma_type %in% "Lymphoma, unspecified" |
                    (lymphoma_type %in% "NHL" & (is.na(nhl_subtype) | str_detect(nhl_subtype, "Otherwise|NOS|^diffuse$")))),
                  graded = as.integer(str_detect(coalesce(grade, ""), "High|Low")))
bins <- imap(bin_models, function(m, nm) { dd <- d %>% filter(!!m$sub)
  fitb(bf(m$f), dd, bernoulli(), pri_l, paste0("m3_bin_", nm)) })
bin_eff <- imap_dfr(bins, function(f, nm) {
  dr <- as_draws_df(f); n <- nobs(f)
  bind_rows(
    tibble(outcome = nm, n = n, term = "OR 2021-23 vs pre-2021", !!!as.list(q3(exp(dr$b_era32021_23))), p_gt1 = mean(dr$b_era32021_23 > 0)),
    tibble(outcome = nm, n = n, term = "OR 2024-25 vs pre-2021", !!!as.list(q3(exp(dr$b_era32024_25))), p_gt1 = mean(dr$b_era32024_25 > 0)),
    tibble(outcome = nm, n = n, term = "OR per decade (within era)", !!!as.list(q3(exp(dr$b_yr10))), p_gt1 = mean(dr$b_yr10 > 0)))
}) %>% mutate(across(med:hi, ~ round(.x, 2)), p_gt1 = round(p_gt1, 3))
print(bin_eff, n = 40); write_csv(bin_eff, "outputs/tables/m3_m6_binary_effects.csv")
# Observed proportions by era (denominators shown)
obs_bin <- d %>% group_by(era3) %>% summarise(
  n = n(), extranodal = mean(extranodal, na.rm = TRUE), n_hx = sum(has_clinical_text),
  multi_region = mean(multi_region[has_clinical_text]), both_sides = mean(both_sides[has_clinical_text]),
  b_symptoms = mean(bsym[has_clinical_text], na.rm = TRUE), organomegaly = mean(organo[has_clinical_text], na.rm = TRUE),
  fna = mean(fna), nos_nonHL = mean(nos[lymphoma_type != "HL"], na.rm = TRUE), graded = mean(graded[lymphoma_type != "HL"], na.rm = TRUE))
print(obs_bin); write_csv(obs_bin, "outputs/tables/m3_m6_observed_by_era.csv")

# ---- Model 5: symptom duration ---------------------------------------------------------------------
dd5 <- d %>% filter(!is.na(duration_months), duration_months > 0)
m5 <- fitb(bf(duration_months ~ era3 + yr10 + age_band + male + hl + extranodal_any),
           dd5 %>% mutate(extranodal_any = coalesce(extranodal, 0L)), lognormal(),
           c(prior(normal(1.5, 1), class = Intercept), prior(normal(0, 0.5), class = b), prior(exponential(1), class = sigma)), "m5_duration")
dr <- as_draws_df(m5)
dur_eff <- bind_rows(
  tibble(term = "Ratio of median duration 2021-23 vs pre-2021", !!!as.list(q3(exp(dr$b_era32021_23)))),
  tibble(term = "Ratio of median duration 2024-25 vs pre-2021", !!!as.list(q3(exp(dr$b_era32024_25)))),
  tibble(term = "Ratio per decade (within era)", !!!as.list(q3(exp(dr$b_yr10)))),
  tibble(term = "HL vs NHL", !!!as.list(q3(exp(dr$b_hl))))) %>% mutate(n = nrow(dd5))
print(dur_eff); write_csv(dur_eff, "outputs/tables/m5_duration_effects.csv")
print(dd5 %>% group_by(era3) %>% summarise(n = n(), median = median(duration_months), q1 = quantile(duration_months, .25), q3 = quantile(duration_months, .75), gt6 = mean(duration_months > 6)))
yrep <- posterior_predict(m5, ndraws = 1000)
cat("PPC duration: P(rep median >= obs) =", mean(apply(yrep, 1, median) >= median(dd5$duration_months)),
    "; P(rep share >12m >= obs) =", mean(rowMeans(yrep > 12) >= mean(dd5$duration_months > 12)), "\n")

# ---- Convergence for all ---------------------------------------------------------------------------
conv <- bind_rows(conv_table(m3a, "m3a_period"), conv_table(m3a_era, "m3a_era"), conv_table(m3a_u, "m3a_unspecified"),
                  imap_dfr(bins, conv_table), conv_table(m5, "m5_duration"))
print(conv, n = 30); write_csv(conv, "outputs/diagnostics/m3_m6_convergence.csv")
# PPC for the multinomial: observed category counts within 95% predictive intervals, by period
yr3 <- posterior_predict(m3a, ndraws = 1000)
ppc3 <- map_dfr(levels(dm$period), function(p) { i <- dm$period == p
  map_dfr(seq_along(regions7), function(k) { r <- rowSums(yr3[, i, drop = FALSE] == k)
    tibble(period = p, region = regions7[k], obs = sum(dm$y[i] == k), lo = quantile(r, .025), hi = quantile(r, .975)) }) }) %>%
  mutate(inside = obs >= lo & obs <= hi)
cat("Multinomial PPC: cells inside 95% PI =", sum(ppc3$inside), "/", nrow(ppc3), "\n")
write_csv(ppc3, "outputs/diagnostics/m3a_ppc_cells.csv")
lc <- loo_compare(loo(m3a), loo(m3a_era)); print(lc)
