# 14_model_evaluation.R: manuscript figures for the Bayesian workflow (v0.4 models) and Table 1 -------
# Reads cached fits from 12_prior_calibration.R. Writes:
#   outputs/figures/manuscript/fig_model_evaluation.{pdf,png}   (main text, 6 panels)
#   outputs/figures/manuscript/figS_mcmc_rank.{pdf,png}          (supplement: rank plots)
#   outputs/figures/manuscript/figS_pareto_k.{pdf,png}           (supplement: PSIS diagnostics)
#   outputs/tables/manuscript_table1.csv, outputs/diagnostics/v04_pareto_k_summary.csv,
#   outputs/tables/v04_prior_vs_posterior.csv
source("analysis/R/00_setup.R")
suppressMessages({ library(bayesplot) })
OUT <- "outputs/figures/manuscript"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
ND <- 2000; set.seed(SEED)
grid <- readRDS("outputs/models/v03_m1_objects.rds")$grid
mB <- readRDS("outputs/models/v04_m1B_smooth_era.rds"); mA <- readRDS("outputs/models/v04_m1A_smooth.rds")
mC <- readRDS("outputs/models/v04_m1C_linear_era.rds")
pB04 <- readRDS("outputs/models/v04_m1B_prioronly.rds"); pB03 <- readRDS("outputs/models/v03_m1B_prioronly.rds")
mS <- readRDS("outputs/models/v04_m3_bodymap_splines.rds"); pS <- readRDS("outputs/models/v04_m3_prioronly.rds")

col_obs <- "black"; col_post <- "#2C6E9B"; col_prior <- "#B8860B"; col_alt <- "#B2182B"; col_grey <- "grey55"
yrs <- sort(unique(grid$year)); obs_year <- tapply(grid$y, grid$year, sum)
year_tot <- function(yrep) sapply(yrs, function(yy) rowSums(yrep[, grid$year == yy, drop = FALSE]))
band <- function(M, lab) tibble(year = yrs, model = lab, med = apply(M, 2, median),
  lo95 = apply(M, 2, quantile, .025), hi95 = apply(M, 2, quantile, .975),
  lo50 = apply(M, 2, quantile, .25), hi50 = apply(M, 2, quantile, .75))

# ---- (A) Prior predictive: yearly totals under wide (v0.3) and calibrated (v0.4) priors ---------------
pp <- bind_rows(band(year_tot(suppressWarnings(posterior_predict(pB03, ndraws = ND))), "Wide priors (v0.3)"),
                band(year_tot(suppressWarnings(posterior_predict(pB04, ndraws = ND))), "Calibrated priors (final)")) %>%
  mutate(across(c(med, lo95, hi95, lo50, hi50), ~ pmin(pmax(.x, 0.5), 1e7)),
         model = factor(model, levels = c("Wide priors (v0.3)", "Calibrated priors (final)")))
obs_df <- tibble(year = yrs, y = as.numeric(obs_year))
pA <- ggplot(pp, aes(year)) +
  geom_ribbon(aes(ymin = lo95, ymax = hi95, fill = model), alpha = .25) +
  geom_ribbon(aes(ymin = lo50, ymax = hi50, fill = model), alpha = .45) +
  geom_point(data = obs_df, aes(y = y), colour = col_obs, size = 1.3) +
  scale_y_log10(labels = scales::label_comma(), breaks = 10^(0:7)) +
  scale_fill_manual(values = c(col_grey, col_prior), name = NULL) +
  labs(x = "Year of diagnosis", y = "Cases per year (log scale)", tag = "A",
       subtitle = "Prior predictive check: before seeing the data") +
  theme_pub() + theme(legend.direction = "vertical")

# ---- (B) Posterior predictive: smooth-only vs smooth + recording steps -------------------------------
post <- bind_rows(band(year_tot(posterior_predict(mA, ndraws = ND)), "Smooth trend only"),
                  band(year_tot(posterior_predict(mB, ndraws = ND)), "Smooth trend + recording steps (final)")) %>%
  mutate(model = factor(model, levels = c("Smooth trend only", "Smooth trend + recording steps (final)")))
pBp <- ggplot(post, aes(year)) +
  geom_vline(xintercept = c(2020.5, 2023.5), linetype = "dotted", colour = "grey40") +
  geom_ribbon(aes(ymin = lo95, ymax = hi95, fill = model), alpha = .20) +
  geom_line(aes(y = med, colour = model), linewidth = .7) +
  geom_point(data = obs_df, aes(y = y), colour = col_obs, size = 1.3) +
  scale_fill_manual(values = c(col_alt, col_post), name = NULL) + scale_colour_manual(values = c(col_alt, col_post), name = NULL) +
  annotate("text", x = 2015, y = 0, label = "2015 records lost", size = 2.6, vjust = -0.5, colour = "grey30") +
  labs(x = "Year of diagnosis", y = "Cases per year", tag = "B",
       subtitle = "Posterior predictive check") +
  theme_pub() + theme(legend.direction = "vertical")

# ---- (C) PSIS-LOO model comparison -------------------------------------------------------------------
loos <- list(`Smooth trend only` = loo(mA), `Straight line + recording steps` = loo(mC),
             `Smooth trend + recording steps (final)` = loo(mB))
lc <- as.data.frame(loo_compare(loos))
lc$model <- names(loos)[match(round(lc$elpd_loo, 4), round(sapply(loos, function(l) l$estimates["elpd_loo", 1]), 4))]
pk <- imap_dfr(loos, ~ tibble(model = .y, k = .x$diagnostics$pareto_k))
pk_sum <- pk %>% group_by(model) %>% summarise(n = n(), max_k = max(k), n_k_gt_0.7 = sum(k > 0.7), n_k_gt_0.5 = sum(k > 0.5))
write_csv(pk_sum, "outputs/diagnostics/v04_pareto_k_summary.csv"); print(pk_sum)
pC <- ggplot(lc %>% mutate(model = factor(model, levels = rev(names(loos)))), aes(elpd_diff, model)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_errorbarh(aes(xmin = elpd_diff - 2 * se_diff, xmax = elpd_diff + 2 * se_diff), height = .15, colour = col_post) +
  geom_point(size = 2.2, colour = col_post) +
  geom_text(aes(label = sprintf("%.1f (SE %.1f)", elpd_diff, se_diff)), vjust = -1, size = 2.7) +
  labs(x = "Difference in expected log predictive density\nvs best model (\u00b12 SE)", y = NULL, tag = "C",
       subtitle = "Leave-one-out cross-validation (PSIS-LOO)") + theme_pub()

# ---- (D) Prior vs posterior for the key incidence quantities ------------------------------------------
dpr <- as_draws_df(pB04); dpo <- as_draws_df(mB)
mf <- function(fit) { nd <- tibble(year = 2023, sex = factor(c("Female", "Male")), agem = 42.5, type2 = factor("NHL/NOS", levels = levels(grid$type2)),
                                   era3 = factor("2021_23", levels = levels(grid$era3)), lpop = 0)
  r <- exp(posterior_linpred(fit, newdata = nd, ndraws = ND)); r[, 2] / r[, 1] }
pq <- function(x, q, s) tibble(quantity = q, stage = s, med = median(x), lo = quantile(x, .025), hi = quantile(x, .975))
pvp <- bind_rows(
  pq(exp(dpr$b_era32021_23), "Recording step\n2021-23 (RR)", "Prior"), pq(exp(dpo$b_era32021_23), "Recording step\n2021-23 (RR)", "Posterior"),
  pq(exp(dpr$b_era32024_25), "Recording step\n2024-25 (RR)", "Prior"), pq(exp(dpo$b_era32024_25), "Recording step\n2024-25 (RR)", "Posterior"),
  pq(mf(pB04), "Male:female\nNHL (RR)", "Prior"), pq(mf(mB), "Male:female\nNHL (RR)", "Posterior")) %>%
  mutate(stage = factor(stage, levels = c("Prior", "Posterior")))
pvp <- pvp %>% group_by(quantity) %>% mutate(contraction = 1 - (log(hi[stage == "Posterior"]) - log(lo[stage == "Posterior"])) /
                                               (log(hi[stage == "Prior"]) - log(lo[stage == "Prior"]))) %>% ungroup()
write_csv(pvp, "outputs/tables/v04_prior_vs_posterior.csv"); print(pvp)
pD <- ggplot(pvp, aes(med, quantity, colour = stage)) +
  geom_vline(xintercept = 1, colour = "grey50", linetype = "dashed") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = .2, position = position_dodge(width = .5)) +
  geom_point(size = 2, position = position_dodge(width = .5)) +
  scale_x_log10(breaks = c(.25, .5, 1, 2, 4, 8)) +
  scale_colour_manual(values = c(Prior = col_prior, Posterior = col_post), name = NULL) +
  labs(x = "Rate ratio (log scale), 95% interval", y = NULL, tag = "D",
       subtitle = "What the data added: prior vs posterior") + theme_pub()

# ---- (E) Body-map posterior predictive: 7 regions x 4 periods ----------------------------------------
ppc3 <- read_csv("outputs/diagnostics/v04_m3_ppc.csv", show_col_types = FALSE) %>%
  mutate(block = recode(block, "(2009,2013]" = "2010-13", "(2013,2017]" = "2014-17", "(2017,2021]" = "2018-21", "(2021,2025]" = "2022-25"),
         region = str_replace(region, " \\(chest/abdomen\\)", ""), region = factor(region, levels = rev(unique(region))))
pE <- ggplot(ppc3, aes(y = region)) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = .3, colour = col_post, alpha = .7) +
  geom_point(aes(x = obs), size = 1.4, colour = col_obs) + facet_wrap(~ block, nrow = 2, scales = "free_x") +
  labs(x = "Cases in each region (point = observed;\nbar = 95% posterior predictive interval)", y = NULL, tag = "E",
       subtitle = sprintf("Body-map model: %d of %d counts inside\ntheir 95%% interval", sum(ppc3$inside), nrow(ppc3))) +
  theme_pub() + theme(axis.text.x = element_text(size = 7))

# ---- (F) Body-map prior sensitivity: change 2010 to 2025 ----------------------------------------------
psens <- read_csv("outputs/diagnostics/v04_m3_prior_comparison.csv", show_col_types = FALSE) %>%
  mutate(prior = recode(prior, "v0.3 (wide)" = "Wide priors (v0.3)", "v0.4 (calibrated)" = "Calibrated priors (final)"),
         prior = factor(prior, levels = c("Wide priors (v0.3)", "Calibrated priors (final)")),
         region = str_replace(region, " \\(chest/abdomen\\)", ""), region = factor(region, levels = rev(unique(region))))
pF <- ggplot(psens, aes(100 * med, region, colour = prior)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_errorbarh(aes(xmin = 100 * lo, xmax = 100 * hi), height = .25, position = position_dodge(width = .6)) +
  geom_point(size = 1.8, position = position_dodge(width = .6)) +
  scale_colour_manual(values = c(col_grey, col_post), name = NULL) +
  labs(x = "Change in share, 2010 to 2025\n(percentage points)", y = NULL, tag = "F",
       subtitle = "Prior sensitivity of the body-map trends") + theme_pub()

pF <- pF + theme(legend.position = "bottom", legend.direction = "vertical")
fig <- (pA | pBp) / (pC | pD) / (pE | pF) + plot_layout(heights = c(1, .8, 1.25))
ggsave(file.path(OUT, "fig_model_evaluation.pdf"), fig, width = 10, height = 10.5)
ggsave(file.path(OUT, "fig_model_evaluation.png"), fig, width = 10, height = 10.5, dpi = 300, bg = "white")

# ---- Supplement: rank plots and Pareto k ---------------------------------------------------------------
color_scheme_set("blue")
rB <- mcmc_rank_overlay(as.array(mB), pars = c("b_Intercept", "b_era32021_23", "b_era32024_25", "b_sexMale", "sds_syear_1", "shape")) +
  labs(tag = "A", subtitle = "Incidence model (smooth trend + recording steps)")
rS <- mcmc_rank_overlay(as.array(mS), pars = c("b_mu2_Intercept", "b_mu4_Intercept", "b_mu4_male", "bs_mu4_syear_1", "sds_mu4_syear_1", "b_mu6_hl")) +
  labs(tag = "B", subtitle = "Body-map model (selected parameters)")
ggsave(file.path(OUT, "figS_mcmc_rank.pdf"), rB / rS, width = 9, height = 9)
ggsave(file.path(OUT, "figS_mcmc_rank.png"), rB / rS, width = 9, height = 9, dpi = 250, bg = "white")
lS <- loo(mS)
pk2 <- bind_rows(pk %>% filter(model == "Smooth trend + recording steps (final)") %>% mutate(model = "Incidence model (final)", i = row_number()),
                 tibble(model = "Body-map model", k = lS$diagnostics$pareto_k, i = seq_along(k)))
pkp <- ggplot(pk2, aes(i, k)) + geom_hline(yintercept = .5, linetype = "dotted", colour = "grey40") + geom_hline(yintercept = .7, linetype = "dashed", colour = "grey40") +
  geom_point(size = .8, alpha = .6, colour = col_post) + facet_wrap(~ model, scales = "free_x") +
  labs(x = "Observation", y = "Pareto k") + theme_pub()
ggsave(file.path(OUT, "figS_pareto_k.pdf"), pkp, width = 8, height = 3.2)
ggsave(file.path(OUT, "figS_pareto_k.png"), pkp, width = 8, height = 3.2, dpi = 250, bg = "white")
write_csv(bind_rows(pk_sum, tibble(model = "Body-map model", n = length(lS$diagnostics$pareto_k), max_k = max(lS$diagnostics$pareto_k),
                                   n_k_gt_0.7 = sum(lS$diagnostics$pareto_k > .7), n_k_gt_0.5 = sum(lS$diagnostics$pareto_k > .5))),
          "outputs/diagnostics/v04_pareto_k_summary.csv")

# ---- Table 1: cohort characteristics by recording era --------------------------------------------------
t1 <- ana %>% mutate(era = recode(as.character(era3), pre2021 = "2010-20", `2021_23` = "2021-23", `2024_25` = "2024-25"),
                     era = if_else(is.na(era), "Date missing", era))
cnt <- function(d, lab, cond) d %>% group_by(era) %>% summarise(v = sprintf("%d (%.0f)", sum(cond(pick(everything())), na.rm = TRUE), 100 * mean(cond(pick(everything())), na.rm = TRUE))) %>% mutate(row = lab)
nhl <- function(x) x$lymphoma_type %in% c("NHL", "Lymphoma, unspecified")
rows <- bind_rows(
  t1 %>% group_by(era) %>% summarise(v = as.character(n())) %>% mutate(row = "Cases, n"),
  t1 %>% group_by(era) %>% summarise(v = sprintf("%.0f (%.0f-%.0f)", median(age, na.rm = TRUE), quantile(age, .25, na.rm = TRUE), quantile(age, .75, na.rm = TRUE))) %>% mutate(row = "Age, median (IQR), years"),
  cnt(t1, "Age < 15 years", function(x) x$age < 15), cnt(t1, "Age >= 60 years", function(x) x$age >= 60),
  cnt(t1, "Male", function(x) x$sex == "Male"),
  cnt(t1, "Hodgkin lymphoma", function(x) x$lymphoma_type == "HL"), cnt(t1, "Non-Hodgkin lymphoma", function(x) x$lymphoma_type == "NHL"),
  cnt(t1, "Lymphoma, type unspecified", function(x) x$lymphoma_type == "Lymphoma, unspecified"),
  cnt(t1, "Needle cytology (FNA) only", function(x) x$specimen == "Cytology (FNA)"), cnt(t1, "Tissue biopsy", function(x) x$specimen == "Histology (biopsy)"),
  cnt(t1, "Body fluid", function(x) x$specimen == "Body fluid"),
  cnt(t1, "Written clinical history", function(x) x$has_clinical_text))
tab1 <- rows %>% pivot_wider(names_from = era, values_from = v) %>% select(row, `2010-20`, `2021-23`, `2024-25`, any_of("Date missing"))
tot <- bind_rows(
  tibble(row = "Cases, n", Total = as.character(nrow(t1))),
  tibble(row = "Age, median (IQR), years", Total = sprintf("%.0f (%.0f-%.0f)", median(t1$age, na.rm = TRUE), quantile(t1$age, .25, na.rm = TRUE), quantile(t1$age, .75, na.rm = TRUE))))
tf <- function(lab, x) tibble(row = lab, Total = sprintf("%d (%.0f)", sum(x, na.rm = TRUE), 100 * mean(x, na.rm = TRUE)))
tot <- bind_rows(tot, tf("Age < 15 years", t1$age < 15), tf("Age >= 60 years", t1$age >= 60), tf("Male", t1$sex == "Male"),
                 tf("Hodgkin lymphoma", t1$lymphoma_type == "HL"), tf("Non-Hodgkin lymphoma", t1$lymphoma_type == "NHL"),
                 tf("Lymphoma, type unspecified", t1$lymphoma_type == "Lymphoma, unspecified"),
                 tf("Needle cytology (FNA) only", t1$specimen == "Cytology (FNA)"), tf("Tissue biopsy", t1$specimen == "Histology (biopsy)"),
                 tf("Body fluid", t1$specimen == "Body fluid"), tf("Written clinical history", t1$has_clinical_text))
tab1 <- tab1 %>% left_join(tot, by = "row"); print(tab1, width = 200)
write_csv(tab1, "outputs/tables/manuscript_table1.csv")
sub <- ana %>% filter(lymphoma_type == "NHL") %>% mutate(s = case_when(
  is.na(nhl_subtype) | str_detect(nhl_subtype, "Not Otherwise|NOS|^diffuse$|Pleomorphic") ~ "No specific subtype",
  str_detect(nhl_subtype, "Small|SLL|CLL|Lymphoplasm|Hairy|Follicular|MALT|Marginal") ~ "Low-grade B-cell subtype named",
  TRUE ~ "Aggressive subtype named")) %>% count(s) %>% mutate(pct = 100 * n / sum(n))
print(sub); write_csv(sub, "outputs/tables/manuscript_nhl_subtype_groups.csv")
cat("Done.\n")
