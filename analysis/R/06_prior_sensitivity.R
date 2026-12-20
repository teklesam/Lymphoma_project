# 06_prior_sensitivity.R: refit headline presentation models under vague and tighter priors ----
source("analysis/R/00_setup.R")
d <- readRDS("outputs/models/presentation_data.rds")
regions7 <- levels(d$region7); dm <- d %>% filter(!is.na(region7)) %>% mutate(y = as.integer(region7))
fit_cat <- function(sd_b, file) {
  pri <- do.call(c, lapply(2:7, function(i) c(prior_string(sprintf("normal(0, %s)", sd_b), class = "b", dpar = paste0("mu", i)),
                                             prior_string("normal(0, 2)", class = "Intercept", dpar = paste0("mu", i)))))
  brm(bf(y ~ period + age_band + male + hl), data = dm, family = categorical(refcat = 1), prior = pri, chains = CHAINS,
      iter = ITER, warmup = WARMUP, seed = SEED, refresh = 0, file = file.path("outputs/models", file), file_refit = "on_change")
}
deep_change <- function(fit) {
  p <- function(per) { nd <- dm %>% mutate(period = factor(per, levels = levels(dm$period)))
    apply(posterior_epred(fit, newdata = nd, ndraws = 2000), c(1, 3), mean)[, 4] }
  x <- p("2023-25") - p("2010-14"); c(q3(x), p_decrease = mean(x < 0))
}
cats <- list(`N(0,0.5)` = fit_cat(0.5, "s_m3a_sd05"), `N(0,1) primary` = readRDS("outputs/models/m3a_bodymap_period.rds"),
             `N(0,2.5) vague` = fit_cat(2.5, "s_m3a_sd25"))
s1 <- imap_dfr(cats, ~ tibble(prior = .y, quantity = "Deep nodes: change in share 2010-14 -> 2023-25", !!!as.list(deep_change(.x))))
fit_bin <- function(f, sub, sd_b, file) brm(f, data = filter(d, !!sub), family = bernoulli(),
  prior = c(prior(normal(0, 1.5), class = Intercept), prior_string(sprintf("normal(0, %s)", sd_b), class = "b")),
  chains = CHAINS, iter = ITER, warmup = WARMUP, seed = SEED, refresh = 0, file = file.path("outputs/models", file), file_refit = "on_change")
s2 <- map_dfr(list(list("multi_region", multi_region ~ era3 + yr10 + age_band + male + hl + fna),
                   list("b_symptoms", bsym ~ era3 + yr10 + age_band + male + hl + fna),
                   list("both_sides", both_sides ~ era3 + yr10 + age_band + male + hl + fna)), function(o) {
  sub <- if (o[[1]] == "b_symptoms") quote(has_clinical_text & !is.na(bsym)) else quote(has_clinical_text)
  map_dfr(c(0.5, 1, 2.5), function(s) { f <- fit_bin(bf(o[[2]]), sub, s, paste0("s_", o[[1]], "_sd", s * 10))
    dr <- as_draws_df(f); bind_rows(
      tibble(prior = sprintf("N(0,%s)", s), quantity = paste(o[[1]], "OR 2021-23 vs pre-2021"), !!!as.list(q3(exp(dr$b_era32021_23)))),
      tibble(prior = sprintf("N(0,%s)", s), quantity = paste(o[[1]], "OR 2024-25 vs pre-2021"), !!!as.list(q3(exp(dr$b_era32024_25))))) })
})
out <- bind_rows(s1, s2) %>% mutate(across(where(is.numeric), ~ round(.x, 3)))
print(out, n = 40); write_csv(out, "outputs/diagnostics/m3_prior_sensitivity.csv")
