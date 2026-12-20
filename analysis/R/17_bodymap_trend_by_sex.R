# 17_bodymap_trend_by_sex.R: share of cases in each body region by year, separately for women and men,
# from the final (v0.4) body-map model; marginal standardisation over the observed age and type mix.
suppressMessages({ library(dplyr); library(readr); library(brms); library(purrr) })
d <- readRDS("outputs/models/presentation_data.rds"); regions7 <- levels(d$region7)
dm <- d %>% filter(!is.na(region7)) %>% mutate(y = as.integer(region7))
fit <- readRDS("outputs/models/v04_m3_bodymap_splines.rds")
out <- map_dfr(c(Female = 0L, Male = 1L), function(mv) map_dfr(2010:2025, function(yy) {
  pr <- posterior_epred(fit, newdata = dm %>% mutate(male = mv, year = yy), ndraws = 1000)
  m <- apply(pr, c(1, 3), mean)
  tibble(year = yy, region = regions7, med = apply(m, 2, median), lo = apply(m, 2, quantile, .025), hi = apply(m, 2, quantile, .975)) }),
  .id = "sex")
write_csv(out, "outputs/tables/v04_m3_shares_by_year_sex.csv"); print(out %>% filter(year %in% c(2010, 2025)), n = 30)
