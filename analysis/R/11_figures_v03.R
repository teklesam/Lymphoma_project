# 11_figures_v03.R: v0.3 figures (B-spline models, anatomical male/female body maps) --------------
# No in-figure titles: the takeaway sentence lives in the caption (report). Okabe-Ito colours with
# one meaning each across the report: women = reddish purple, men = blue, model = blue ribbon,
# underlying trend = green, GLOBOCAN = vermillion, observed = black/grey.
source("analysis/R/00_setup.R"); source("analysis/R/body_silhouettes.R"); library(scales)
OI <- c(orange = "#E69F00", skyblue = "#56B4E9", green = "#009E73", yellow = "#F0E442",
        blue = "#0072B2", vermillion = "#D55E00", purple = "#CC79A7", grey = "#999999")
SEX_COL <- c(Female = "#CC79A7", Male = "#0072B2"); SEX_LAB <- c(Female = "Women", Male = "Men")
fig_dir <- "outputs/figures/v03"; dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
save_fig <- function(p, name, w, h) { ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 400, bg = "white", device = ragg::agg_png)
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h, bg = "white", device = grDevices::pdf) }
pc <- function(m, l, h) sprintf("%.0f%% (%.0f–%.0f)", 100 * m, 100 * l, 100 * h)
yr_axis <- scale_x_continuous(breaks = seq(2010, 2025, 1), labels = function(x) ifelse(x %% 5 == 0, x, ""), minor_breaks = NULL)
era_rules <- list(geom_vline(xintercept = c(2020.5, 2023.5), linetype = 3, colour = "grey45"),
                  annotate("text", x = c(2020.6, 2023.6), y = 0.05, vjust = 0, hjust = 0, size = 2.4, colour = "grey30",
                           label = c("2021: pathology\nresidency (1→3\npathologists)", "2024: lab\ninformation\nsystem")))

# ---- Figure 2: incidence, as recorded vs underlying -------------------------------------------------
emp <- read_csv("outputs/tables/m1_empirical_crude_asr_by_year.csv", show_col_types = FALSE)
asr <- read_csv("outputs/tables/v03_m1_asr_by_year.csv", show_col_types = FALSE)
rec <- asr %>% filter(str_starts(series, "B: smooth \\+")) %>% mutate(seg = cut(year, c(2009, 2014, 2020, 2023, 2026)))
und <- asr %>% filter(str_detect(series, "underlying"))
glob <- read_csv("data/external/globocan_eritrea.csv", show_col_types = FALSE)
glob_cases <- sum(glob$new_cases[glob$site %in% c("NHL", "Hodgkin lymphoma")])
# Underlying trend as an index (rate in each year / rate in 2022) from the year B-spline alone:
# the recording steps and the overall level cancel, so the band shows only uncertainty in shape.
mB <- readRDS("outputs/models/v03_m1B_smooth_era.rds")
ndi <- tibble(year = 2010:2025, sex = factor("Female", levels = c("Female", "Male")), agem = 42.5,
              type2 = factor("NHL/NOS", levels = c("HL", "NHL/NOS")), era3 = factor("2021_23", levels = c("pre2021", "2021_23", "2024_25")), lpop = 0)
li <- posterior_linpred(mB, newdata = ndi, ndraws = 4000); idx <- exp(li - li[, ndi$year == 2022])
idx_tab <- tibble(year = ndi$year, med = apply(idx, 2, median), lo = apply(idx, 2, quantile, .025), hi = apply(idx, 2, quantile, .975),
                  lo80 = apply(idx, 2, quantile, .10), hi80 = apply(idx, 2, quantile, .90))
write_csv(idx_tab, "outputs/tables/v03_m1_underlying_index.csv")
p2c <- ggplot(idx_tab, aes(year)) + geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = OI["green"], alpha = .15) + geom_ribbon(aes(ymin = lo80, ymax = hi80), fill = OI["green"], alpha = .25) +
  geom_line(aes(y = med), colour = OI["green"], linewidth = 1) + yr_axis +
  scale_y_log10(breaks = c(.25, .5, 1, 2, 4), labels = c("0.25", "0.5", "1", "2", "4")) + coord_cartesian(ylim = c(.2, 5)) +
  annotate("text", x = 2009.6, y = 4.3, hjust = 0, size = 2.7, colour = "grey25", label = "Dashed line = same rate as in 2022; bands = 80% and 95% credible intervals") +
  labs(x = NULL, y = "Underlying rate relative\nto 2022 (log scale)", tag = "B") + theme_pub()
p2a <- ggplot() +
  geom_ribbon(data = rec, aes(year, ymin = lo, ymax = hi, group = seg), fill = OI["blue"], alpha = .22) +
  geom_line(data = rec, aes(year, med, group = seg), colour = OI["blue"], linewidth = 1) +
  geom_pointrange(data = emp, aes(year, asr, ymin = asr_lo, ymax = asr_hi), size = .25, linewidth = .4, colour = "grey15") +
  annotate("text", x = 2009.6, y = 4.25, hjust = 0, size = 2.7, colour = OI["blue"], label = "Blue line and band: model (B-spline in year + steps at 2021 and 2024), 95% CrI") +
  annotate("text", x = 2009.6, y = 3.9, hjust = 0, size = 2.7, colour = "grey15", label = "Black: observed rate with 95% interval") + era_rules + yr_axis +
  scale_y_continuous(breaks = 0:4, expand = expansion(c(0, .02))) + coord_cartesian(ylim = c(0, 4.5)) +
  labs(x = NULL, y = "Age-standardised incidence\nper 100,000 per year", tag = "A") + theme_pub()
p2b <- ggplot(emp, aes(year, cases)) + geom_col(fill = "grey60", width = .7) +
  geom_hline(yintercept = glob_cases, linetype = 2, colour = OI["vermillion"]) +
  annotate("text", x = 2009.7, y = glob_cases, vjust = -0.5, hjust = 0, size = 2.7, colour = OI["vermillion"],
           label = sprintf("GLOBOCAN modelled cases for Eritrea, 2024: %d a year (borrowed from neighbouring countries)", glob_cases)) +
  geom_vline(xintercept = c(2020.5, 2023.5), linetype = 3, colour = "grey45") + yr_axis +
  scale_y_continuous(limits = c(0, 170), expand = expansion(c(0, .02))) +
  labs(x = "Year of diagnosis (2015: records lost)", y = "Confirmed cases per year", tag = "C") + theme_pub()
save_fig(p2a / p2c / p2b + plot_layout(heights = c(1.2, 0.9, 0.9)), "fig2_incidence_splines", 7.5, 8.6)

# ---- Figure 3: age-specific incidence by sex (B-spline in age) ----------------------------------------
ac <- read_csv("outputs/tables/v03_m1_age_curves.csv", show_col_types = FALSE) %>% mutate(type2 = recode(type2, "HL" = "Hodgkin lymphoma", "NHL/NOS" = "Non-Hodgkin or unspecified lymphoma"))
ao <- read_csv("outputs/tables/v03_m1_age_observed_2021_25.csv", show_col_types = FALSE) %>% mutate(type2 = recode(type2, "HL" = "Hodgkin lymphoma", "NHL/NOS" = "Non-Hodgkin or unspecified lymphoma"))
p3 <- ggplot(ac, aes(agem, med, colour = sex, fill = sex)) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .18, colour = NA) + geom_line(linewidth = .9) +
  geom_point(data = ao, aes(agem, rate), size = 1.2, alpha = .7, position = position_dodge(width = 1.5)) +
  facet_wrap(~ type2, scales = "free_y") + scale_colour_manual(values = SEX_COL, labels = SEX_LAB, name = NULL) +
  scale_fill_manual(values = SEX_COL, labels = SEX_LAB, name = NULL) + scale_x_continuous(breaks = seq(0, 85, 10)) +
  labs(x = "Age (years)", y = "Incidence per 100,000 per year\n(2021–25 recording)") + theme_pub()
save_fig(p3, "fig3_age_incidence_by_sex", 8, 3.8)

# ---- Figure 4: male and female body maps --------------------------------------------------------------
sx <- read_csv("outputs/tables/v03_m3_shares_by_sex.csv", show_col_types = FALSE)
lab_pos <- tribble(~region, ~lx, ~ly, ~hj,
  "Head & neck nodes", 2.35, 9.05, 0, "Axillary nodes", 2.35, 7.55, 0, "Inguinal nodes", 2.35, 4.75, 0,
  "Deep nodes (chest/abdomen)", -2.35, 8.45, 1, "Serous effusion", -2.35, 6.75, 1, "Extranodal: GI", -2.35, 5.25, 1,
  "Extranodal: other organs/skin", 2.35, 2.55, 0)
draw_body <- function(sex_sel) {
  s <- sx %>% filter(sex == sex_sel) %>% left_join(lab_pos, by = "region") %>% left_join(region_anchor, by = "region") %>%
    mutate(txt = paste0(gsub("\n", " ", region_short[region]), "\n", pc(med, lo, hi)))
  patches <- region_patches(sex_sel) %>% left_join(s %>% select(region, med), by = "region")
  other <- s %>% filter(region == "Extranodal: other organs/skin")
  N <- s$N[1]
  ggplot() +
    geom_polygon(data = body_hair(sex_sel), aes(x, y), fill = "grey55") +
    geom_polygon(data = body_outline(sex_sel), aes(x, y), fill = "grey95", colour = "grey35", linewidth = .4) +
    geom_path(data = body_details(sex_sel), aes(x, y, group = id), colour = "grey70", linewidth = .3) +
    geom_polygon(data = patches, aes(x, y, group = piece, fill = med), colour = "grey20", linewidth = .2) +
    geom_segment(data = s %>% filter(!is.na(ax), region != "Extranodal: other organs/skin"), aes(x = ax, y = ay, xend = lx - .08 * sign(lx), yend = ly), colour = "grey40", linewidth = .3) +
    geom_point(data = other, aes(x = lx + .12, y = ly + .35, fill = med), shape = 22, size = 5, colour = "grey20") +
    geom_text(data = s, aes(lx + ifelse(region == "Extranodal: other organs/skin", .35, 0), ly, label = txt, hjust = hj), size = 2.7, lineheight = .9, vjust = .7) +
    annotate("text", x = 0, y = 10.75, label = sprintf("%s (n = %d)", SEX_LAB[sex_sel], N), fontface = "bold", size = 3.6) +
    scale_fill_viridis_c(option = "rocket", direction = -1, begin = .08, end = .85, limits = c(0, .62), labels = percent,
                         name = "Estimated share of cases sampled in this region (median; 95% credible interval in labels)") +
    coord_equal(xlim = c(-5.9, 5.9), ylim = c(-0.1, 11), clip = "off") + theme_void(base_size = 10) +
    theme(legend.position = "bottom", legend.key.width = unit(1.8, "cm"), legend.title = element_text(size = 8), legend.title.position = "top")
}
p4 <- draw_body("Female") + draw_body("Male") + plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig(p4, "fig4_bodymap_women_men", 11, 6.4)

# Mini body icon with one region highlighted (for small multiples)
mini_body <- function(reg) {
  pt <- region_patches("Male") %>% mutate(on = region == reg)
  g <- ggplot() + geom_polygon(data = body_outline("Male"), aes(x, y), fill = "grey95", colour = "grey55", linewidth = .2) +
    geom_polygon(data = pt, aes(x, y, group = piece, fill = on), colour = NA) +
    scale_fill_manual(values = c(`FALSE` = "grey85", `TRUE` = OI[["vermillion"]]), guide = "none") +
    coord_equal(xlim = c(-2.2, 2.2), ylim = c(0, 10.2)) + theme_void()
  if (reg == "Extranodal: other organs/skin") g <- g + geom_polygon(data = body_outline("Male"), aes(x, y), fill = NA, colour = OI[["vermillion"]], linewidth = .5)
  g
}
small_multiples <- function(df, xvar, xlab, xbreaks, colour_by = NULL, obs = NULL) {
  regs <- names(region_short)
  plots <- map(regs, function(r) {
    dd <- df %>% filter(region == r)
    g <- ggplot(dd, aes(.data[[xvar]], med))
    if (is.null(colour_by)) g <- g + geom_ribbon(aes(ymin = lo, ymax = hi), fill = OI["blue"], alpha = .2) + geom_line(colour = OI["blue"], linewidth = .8)
    else g <- g + geom_ribbon(aes(ymin = lo, ymax = hi, fill = .data[[colour_by]]), alpha = .15) + geom_line(aes(colour = .data[[colour_by]]), linewidth = .8) +
      scale_colour_manual(values = SEX_COL, labels = SEX_LAB, name = NULL) + scale_fill_manual(values = SEX_COL, labels = SEX_LAB, name = NULL)
    if (!is.null(obs)) g <- g + geom_point(data = obs %>% filter(region == r), aes(mid, obs, size = N), colour = "grey15", alpha = .75) +
      scale_size_area(max_size = 3, name = "Observed share, 4-year blocks (point area = cases)", breaks = c(50, 100))
    g <- g + scale_y_continuous(labels = percent, limits = c(0, NA), expand = expansion(c(0, .45))) +
      scale_x_continuous(breaks = xbreaks) + labs(x = xlab, y = NULL, subtitle = gsub("\n", " ", region_short[r])) +
      theme_pub() + theme(plot.subtitle = element_text(face = "bold", size = 9), axis.text = element_text(size = 7.5))
    g + inset_element(mini_body(r), left = .84, bottom = .66, right = 1.0, top = 1.04, align_to = "panel")
  })
  wrap_plots(plots, ncol = 4) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
}
# ---- Figure 5: shares by calendar year ----------------------------------------------------------------
yt <- read_csv("outputs/tables/v03_m3_shares_by_year.csv", show_col_types = FALSE)
oy <- read_csv("outputs/tables/v03_m3_observed_by_4yr.csv", show_col_types = FALSE)
p5 <- small_multiples(yt, "year", "Year of diagnosis", c(2010, 2015, 2020, 2025), obs = oy)
save_fig(p5, "fig5_bodymap_over_time", 11, 5.6)
# ---- Figure 6: shares by age, women vs men ---------------------------------------------------------------
ag <- read_csv("outputs/tables/v03_m3_shares_by_age_sex.csv", show_col_types = FALSE)
p6 <- small_multiples(ag, "age", "Age (years)", seq(0, 80, 20), colour_by = "sex")
save_fig(p6, "fig6_bodymap_by_age_sex", 11, 5.6)

# ---- Figure 7: extent and diagnostic precision by era, as percentages ---------------------------------
ep <- read_csv("outputs/tables/v03_era_percentages.csv", show_col_types = FALSE) %>%
  mutate(label = factor(label, levels = rev(unique(label))), group = factor(group, levels = unique(group)),
         era = factor(era, levels = c("2010-20", "2021-23", "2024-25")), era_d = factor(era, levels = c("2024-25", "2021-23", "2010-20")))
ERA_COL <- c("2010-20" = "grey35", "2021-23" = OI[["blue"]], "2024-25" = OI[["orange"]])
p7 <- ggplot(ep, aes(y = label, colour = era)) +
  geom_pointrange(aes(x = med, xmin = lo, xmax = hi, group = era_d), position = position_dodge(width = .6), size = .3, linewidth = .6) +
  geom_point(aes(x = obs_pct, group = era_d), shape = 4, size = 1.6, position = position_dodge(width = .6), show.legend = FALSE) +
  ggforce::facet_col(~ group, scales = "free_y", space = "free") +
  scale_colour_manual(values = ERA_COL, name = "Recording era") + scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 20), labels = function(x) paste0(x, "%")) +
  labs(x = "% of cases (95% credible interval)", y = NULL) +
  theme_pub() + theme(strip.text = element_text(hjust = 0, face = "bold"))
save_fig(p7, "fig7_era_percentages", 7.5, 6)
cat("Figures written:", list.files(fig_dir), "\n")
