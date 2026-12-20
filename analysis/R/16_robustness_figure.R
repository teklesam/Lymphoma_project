# 16_robustness_figure.R: one forest plot of every headline result under every alternative analysis -----
# Reads the tables written by 15_robustness.R (and the wide-prior results from 12_prior_calibration.R).
suppressMessages({ library(dplyr); library(readr); library(tidyr); library(ggplot2); library(patchwork); library(stringr) })
OUT <- "outputs/figures/manuscript"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
theme_pub <- function() theme_minimal(base_size = 9.5) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), plot.title.position = "plot",
        strip.text = element_text(face = "bold", hjust = 0), legend.position = "none", axis.title.y = element_blank())

inc <- read_csv("outputs/tables/robustness_incidence.csv", show_col_types = FALSE)
wide <- read_csv("outputs/tables/v03_m1_key_quantities.csv", show_col_types = FALSE) %>%
  mutate(quantity = recode(quantity, "Recording step 2021-23 vs pre-2021 (RR)" = "Step 2021-23 (RR)", "Recording step 2024-25 vs pre-2021 (RR)" = "Step 2024-25 (RR)",
                           "Underlying AAPC 2010-2025 (%/yr)" = "Underlying AAPC 2010 to end (%/yr)", "Male:female rate ratio, NHL/NOS" = "Male:female RR, NHL")) %>%
  filter(quantity %in% unique(inc$quantity)) %>% transmute(analysis = "Wide (v0.3) priors", quantity, med, lo, hi, id = "W")
bm <- read_csv("outputs/tables/robustness_bodymap.csv", show_col_types = FALSE)
bmw <- read_csv("outputs/diagnostics/v04_m3_prior_comparison.csv", show_col_types = FALSE)

order_ids <- c("I0", "W", "I1", "I2", "I11", "I3", "I4", "I5", "I6", "I7", "I8", "I9")
inc2 <- bind_rows(inc, wide) %>% mutate(main = id == "I0")
lab_lvls <- inc2 %>% distinct(id, analysis) %>% mutate(id = factor(id, levels = order_ids)) %>% arrange(id) %>% pull(analysis) %>% unique()
inc2 <- inc2 %>% mutate(analysis = factor(analysis, levels = rev(lab_lvls)))

panel <- function(dat, q, xlab, null, logx = FALSE, tag, title = q) {
  dd <- dat %>% filter(quantity == q); ref <- dd %>% filter(main)
  g <- ggplot(dd, aes(med, analysis)) +
    annotate("rect", xmin = ref$lo, xmax = ref$hi, ymin = -Inf, ymax = Inf, fill = "#0072B2", alpha = .08) +
    { if (!is.na(null)) geom_vline(xintercept = null, colour = "grey45", linetype = "dashed") } +
    geom_errorbar(aes(xmin = lo, xmax = hi, colour = main), width = 0, linewidth = .6, orientation = "y") +
    geom_point(aes(colour = main, shape = main), size = 2) +
    scale_colour_manual(values = c(`TRUE` = "#0072B2", `FALSE` = "grey20")) + scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16)) +
    scale_y_discrete(drop = FALSE) + labs(x = xlab, subtitle = title, tag = tag) + theme_pub()
  if (logx) g <- g + scale_x_log10(breaks = c(.5, 1, 1.5, 2, 2.5, 3, 5, 8)) else g
  g }
pA <- panel(inc2, "Step 2021-23 (RR)", "Rate ratio vs 2010-2020 (log scale)", 1, TRUE, "A", "Recording step, 2021-2023")
pB <- panel(inc2, "Underlying AAPC 2010 to end (%/yr)", "% change a year", 0, FALSE, "B", "Underlying trend (AAPC)") + theme(axis.text.y = element_blank())
pC <- panel(inc2, "Male:female RR, NHL", "Rate ratio (log scale)", NA, TRUE, "C", "Male:female rate ratio, NHL") + theme(axis.text.y = element_blank())

bm2 <- bind_rows(bm %>% select(analysis, id, quantity, med, lo, hi),
                 bmw %>% filter(str_detect(region, "Deep"), str_detect(prior, "v0.3")) %>%
                   transmute(analysis = "Wide (v0.3) priors", id = "W", quantity = "Deep-node share change 2010 to 2025 (pts)", med = 100 * med, lo = 100 * lo, hi = 100 * hi)) %>%
  mutate(quantity = if_else(str_detect(quantity, "^Deep-node"), "Deep-node share, change from first year to 2025 (points)", quantity), main = id == "B0",
         analysis = factor(analysis, levels = rev(c("Main analysis", "Wide (v0.3) priors", "Biopsy-confirmed cases only", "Possible duplicates removed", "2014-2025 only"))))
pD <- panel(bm2, "Head & neck share (%)", "% of cases", NA, FALSE, "D", "Body map: head and neck share")
pE <- panel(bm2, "Deep-node share, change from first year to 2025 (points)", "Percentage points", 0, FALSE, "E", "Body map: change in deep-node share to 2025")
fig <- (pA | pB | pC) / (pD | pE) + plot_layout(heights = c(12, 5))
ggsave(file.path(OUT, "fig_robustness.png"), fig, width = 10, height = 6.2, dpi = 300, bg = "white")
ggsave(file.path(OUT, "fig_robustness.pdf"), fig, width = 10, height = 6.2)
cat("written\n")
