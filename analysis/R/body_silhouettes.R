# body_silhouettes.R: anatomical front-view male and female outlines for the body-map figures.
# Drawn from right-half control points (y = 0 feet to 10 crown), joined by an interpolating
# X-spline, then mirrored. Lymph-node regions are drawn as anatomical patches (both sides of
# the body: a share describes the region, not one side). The viewer's left is the patient's right.
suppressMessages({ library(dplyr); library(tibble); library(purrr) })

.smooth_path <- function(x, y, shape = -0.6, open = TRUE) {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  plot.new(); plot.window(range(-5, 5), range(-1, 11))
  s <- graphics::xspline(x, y, shape = shape, open = open, draw = FALSE, repEnds = TRUE)
  tibble(x = s$x, y = s$y)
}

# Right half of the body (patient's left), crown to crotch. Points repeated = sharper corner.
.half <- list(
  Male = tribble(~x, ~y,
    0, 10, .40, 9.92, .56, 9.6, .56, 9.2, .47, 8.85, .33, 8.62, .30, 8.40,         # head, jaw, neck
    .55, 8.28, 1.05, 8.17, 1.36, 8.02, 1.50, 7.70,                                  # trapezius, deltoid
    1.58, 7.10, 1.66, 6.35, 1.78, 5.60, 1.90, 4.95, 2.02, 4.55, 2.05, 4.20,         # outer arm, wrist
    1.98, 3.95, 1.86, 4.00, 1.80, 4.35, 1.66, 4.95, 1.50, 5.65, 1.36, 6.40, 1.25, 7.05, # hand, inner arm
    1.12, 7.25, 1.08, 6.80, 0.98, 6.20, 0.90, 5.75, 0.95, 5.20, 1.00, 4.75,         # chest wall, waist, hip
    0.98, 4.20, 0.86, 3.40, 0.70, 2.65, 0.72, 2.05, 0.62, 1.20, 0.45, 0.45,         # thigh, knee, calf, ankle
    0.62, 0.10, 0.55, 0.00, 0.18, 0.00, 0.16, 0.30,                                 # foot
    0.20, 0.80, 0.24, 1.70, 0.18, 2.60, 0.16, 3.40, 0.08, 4.15, 0, 4.42),           # inner leg to crotch
  Female = tribble(~x, ~y,
    0, 10, .38, 9.92, .52, 9.6, .52, 9.22, .44, 8.88, .30, 8.66, .26, 8.42,
    .50, 8.30, .92, 8.18, 1.18, 8.02, 1.30, 7.72,
    1.36, 7.15, 1.44, 6.40, 1.58, 5.65, 1.72, 5.00, 1.84, 4.62, 1.88, 4.25,
    1.81, 4.00, 1.70, 4.05, 1.64, 4.40, 1.50, 5.00, 1.34, 5.70, 1.20, 6.45, 1.10, 7.05,
    0.98, 7.22, 1.00, 6.85, 0.92, 6.35, 0.74, 5.85, 0.82, 5.35, 1.04, 4.80,
    1.08, 4.25, 0.92, 3.40, 0.68, 2.65, 0.70, 2.05, 0.58, 1.20, 0.40, 0.45,
    0.56, 0.10, 0.50, 0.00, 0.16, 0.00, 0.14, 0.30,
    0.18, 0.80, 0.22, 1.70, 0.16, 2.60, 0.14, 3.40, 0.07, 4.10, 0, 4.38))

body_outline <- function(sex = c("Male", "Female")) {
  sex <- match.arg(sex); h <- .half[[sex]]
  full <- bind_rows(h, h %>% slice(-c(1, n())) %>% arrange(desc(row_number())) %>% mutate(x = -x))
  .smooth_path(full$x, full$y, open = FALSE) %>% mutate(sex = sex)
}

# Interior anatomy lines (faint): clavicles, costal margin, navel; female: breast curves; both: hair line.
body_details <- function(sex = c("Male", "Female")) {
  sex <- match.arg(sex)
  arc <- function(cx, cy, r, a0, a1, id, n = 30) { a <- seq(a0, a1, length.out = n)
    tibble(x = cx + r * cos(a), y = cy + r * sin(a), id = id) }
  cl <- bind_rows(.smooth_path(c(.12, .5, .95), c(8.05, 8.13, 8.07)) %>% mutate(id = "clav_r"),
                  .smooth_path(-c(.12, .5, .95), c(8.05, 8.13, 8.07)) %>% mutate(id = "clav_l"))
  navel <- arc(0, 5.55, .04, 0, 2 * pi, "navel", 12)
  out <- bind_rows(cl, navel)
  if (sex == "Female") out <- bind_rows(out, arc(.42, 7.05, .32, pi * 1.05, pi * 1.95, "br_r"), arc(-.42, 7.05, .32, pi * 1.05, pi * 1.95, "br_l"))
  else out <- bind_rows(out, .smooth_path(c(.08, .45, .85), c(7.0, 6.9, 7.1)) %>% mutate(id = "pec_r"),
                        .smooth_path(-c(.08, .45, .85), c(7.0, 6.9, 7.1)) %>% mutate(id = "pec_l"))
  out %>% mutate(sex = sex)
}

# Hair (filled, drawn behind the head outline) so the two figures read at a glance.
body_hair <- function(sex = c("Male", "Female")) {
  sex <- match.arg(sex)
  pts <- if (sex == "Male") tribble(~x, ~y, 0, 10.14, .42, 10.06, .60, 9.75, .58, 9.45, .52, 9.70, .30, 9.86, 0, 9.90)
         else tribble(~x, ~y, 0, 10.10, .50, 10.0, .68, 9.55, .70, 8.85, .62, 8.35, .48, 8.45, .52, 9.05, .50, 9.55, .30, 9.78, 0, 9.82)
  full <- bind_rows(pts, pts %>% slice(-c(1, n())) %>% arrange(desc(row_number())) %>% mutate(x = -x))
  .smooth_path(full$x, full$y, open = FALSE) %>% mutate(sex = sex)
}

# Region patches: ellipses (or chains of ellipses) at anatomical positions, both sides where paired.
.ell <- function(cx, cy, a, b, rot = 0, n = 50) { t <- seq(0, 2 * pi, length.out = n)
  tibble(x = cx + a * cos(t) * cos(rot) - b * sin(t) * sin(rot), y = cy + a * cos(t) * sin(rot) + b * sin(t) * cos(rot)) }
region_patches <- function(sex = c("Male", "Female")) {
  sex <- match.arg(sex); s <- if (sex == "Male") 1 else .9   # narrower shoulder girdle in the female outline
  pair <- function(region, cx, cy, a, b, rot = 0) bind_rows(
    .ell(cx, cy, a, b, rot) %>% mutate(region = region, piece = paste(region, "R")),
    .ell(-cx, cy, a, b, -rot) %>% mutate(region = region, piece = paste(region, "L")))
  one <- function(region, cx, cy, a, b, rot = 0, tag = "") .ell(cx, cy, a, b, rot) %>% mutate(region = region, piece = paste(region, tag))
  bind_rows(
    pair("Head & neck nodes", .36, 8.62, .10, .30, .25),                   # cervical / submandibular chain
    pair("Head & neck nodes", .62 * s, 8.20, .14, .07, 0) %>% mutate(piece = paste(piece, "sc")),   # supraclavicular
    pair("Axillary nodes", 1.06 * s, 7.22, .12, .17, -.25),
    pair("Inguinal nodes", .52, 4.55, .22, .08, -.5),
    one("Deep nodes (chest/abdomen)", 0, 7.35, .17, .48, 0, "mediastinal"),
    one("Deep nodes (chest/abdomen)", 0, 6.30, .09, .32, 0, "para-aortic"),
    one("Extranodal: GI", 0, 5.20, .50, .33, 0, "bowel"),
    pair("Serous effusion", .80, 6.55, .11, .26, .15)) %>% mutate(sex = sex)
}
# Anchor (label-line start) for each region, on the patient's left side (viewer's right) unless stated
region_anchor <- tribble(~region, ~ax, ~ay, ~side,
  "Head & neck nodes", .42, 8.70, 1, "Axillary nodes", 1.12, 7.22, 1, "Serous effusion", -.82, 6.55, -1,
  "Deep nodes (chest/abdomen)", -.10, 7.55, -1, "Extranodal: GI", -.40, 5.15, -1, "Inguinal nodes", .62, 4.50, 1,
  "Extranodal: other organs/skin", 1.85, 4.10, 1)
region_short <- c("Head & neck nodes" = "Head & neck nodes", "Axillary nodes" = "Armpit (axillary) nodes",
                  "Inguinal nodes" = "Groin (inguinal) nodes", "Deep nodes (chest/abdomen)" = "Deep nodes\n(chest, abdomen)",
                  "Extranodal: GI" = "Gut (GI tract)", "Extranodal: other organs/skin" = "Other organs,\nskin, soft tissue",
                  "Serous effusion" = "Pleural / peritoneal\nfluid")
