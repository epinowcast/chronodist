# epidisttree hex logo, in the style of the epidist logo.
# A line list (top) with a wrong date, a missing date and an event not yet
# seen by the observation time, and the delay distributions it gives (bottom).
library(ggplot2)
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else file.path("man", "figures", "logo.png")

hex <- data.frame(
  x = 1 + sin(seq(0, 2 * pi, length.out = 7)),
  y = 1 + cos(seq(0, 2 * pi, length.out = 7))
)
blue <- "#5DA5DA"
light <- "#BFDDF0"
dark <- "#4D4D4D"
err <- "#E07B5F"
grey <- "#8C8C8C"

# Line list: onset -> hospitalisation -> outcome, one row per person.
ll <- data.frame(
  onset = c(0.40, 0.48, 0.36, 0.52),
  hosp = c(0.68, 0.80, 0.70, 0.86),
  out = c(1.02, 1.16, 1.10, 1.48)
)
yrow <- c(1.33, 1.21, 1.09, 0.97)
now <- 1.30
seg <- rbind(
  data.frame(x = ll$onset, xend = ll$hosp, y = yrow, ok = TRUE),
  data.frame(x = ll$hosp, xend = ll$out, y = yrow, ok = TRUE)
)
# Row 4's outcome is after the observation time: not yet seen.
seg$ok[8] <- FALSE
seg$xend[8] <- ll$out[4]
pts <- data.frame(
  x = c(ll$onset, ll$hosp, ll$out),
  y = rep(yrow, 3),
  type = "seen",
  stringsAsFactors = FALSE
)
pts$type[pts$x == ll$hosp[3] & pts$y == yrow[3]] <- "missing"
pts$type[pts$x == ll$out[4] & pts$y == yrow[4]] <- "future"
# Row 2's onset was recorded far too late, then corrected back.
wrong <- data.frame(x = 0.93, y = yrow[2], xend = ll$onset[2] - 0.02)

# Delay distributions, as in epidist.
dx <- seq(0.36, 1.64, length.out = 200)
base <- 0.46
d1 <- base + 0.13 * dlnorm(dx - 0.25, log(0.30), 0.45)
d2 <- base + 0.13 * dlnorm(dx - 0.25, log(0.65), 0.40)
bars <- data.frame(x = seq(0.40, 1.60, by = 0.08))
set.seed(4)
bars$h <- pmax(
  0.01,
  0.13 * dlnorm(bars$x - 0.25, log(0.30), 0.45) *
    exp(rnorm(nrow(bars), 0, 0.15))
)

p <- ggplot() +
  geom_polygon(data = hex, aes(x, y), fill = "white") +
  geom_rect(
    data = bars,
    aes(xmin = x - 0.032, xmax = x + 0.032, ymin = base, ymax = base + h),
    fill = light
  ) +
  geom_line(aes(dx, d1), colour = blue, linewidth = 1.3) +
  geom_line(aes(dx, d2), colour = dark, linewidth = 1.3, alpha = 0.6) +
  annotate(
    "segment",
    x = now, xend = now, y = 0.92, yend = 1.39,
    colour = dark, linewidth = 1.1, linetype = "22"
  ) +
  geom_segment(
    data = seg[seg$ok, ], aes(x = x, xend = xend, y = y, yend = y),
    colour = blue, linewidth = 1.6, lineend = "round"
  ) +
  geom_segment(
    data = seg[!seg$ok, ], aes(x = x, xend = xend, y = y, yend = y),
    colour = grey, linewidth = 1.4, linetype = "22"
  ) +
  geom_curve(
    data = wrong, aes(x = x, y = y + 0.04, xend = xend, yend = y + 0.04),
    curvature = 0.4, colour = err, linewidth = 1.2,
    arrow = grid::arrow(length = grid::unit(0.035, "npc"), type = "closed")
  ) +
  geom_point(
    data = pts[pts$type == "seen", ], aes(x, y), shape = 21, size = 4,
    fill = "white", colour = blue, stroke = 1.6
  ) +
  geom_point(
    data = pts[pts$type != "seen", ], aes(x, y), shape = 21, size = 5,
    fill = "white", colour = grey, stroke = 1.5
  ) +
  geom_point(
    data = pts[pts$type != "seen", ], aes(x, y), shape = 63, size = 4.2,
    colour = grey
  ) +
  geom_point(
    data = wrong, aes(x, y), shape = 4, size = 4.4,
    colour = err, stroke = 2.2
  ) +
  annotate(
    "text",
    x = 1, y = 1.56, label = "epidisttree",
    colour = dark, size = 12, family = "sans"
  ) +
  geom_polygon(
    data = hex, aes(x, y), fill = NA, colour = dark, linewidth = 2.6
  ) +
  coord_fixed(xlim = c(0.1, 1.9), ylim = c(-0.04, 2.04), expand = FALSE) +
  theme_void() +
  theme(
    plot.background = element_rect(fill = "transparent", colour = NA),
    plot.margin = margin(0, 0, 0, 0)
  )

ggsave(out, p, width = 4.33, height = 5.02, dpi = 300, bg = "transparent")
