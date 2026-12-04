# chronodist hex logo, in the style of the epidist logo.
library(ggplot2)
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else file.path("man", "figures", "logo.png")

# Pointy-top hexagon centred on (1, 1).
hex <- data.frame(
  x = 1 + sin(seq(0, 2 * pi, length.out = 7)),
  y = 1 + cos(seq(0, 2 * pi, length.out = 7))
)

blue <- "#5DA5DA"
light <- "#BFDDF0"
dark <- "#4D4D4D"
err <- "#E07B5F"

# Line list: each row is one individual with onset -> hosp -> outcome.
ll <- data.frame(
  row = 1:4,
  onset = c(0.42, 0.34, 0.48, 0.38),
  hosp = c(0.70, 0.62, 0.82, 0.66),
  out = c(1.10, 0.98, 1.22, 1.02)
)
yrow <- 0.56 + (ll$row - 1) * 0.135
seg <- rbind(
  data.frame(x = ll$onset, xend = ll$hosp, y = yrow),
  data.frame(x = ll$hosp, xend = ll$out, y = yrow)
)
pts <- rbind(
  data.frame(x = ll$onset, y = yrow),
  data.frame(x = ll$hosp, y = yrow),
  data.frame(x = ll$out, y = yrow)
)
# One recorded date is wrong: recorded far away, corrected back.
wrong <- data.frame(x = 1.6, y = yrow[4], xend = ll$out[4] + 0.05)

# Delay density in the background, as in epidist.
base <- 0.4
dx <- seq(0.31, 1.69, length.out = 200)
dy <- base + 0.75 * dlnorm(dx - 0.15, log(0.45), 0.55) / 2.1
bars <- data.frame(x = seq(0.36, 1.64, by = 0.08))
set.seed(4)
bars$h <- pmax(
  0.02,
  0.75 * dlnorm(bars$x - 0.15, log(0.45), 0.55) / 2.1 *
    exp(rnorm(nrow(bars), 0, 0.18))
)

p <- ggplot() +
  geom_polygon(data = hex, aes(x, y), fill = "white") +
  geom_rect(
    data = bars,
    aes(xmin = x - 0.032, xmax = x + 0.032, ymin = base, ymax = base + h),
    fill = light, alpha = 0.7
  ) +
  geom_line(
    data = data.frame(x = dx, y = dy), aes(x, y),
    colour = dark, linewidth = 1, alpha = 0.55
  ) +
  geom_segment(
    data = seg, aes(x = x, xend = xend, y = y, yend = y),
    colour = blue, linewidth = 1.6, lineend = "round"
  ) +
  geom_curve(
    data = wrong, aes(x = x - 0.02, y = y + 0.03, xend = xend, yend = y + 0.04),
    curvature = 0.35, colour = err, linewidth = 0.9,
    arrow = grid::arrow(length = grid::unit(0.03, "npc"), type = "closed")
  ) +
  geom_point(
    data = pts, aes(x, y), shape = 21, size = 4.2,
    fill = "white", colour = blue, stroke = 1.6
  ) +
  geom_point(
    data = wrong, aes(x, y), shape = 4, size = 3.6,
    colour = err, stroke = 1.8
  ) +
  annotate(
    "text",
    x = 1, y = 1.3, label = "chronodist",
    colour = dark, size = 15, family = "sans"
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
