# 02_multivariate.R
# PERMANOVA of species differences controlling for DBH and basal area, and
# NMDS ordination of the traits after adjusting each to mean DBH and basal area.
# Inputs:  data/traits_clean.csv
# Outputs: figures/nmds_manuscript_panels.png

source("config.R")
dir.create(FIGURES, showWarnings = FALSE)
for (f in list.files("R", full.names = TRUE)) source(f, encoding = "UTF-8")

library(tidyverse)
library(vegan)
library(ggrepel)

traits_clean <- read_csv(file.path(PROCESSED_DATA, "traits_clean.csv"),
                         show_col_types = FALSE) |>
  mutate(species = factor(species, levels = SPECIES_LEVELS))

trait_mat <- traits_clean |> select(-ID, -species, -site, -dbh, -ba)

# -- PERMANOVA: species differences controlling for BA and DBH ----------------

trait_scaled <- scale(trait_mat)
dist_mat     <- vegdist(trait_scaled, method = "euclidian")

set.seed(SEED)
perm_result <- adonis2(
  dist_mat ~ ba + dbh + species,
  data         = traits_clean,
  by           = "margin",
  permutations = 999
)

print(perm_result)

# -- Size-adjust traits, then scale and build the distance matrix -------------

trait_raw <- trait_mat

# Per trait: lm(trait ~ dbh + ba + species); prediction at mean DBH and BA
# (species kept) + residual = size-adjusted value for each tree.
at_mean_size <- mutate(traits_clean, dbh = mean(dbh), ba = mean(ba))
trait_mat <- as_tibble(map(trait_raw, \(y) {
  m <- lm(y ~ dbh + ba + species, data = mutate(traits_clean, y = y))
  as.numeric(predict(m, newdata = at_mean_size)) + resid(m)
}))

trait_scaled <- scale(trait_mat)
dist_mat     <- vegdist(trait_scaled, method = "euclidian")

# -- NMDS: 2-axis ordination --------------------------------------------------

set.seed(SEED)
nmds <- metaMDS(dist_mat, k = 2, trymax = 200, trace = FALSE)
message(sprintf("NMDS stress (k=2): %.4f", nmds$stress))

nmds_scores <- as_tibble(scores(nmds, display = "sites")) |>
  bind_cols(traits_clean |> select(ID, species, site))

# -- Ordination figure --

nmds_scores <- nmds_scores |>
  mutate(
    species       = factor(species, levels = SPECIES_LEVELS),
    color         = SPECIES_COLORS[as.character(species)],
    species_label = SPECIES_LABELS[as.character(species)]
  )

stress_label <- sprintf("Stress = %.3f", nmds$stress)

# -- Trait vectors (envfit) ----------------------------------------------------
# Fit each trait as a vector onto the 2-axis ordination (direction +
# strength of correlation, tested by permutation), then keep only traits
# significantly correlated with the ordination for plotting as arrows.

set.seed(SEED)
ef <- envfit(nmds, trait_scaled, permutations = 999, na.rm = TRUE, choices = 1:2)

vec_df <- tibble(
  trait = rownames(ef$vectors$arrows),
  NMDS1 = ef$vectors$arrows[, "NMDS1"],
  NMDS2 = ef$vectors$arrows[, "NMDS2"],
  r     = ef$vectors$r,
  p     = ef$vectors$pvals
) |>
  # Filter vectors on correlation strength (r)
  filter(p < 0.05, r > 0.7) |>
  mutate(
    label = gsub("</?sub>", "", TRAIT_LABELS[trait]),
    # Local abbreviations for this vector plot only -- doesn't touch the
    # shared TRAIT_LABELS used in tables/other figures.
    label = gsub("Crown Volume", "Crown Vol.", label, fixed = TRUE),
    label = gsub("Crown Area Moment", "Crown Area Mom.", label, fixed = TRUE),
    label = gsub("(convex)", "(cvx)", label, fixed = TRUE),
    label = gsub("(voxel)", "(vxl)", label, fixed = TRUE)
  )

# Scale unit direction cosines by sqrt(r) (correlation strength), then by a
# panel-specific multiplier so the longest arrow spans a fixed fraction of
# the point cloud's range -- vegan's ordiArrowMul() does the same thing for
# base-R ordination plots, reimplemented here since these are ggplot panels.
# Anchored in a plot corner (inset, not the data origin) and kept small, like
# a compass-rose key, rather than radiating arrows through the point cloud.
scale_arrows <- function(vec, xcol, ycol, points, corner = "bottomright",
                          inset = 0.18, inset_x = inset, inset_y = inset, fill = 0.4) {
  xr <- range(points[[xcol]], na.rm = TRUE)
  yr <- range(points[[ycol]], na.rm = TRUE)
  x0 <- if (grepl("right", corner)) xr[2] - inset_x * diff(xr) else xr[1] + inset_x * diff(xr)
  y0 <- if (grepl("top",   corner)) yr[2] - inset_y * diff(yr) else yr[1] + inset_y * diff(yr)

  xy   <- as.matrix(vec[, c(xcol, ycol)]) * sqrt(vec$r)
  mult <- fill * min(diff(xr), diff(yr)) / 2 / max(sqrt(rowSums(xy^2)))

  vec |>
    mutate(x0 = x0, y0 = y0, x = x0 + xy[, 1] * mult, y = y0 + xy[, 2] * mult) |>
    # Labels for rightward-pointing arrows start at the tip and extend right
    # (hjust=0); leftward-pointing arrows end at the tip and extend left
    # (hjust=1), so text doesn't run back over its own arrow.
    mutate(hjust = if_else(x > x0, 0, 1))
}

vec_12 <- scale_arrows(vec_df, "NMDS1", "NMDS2", nmds_scores, corner = "topright", inset_x = 0.12, fill = 0.6, inset_y = 0.12)

# =============================================================================
# Manuscript figure — one 2-D ordination panel (ggplot2)
# =============================================================================

theme_nmds <- theme_bw(base_size = 10) +
  theme(
    panel.grid        = element_blank(),
    legend.position   = "none",
    axis.title        = element_text(size = 12),
    plot.tag          = element_text(face = "bold")
  )

make_panel <- function(data, xvar, yvar, xlab, ylab, tag, vectors = NULL, show_legend = FALSE) {
  p <- ggplot(data, aes(x = .data[[xvar]], y = .data[[yvar]],
                        colour = species)) +
    geom_point(size = 1.2, alpha = 0.60) +
    stat_ellipse(aes(group = species), type = "t", level = 0.95,
                 linewidth = 1.0, linetype = "solid", colour = "grey15",
                 show.legend = FALSE) +
    stat_ellipse(aes(group = species), type = "t", level = 0.95,
                 linewidth = 0.5, linetype = "dashed")
  if (!is.null(vectors)) {
    p <- p +
      geom_segment(data = vectors, aes(x = x0, y = y0, xend = x, yend = y),
                   inherit.aes = FALSE, colour = "grey20", linewidth = 0.5,
                   arrow = arrow(length = unit(0.1, "cm"), type = "closed")) +
      geom_text_repel(data = vectors, aes(x = x, y = y, label = label, hjust = hjust),
                       inherit.aes = FALSE, size = 3.5, colour = "grey20",
                       segment.size = 0.1, max.overlaps = 30, direction = "y")
  }
  p <- p +
    scale_colour_manual(
      values = SPECIES_COLORS,
      labels = SPECIES_LABELS,
      name   = NULL
    ) +
    labs(x = xlab, y = ylab, tag = tag) +
    coord_equal() +
    theme_nmds
  if (show_legend) p <- p + theme(legend.position = "right")
  p
}

panels_fig <- make_panel(nmds_scores, "NMDS1", "NMDS2", "NMDS 1", "NMDS 2",
                         tag = NULL, vectors = vec_12, show_legend = TRUE) +
  theme(legend.position = "bottom")
panels_fig

ggsave(file.path(FIGURES, "nmds_manuscript_panels.png"), panels_fig,
       width = 7, height = 6.5, units = "in", dpi = 600)
message("Saved figures/nmds_manuscript_panels.png")
