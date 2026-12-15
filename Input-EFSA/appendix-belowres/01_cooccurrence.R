# Task 2 (CT/PLANTS/2025/36): species co-occurrence affinity per BE2TH biome and
# habitat-constrained (non-random) communities.
#
# Input: Input-EFSA/data/BE2TH_ecogroups.txt, expert fuzzy membership of each species to 10
# ecological groups of arable land and field margins (draft, to be checked; no plot data).
# Affinity of two species = Pearson correlation of their membership profiles (10 groups):
#   +1 same groups, ~0 unrelated, < 0 different habitats.
# Communities: a field-margin type (template of groups) is drawn in the biome, then 20
# species are drawn with probability cos(profile, template)^K.
#
#   Rscript Input-EFSA/appendix-belowres/01_cooccurrence.R
# Outputs: Output-EFSA/appendix-belowres/0_figures/cooccurrence/ (figures, matrices, templates,
#          example communities)

library(data.table)
library(ggplot2)

BIOMES <- c("STE_I1", "BLS_I1", "ALP_I1", "ATL_I1", "BOR_I1", "CON_I1", "PAN_I1", "MED_I1", "MAC_I1")
source("Input-EFSA/lib/habitat_communities.R")
GROUPS <- HAB_GROUPS; TEMPLATES <- HAB_TEMPLATES; K <- HAB_K; MIN_CORE <- HAB_MIN_CORE
N_SPECIES <- 20
N_DRAW <- 200      # communities per biome and method for the check figure

fig_dir <- "Output-EFSA/appendix-belowres/0_figures/cooccurrence"; out_dir <- fig_dir
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ---- memberships ----
M <- read_memberships()
pool <- fread("Input-EFSA/data/BE2TH_cleaned.csv")
stopifnot(setequal(pool$Species, rownames(M)))
crop <- attr(M, "crop")[pool$Species]
M <- M[pool$Species, ]; attr(M, "crop") <- crop
main_group <- ifelse(crop, "CROP", GROUPS[max.col(M, ties.method = "first")])
fwrite(data.table(Species = rownames(M), main = main_group, M), file.path(out_dir, "memberships.csv"))

# species x species affinity, wild species only (crops have no ecological group, see habitat_communities.R)
wild <- rownames(M)[!crop]
R_all <- cor(t(M[wild, ]))

# ---- per-biome matrices ----
order_species <- function(sp) {
  # by main group, then hierarchical clustering inside the biome
  hc <- hclust(as.dist(1 - R_all[sp, sp]), "average")
  o <- sp[hc$order]
  o[order(match(main_group[match(o, rownames(M))], GROUPS), seq_along(o))]
}
heat <- list()
for (b in BIOMES) {
  sp <- intersect(pool$Species[pool[[b]] == 1], wild)
  sp <- order_species(sp)
  Rb <- R_all[sp, sp]
  fwrite(data.table(Species = sp, Rb), file.path(out_dir, sprintf("cor_%s.csv", b)))
  heat[[b]] <- data.table(biome = b, x = factor(rep(sp, length(sp)), sp),
                          y = factor(rep(sp, each = length(sp)), rev(sp)), r = as.vector(Rb),
                          xi = rep(seq_along(sp), length(sp)), yi = rep(rev(seq_along(sp)), each = length(sp)))
}

# ---- templates usable per biome ----
weights <- function(sp, t) hab_weights(M, sp, t)
usable <- rbindlist(lapply(BIOMES, function(b) {
  sp <- pool$Species[pool[[b]] == 1]
  rbindlist(lapply(names(TEMPLATES), function(tn) {
    w <- weights(sp, TEMPLATES[[tn]])
    data.table(biome = b, template = tn, n_core = sum(w >= 0.6^K + HAB_EPS))
  }))
}))
usable[, used := n_core >= MIN_CORE]
fwrite(usable, file.path(out_dir, "templates_by_biome.csv"))

draw_community <- function(b, method) {
  sp <- pool$Species[pool[[b]] == 1]
  if (method == "random (§4.4)") return(list(sp = sample(sp, N_SPECIES), template = NA))
  d <- draw_habitat_community(M, sp, N_SPECIES)
  list(sp = sp[d$index], template = d$template)
}
mean_r <- function(sp) { sp <- intersect(sp, wild); r <- R_all[sp, sp]; mean(r[upper.tri(r)]) }

set.seed(20261214)
check <- rbindlist(lapply(BIOMES, function(b) rbindlist(lapply(c("random (§4.4)", "habitat-constrained"),
  function(m) rbindlist(lapply(seq_len(N_DRAW), function(i) {
    d <- draw_community(b, m); data.table(biome = b, method = m, template = d$template, mean_r = mean_r(d$sp))
  }))))))
fwrite(check, file.path(out_dir, "check_mean_cor.csv"))

# example communities: one per (biome, usable template)
ex <- rbindlist(lapply(BIOMES, function(b) rbindlist(lapply(usable[biome == b & used == TRUE, template], function(tn) {
  sp <- pool$Species[pool[[b]] == 1]
  repeat { d <- draw_habitat_community(M, sp, N_SPECIES); if (d$template == tn) break }
  s <- sp[d$index]
  data.table(biome = b, template = tn, Species = sort(s), main = main_group[match(sort(s), rownames(M))])
}))))
fwrite(ex, file.path(out_dir, "example_communities.csv"))

# ---- figures ----
div <- scale_fill_gradient2(low = "#1757ac", mid = "#efefef", high = "#dc3c3d", midpoint = 0,
                            limits = c(-1, 1), name = "affinity r")
theme_set(theme_minimal(base_size = 9) +
          theme(panel.grid = element_blank(), plot.title = element_text(size = 10, face = "bold"),
                text = element_text(colour = "#191919"), axis.text = element_text(colour = "#666666")))

block_labels <- function(sp) {
  g <- main_group[match(sp, rownames(M))]
  r <- rle(g); end <- cumsum(r$lengths); start <- end - r$lengths + 1
  data.table(group = r$values, start = start, end = end, mid = (start + end) / 2)
}

# overview: 9 biomes
hd <- rbindlist(heat)
lab <- rbindlist(lapply(BIOMES, function(b) cbind(biome = b, block_labels(levels(heat[[b]]$x)))))
lab[, n := sapply(biome, function(b) nlevels(heat[[b]]$x))]
p <- ggplot(hd, aes(xi, yi, fill = r)) + geom_raster() + div +
  geom_vline(data = lab, aes(xintercept = end + .5), colour = "#666666", linewidth = .2) +
  geom_hline(data = lab, aes(yintercept = n - end + .5), colour = "#666666", linewidth = .2) +
  geom_text(data = lab[end - start >= 3], aes(x = mid, y = n + 4, label = group), inherit.aes = FALSE,
            size = 1.9, colour = "#666666") +
  facet_wrap(~biome, scales = "free", ncol = 3) + coord_cartesian(clip = "off") +
  scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(expand = expansion(add = c(0, 7))) +
  labs(x = NULL, y = NULL, title = "Co-occurrence affinity of the species of each BE2TH biome",
       subtitle = "Pearson r of the expert habitat profiles (10 groups, v2); species sorted by main group; crops not shown") +
  theme(axis.text = element_blank(), legend.position = "bottom")
ggsave(file.path(fig_dir, "fig_task2_cooccurrence_9biomes.png"), p, width = 18, height = 20, units = "cm", dpi = 200)

# one detailed figure per biome, with species names
for (b in BIOMES) {
  h <- heat[[b]]; n <- nlevels(h$x); lb <- block_labels(levels(h$x))
  p <- ggplot(h, aes(x, y, fill = r)) + geom_raster() + div +
    geom_vline(xintercept = lb$end + .5, colour = "#666666", linewidth = .25) +
    geom_hline(yintercept = n - lb$end + .5, colour = "#666666", linewidth = .25) +
    annotate("text", x = lb$mid, y = n + 1.6, label = lb$group, size = 2.2, colour = "#191919") +
    coord_fixed(clip = "off", ylim = c(.5, n + .5)) + labs(x = NULL, y = NULL, title = sprintf(
      "%s: co-occurrence affinity of the %d wild species (expert habitat profiles v2)", b, n)) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 3.6, face = "italic"),
          axis.text.y = element_text(size = 3.6, face = "italic"), plot.margin = margin(14, 5, 5, 5))
  ggsave(file.path(fig_dir, sprintf("fig_task2_cooccurrence_%s.png", b)), p, width = 21, height = 22,
         units = "cm", dpi = 250)
}

# check: mean pairwise affinity of 20-species communities, random vs habitat-constrained
check[, biome := factor(biome, BIOMES)]
p <- ggplot(check, aes(biome, mean_r, colour = method)) +
  geom_hline(yintercept = 0, colour = "#c2c2c2", linewidth = .3) +
  geom_boxplot(outlier.size = .4, width = .6, linewidth = .35, position = position_dodge(.7)) +
  scale_colour_manual(values = c("random (§4.4)" = "#257de0", "habitat-constrained" = "#f47230"), name = NULL) +
  labs(x = NULL, y = "mean pairwise affinity r in the community",
       title = sprintf("Communities of %d species: random draw vs habitat-constrained draw (%d per biome)",
                       N_SPECIES, N_DRAW)) +
  theme(panel.grid.major.y = element_line(colour = "#e7e7e7", linewidth = .2), legend.position = "top")
ggsave(file.path(fig_dir, "fig_task2_check_random_vs_habitat.png"), p, width = 18, height = 9, units = "cm", dpi = 200)

# pool of each template per biome (effective number of species)
usable[, biome := factor(biome, BIOMES)][, template := factor(template, rev(names(TEMPLATES)))]
p <- ggplot(usable, aes(biome, template)) +
  geom_tile(aes(fill = n_core), colour = "#ffffff", linewidth = .6) +
  geom_text(aes(label = ifelse(used, n_core, paste0("(", n_core, ")"))),
            size = 2.6, colour = "#191919") +
  scale_fill_gradient(low = "#cce3fd", high = "#257de0", name = "core\nspecies") +
  labs(x = NULL, y = NULL, title = "Core species (habitat similarity >= 0.6) of each field-margin type",
       subtitle = sprintf("in brackets: type not used in the biome (< %d core species)", MIN_CORE))
ggsave(file.path(fig_dir, "fig_task2_template_pools.png"), p, width = 18, height = 8, units = "cm", dpi = 200)

print(usable[, .(n_used = sum(used)), by = biome])
print(check[, .(median_r = round(median(mean_r), 2)), by = .(biome, method)])
