# Figures of the SETAC Europe 2027 abstract
#
#   Rscript Input-EFSA/setac2027/figures.R [in_root] [fig_dir]
#   defaults: Output-EFSA/report/4.4_stressor_effects Output-EFSA/setac2027/0_figures
# Reduced versions of §4.4 figures, read from the table written by report/4.4_stressor_effects/06_par.R (run it
# first), from the community.csv of one community and from the Pt.csv.gz of the runs:
#   fig1_ssd_BOR_I1_MC03.png     SSD curves and the 20 species of one community (as in 05)
#   fig2_par_NInd.png            population at risk, biomass, survival and establishment, z01, z04, z09 (as in 09)
#   fig3_species_sterility.png   shoot mass of each species against its effect, sterility, z05, by rank of
#                                the species in the control (as in 08)
# The three figures are placed side by side in the abstract: same height and font size,
# fig1 narrower, fig2 and fig3 of the same width. The PaR colours are the same in fig1 and fig2.

source(file.path(Sys.getenv("IBC_ROOT", "."), "Input-EFSA", "lib", "simulation.R"))
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
in_root <- if (length(args) >= 1) args[1] else "Output-EFSA/report/4.4_stressor_effects"
fig_dir <- if (length(args) >= 2) args[2] else "Output-EFSA/setac2027/0_figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
prov <- jsonlite::read_json(file.path(in_root, "BOR_I1", "MC03", "provenance.json"))
herb <- c(prov$Tinit + 0.5, prov$Tinit + prov$HerbDuration + 0.5)
fig_height <- 8 # cm
fig_width <- c(fig1 = 5.5, fig2 = 6.5, fig3 = 6.5) # cm
base <- 7 # pt
save_fig <- function(p, name, width, height) {
  ggsave(file.path(fig_dir, name), p, width = width, height = height, units = "cm", dpi = 300, bg = "white")
  message("written: ", name)
}


# population at risk groups, colours shared by fig1 and fig2
GROUPS <- c("5 % PaR", "10 % PaR", "20 % PaR", "50 % PaR", "Rest (50 % least sensitive)", "Community")
group_cols <- setNames(c("#67000d", "#cb181d", "#fb6a4a", "#fcae91", "#4575b4", "#1a1a1a"), GROUPS)
# vertical bands of species effect, 0-0.1, 0.1-0.2, ..., 0.9-1, purple light to dark (fig1 and fig3):
# the band ending at z is the last one below the 95th percentile of level z
purple_bands <- data.table(xmin = seq(0, 0.9, 0.1), xmax = seq(0.1, 1, 0.1),
                           fill = colorRampPalette(c("#f2f0f7", "#3f007d"))(10))
band_layer <- function(alpha) annotate("rect", xmin = purple_bands$xmin, xmax = purple_bands$xmax, ymin = -Inf,
                                       ymax = Inf, fill = purple_bands$fill, alpha = alpha)

# ---- 1. SSD of one community: levels in grey (light to dark), PaR groups in the colours of fig2 ----
sdlog <- 1
com <- fread(file.path(in_root, "BOR_I1", "MC03", "community.csv"))
sp <- melt(com, id.vars = "u", measure.vars = names(Z_LEVELS), variable.name = "level",
           value.name = "effect", variable.factor = FALSE)[, cum := pnorm(u)]
z_colours <- setNames(colorRampPalette(c("#cccccc", "#1a1a1a"))(length(Z_LEVELS)), names(Z_LEVELS))
par_lines <- data.table(y = 1 - c(0.05, 0.10, 0.20, 0.50), label = GROUPS[1:4])
# Square-root x axis. Vertical purple bands of species effect (0.1 wide, light to dark); a strip along
# the y axis gives the PaR groups in the colours of fig2 (blue: 50 % least sensitive), with thin dotted
# lines at their limits; purple line: 95th percentile, which each level reaches at x = z.
grid_x <- seq(0, 1, length.out = 600)^2
curves <- rbindlist(lapply(names(Z_LEVELS), function(l)
  data.table(level = l, x = grid_x, cum = plnorm(grid_x, mu_lognorm(Z_LEVELS[[l]], sdlog), sdlog))))
par_strip <- 0.004 # width of the PaR strip along the y axis (effect units, square-root scale)
par_bands <- data.table(ymin = c(0, 0.5, 0.8, 0.9, 0.95), ymax = c(0.5, 0.8, 0.9, 0.95, 1),
                        fill = group_cols[c("Rest (50 % least sensitive)", "50 % PaR", "20 % PaR", "10 % PaR", "5 % PaR")])
p1 <- ggplot() +
  theme_minimal(base_size = base) +
  band_layer(0.35) +
  annotate("rect", xmin = 0, xmax = par_strip, ymin = par_bands$ymin, ymax = par_bands$ymax, fill = par_bands$fill,
           alpha = 0.7) +
  geom_hline(yintercept = 0.95, colour = "#54278f", linewidth = 0.5) +
  geom_hline(data = par_lines, aes(yintercept = y), linetype = "dotted", colour = group_cols[par_lines$label],
             linewidth = 0.3) +
  geom_line(data = curves, aes(x, cum, colour = level), linewidth = 0.45) +
  geom_point(data = sp, aes(effect, cum, colour = level), size = 0.7) +
  # labels drawn last, on a white box, so that they stay above the curves
  geom_label(data = par_lines, aes(x = par_strip * 1.5, y = y, label = label), hjust = 0, vjust = -0.15, size = 2,
             colour = group_cols[par_lines$label], fill = alpha("white", 0.85), linewidth = 0,
             label.padding = unit(0.05, "lines")) +
  scale_x_sqrt(limits = c(0, 1), breaks = c(0, 0.01, 0.1, 0.2, 0.5, 0.9), labels = c("0", "0.01", "0.1", "0.2", "0.5", "0.9"),
               expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 0.95), expand = c(0, 0)) +
  scale_colour_manual(values = z_colours, labels = sprintf("%s (%.1f)", names(Z_LEVELS), Z_LEVELS),
                      name = "Level (95th pct)") +
  labs(x = "Species effect (square-root scale)", y = "Fraction of species with a smaller effect",
       caption = "Points: the 20 species of one community\n(BOR biome), shown as an example.\nPurple line: 95th percentile, reached at x = z") +
  # legend inside the panel, bottom right (effect > 0.3 and fraction < 0.5 are empty)
  theme(legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0),
        legend.background = element_rect(fill = alpha("white", 0.85), colour = NA),
        panel.grid.minor = element_blank(), legend.key.width = unit(0.3, "cm"),
        legend.key.height = unit(0.24, "cm"), legend.margin = margin(1, 3, 1, 3),
        legend.title = element_text(size = base - 1), legend.text = element_text(size = base - 1.5), plot.caption = element_text(size = base - 1, hjust = 0),
        plot.caption.position = "plot", plot.margin = margin(4, 4, 2, 2))
save_fig(p1, "fig1_ssd_BOR_I1_MC03.png", fig_width[["fig1"]], fig_height)

# ---- 2. Population at risk: biomass, survival, establishment; z01, z04, z09; years 15-50 ----
levels_kept <- c("z01", "z04", "z09")
COLS <- c(biomass = "biomass", survival = "survival", establishment = "establishment")
r <- fread(file.path(in_root, "population_at_risk_ratio.csv"))[endpoint == "NInd" & stressor %in% names(COLS) &
                                                                  level %in% levels_kept]
r[, `:=`(stressor = factor(stressor, names(COLS)), group = factor(group, GROUPS))]
herb_col <- "#b5a95a" # herbicide years: khaki, apart from the green, blue, purple and PaR scales
p2 <- ggplot(r[year >= 15], aes(year, colour = group, fill = group)) +
  theme_minimal(base_size = base) +
  annotate("rect", xmin = herb[1], xmax = herb[2], ymin = -Inf, ymax = Inf, fill = herb_col, alpha = 0.25) +
  geom_hline(yintercept = 1, colour = "grey40", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), colour = NA, alpha = 0.15) +
  geom_line(aes(y = ratio), linewidth = 0.35) +
  facet_grid(level ~ stressor, labeller = labeller(stressor = COLS)) +
  scale_colour_manual(values = group_cols, name = NULL) +
  scale_fill_manual(values = group_cols, name = NULL) +
  scale_x_continuous(breaks = c(20, 30, 40), limits = c(15, 50), expand = c(0, 0.5)) +
  guides(colour = guide_legend(nrow = 2, byrow = FALSE), fill = guide_legend(nrow = 2, byrow = FALSE)) +
  labs(x = "Time (years)", y = "Treatment / control: number of individuals") +
  theme(legend.position = "top", panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
        strip.background = element_rect(fill = NA, colour = NA),
        legend.key.width = unit(0.25, "cm"), legend.key.height = unit(0.2, "cm"), legend.margin = margin(0, 0, 0, 0),
        legend.text = element_text(size = base - 2), legend.key.spacing.x = unit(0.1, "cm"),
        legend.key.spacing.y = unit(0, "cm"), legend.box.spacing = unit(0.05, "cm"),
        panel.spacing = unit(0.25, "lines"), plot.margin = margin(4, 2, 2, 2))
# level strips (right) filled with the grey of the level in fig1, white text on the darker ones
g2 <- ggplotGrob(p2)
strips <- which(startsWith(g2$layout$name, "strip-r"))
strips <- strips[order(g2$layout$t[strips])]
for (k in seq_along(strips)) {
  fill <- z_colours[[levels_kept[k]]]
  st <- g2$grobs[[strips[k]]]$grobs[[1]]
  st$children[[1]]$gp$fill <- fill
  st$children[[2]]$children[[1]]$gp$col <- if (k == 1) "black" else "white"
  g2$grobs[[strips[k]]]$grobs[[1]] <- st
}
save_fig(g2, "fig2_par_NInd.png", fig_width[["fig2"]], fig_height)

# ---- 3. Shoot mass of each species against its effect, sterility, z05, by rank in the control ----
# Shoot mass at week 20 summed over the herbicide years; change as % of the shoot mass of the
# control community. Rank classes 1-3, 4-10, 11-20 (green, dark to light): loess (solid) and linear
# model (dashed) per class. Background: purple bands of species effect, as in fig1.
# Species shoot mass per run is read from Pt.csv.gz once and kept in
# species_herbyears_z05.csv.
threshold <- 0.2
x_breaks <- c(0.01, 0.05, 0.1, 0.2, 0.5, 1)
cache <- file.path(in_root, "species_herbyears_z05.csv")
if (!file.exists(cache)) {
  herb_years <- (prov$Tinit + 1):(prov$Tinit + prov$HerbDuration)
  dirs <- dirname(list.files(in_root, "^Pt\\.csv\\.gz$", recursive = TRUE, full.names = TRUE))
  fwrite(rbindlist(lapply(dirs, function(d) {
    com <- fread(file.path(d, "community.csv"))
    pt <- fread(file.path(d, "Pt.csv.gz"), select = c("level", "stressor", "Time", "PFT", "shootmass"))
    pt <- pt[Time %% 30 == 20 & ceiling(Time / 30) %in% herb_years & (stressor %in% c("NO", "null") | level == "z05")]
    pt <- pt[, .(shootmass = sum(shootmass)), by = .(stressor, PFT)]
    pt <- pt[CJ(stressor = unique(pt$stressor), PFT = com$Species), on = .(stressor, PFT)][is.na(shootmass), shootmass := 0]
    pt[com, on = .(PFT = Species), effect := i.z05][, `:=`(biome = basename(dirname(d)), MC = basename(d))]
  })), cache)
}
x <- fread(cache)
x <- x[x[stressor == "NO", .(biome, MC, PFT, C = shootmass)], on = .(biome, MC, PFT)][stressor != "NO"]
x[, d := 100 * (shootmass - C) / sum(C), by = .(biome, MC, stressor)]
x[, `:=`(sens = effect >= threshold, rank = frank(-C, ties.method = "first")), by = .(biome, MC, stressor)]
RANKS_E <- c("1-3", "4-10", "11-20")
s3 <- x[stressor == "sterility"][, dom := cut(rank, c(0, 3, 10, 20), RANKS_E)]
green_cols <- setNames(c("#00441b", "#41ab5d", "#a1d99b"), RANKS_E)
p3 <- ggplot(s3[order(-rank)], aes(effect, d, colour = dom)) +
  theme_minimal(base_size = base) +
  band_layer(0.35) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_point(size = 0.5, alpha = 0.5) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, linewidth = 0.8, span = 0.5, key_glyph = "path") +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.5, linetype = "22", key_glyph = "path") +
  scale_colour_manual(values = green_cols, name = "Rank in the control (1 = largest shoot mass)") +
  scale_x_sqrt(breaks = x_breaks, labels = format(x_breaks, drop0trailing = TRUE), expand = c(0, 0.01)) +
  coord_cartesian(ylim = quantile(s3$d, c(0.002, 0.998))) +
  guides(colour = guide_legend(title.position = "top", title.hjust = 0.5, nrow = 1,
                               override.aes = list(linewidth = 0.8, alpha = 1))) +
  labs(x = "Species effect at z05 (square-root scale)",
       y = "Change in shoot mass of the species vs control\n(% of the control community shoot mass)") +
  theme(legend.position = "top", panel.grid.minor = element_blank(), legend.margin = margin(0, 0, 0, 0),
        legend.title = element_text(size = base - 0.5), plot.margin = margin(4, 4, 2, 2))
save_fig(p3, "fig3_species_sterility.png", fig_width[["fig3"]], fig_height)
