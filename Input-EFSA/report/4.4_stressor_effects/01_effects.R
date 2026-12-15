# §4.4 Effects of the stressors on the communities: tables effects_*.csv and supplementary figures
# (also the control figures fig_4.3_* of every biome of §4.2)
#
#   Rscript Input-EFSA/report/4.4_stressor_effects/01_effects.R [out_4.2] [out_4.4] [fig_dir]
#   defaults: Output-EFSA/report/4.2_control Output-EFSA/report/4.4_stressor_effects Output-EFSA/report/4.4_stressor_effects/0_figures/supplementary
# Reads the Pt.csv.gz / Grd.csv.gz written by run/run_4.3_control_design.R and
# run/run_4.4_stressor_effects.R. Functions and method: Input-EFSA/lib/analysis.R.

source(file.path(Sys.getenv("IBC_ROOT", "."), "Input-EFSA", "lib", "analysis.R"))

args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, default) if (length(args) >= i) args[i] else default
out43 <- arg(1, "Output-EFSA/report/4.2_control")
out44 <- arg(2, "Output-EFSA/report/4.4_stressor_effects")
fig_dir <- arg(3, "Output-EFSA/report/4.4_stressor_effects/0_figures/supplementary")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# §4.3: one set of figures per biome and design
for (bdir in list.dirs(out43, recursive = FALSE)) {
  designs <- intersect(c("full", "nodom", "r20"), basename(list.dirs(bdir, recursive = FALSE)))
  eps <- list()
  for (d in designs) {
    x <- read_43(file.path(bdir, d))
    tag <- paste0("fig_4.3_", basename(bdir), "_", d)
    save_fig(plot_species_heatmap(x$pt), paste0(fig_dir, "/", tag, "_heatmap.png"), 24, 14)
    sums <- species_sums(x$pt)
    for (v in c("individuals", "shootmass", "seedlings", "seeds"))
      save_fig(plot_species_ranking(sums, v), paste0(fig_dir, "/", tag, "_ranking_", v, ".png"), 16, 16)
    eps[[d]] <- pt_endpoints(x$pt, c("design", "rep"))
  }
  if (length(eps)) {
    ep <- rbindlist(eps)[, design := factor(design, levels = designs)]
    for (e in c("NInd", "shootmass", "richness", "shannon"))
      save_fig(plot_control_dynamics(ep, e),
               paste0(fig_dir, "/fig_4.3_", basename(bdir), "_control_", e, ".png"), 16, 7)
  }
}

# §4.4: per biome (one stressor) and pooled over biomes (all stressors)
if (dir.exists(out44)) {
  x <- read_44(out44)
  null_eff <- x$eff[stressor == "null"]
  eff <- x$eff[stressor != "null"][, stressor := factor(stressor, levels = STRESSOR_ORDER[-1])]
  by_biome <- summarise_effects(eff, c("endpoint", "biome", "stressor", "level"))
  pooled <- summarise_effects(eff, c("endpoint", "stressor", "level"))
  null_by_biome <- summarise_effects(null_eff, c("endpoint", "biome"))
  null_pooled <- summarise_effects(null_eff, "endpoint")
  # the null rows are written with stressor "null" and level "z00"
  fwrite(rbind(by_biome, null_by_biome[, `:=`(stressor = "null", level = "z00")], use.names = TRUE),
         file.path(out44, "effects_by_biome.csv"))
  fwrite(rbind(pooled, null_pooled[, `:=`(stressor = "null", level = "z00")], use.names = TRUE),
         file.path(out44, "effects_pooled.csv"))
  fwrite(rbind(effect_table(eff, x$prov), effect_table(null_eff, x$prov)),
         file.path(out44, "effects_table.csv"))
  null_by_biome[, c("stressor", "level") := NULL]
  null_pooled[, c("stressor", "level") := NULL]
  # figure sizes were set for 5 levels (z01-z05): one level = one column (by biome) or row (pooled)
  n_lev <- uniqueN(eff$level)
  for (e in names(ENDPOINT_LABELS)) {
    for (s in c("survival", "sterility"))
      save_fig(plot_effect(by_biome[stressor == s], e, x$prov, "biome", "level", paste("Stressor:", s),
                           null = null_by_biome),
               paste0(fig_dir, "/fig_4.4_", e, "_", s, "_by_biome.png"), 3 + 2.6 * n_lev, 20)
    save_fig(plot_effect(pooled, e, x$prov, "level", "stressor", "All biomes pooled", null = null_pooled),
             paste0(fig_dir, "/fig_4.4_", e, "_pooled.png"), 18, 3 + 2.2 * n_lev)
  }
}
