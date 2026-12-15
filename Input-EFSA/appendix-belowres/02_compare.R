# Appendix on below-ground resources (Task 2): the §4.4 design of CT/PLANTS/2025/36 repeated at lower resources.
# Same 90 communities (9 biomes x 10 MC), same seeds, same u, same 56 runs; only belowres changes.
# Folders Output-EFSA/appendix-belowres/<community>_b090|b060|b040; random_b090 is a link to the §4.4 runs
# (Output-EFSA/report/4.4_stressor_effects). Scaleway submissions task2-belowres-2026-12-14 (random)
# and task2-habitat-2026-12-15 (habitat).
#   [COMMUNITY=random|habitat] Rscript Input-EFSA/appendix-belowres/02_compare.R [out_dir]
# default out_dir: Output-EFSA/appendix-belowres/0_figures/<community>
# habitat: the draw depends only on the seed, so the communities are the same at every level (checked below).
# Endpoints as in report/4.4_stressor_effects/08_yearly_mean.R: computed each week from the Pt file, then the mean over the 30 weeks
# of each year. The per-root endpoints are cached in <out_dir>/cache_<b>.rds.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
setDTthreads(6)
args <- commandArgs(trailingOnly = TRUE)
COMMUNITY <- Sys.getenv("COMMUNITY", "random")
ROOTS <- setNames(file.path("Output-EFSA/appendix-belowres", sprintf("%s_b%03d", COMMUNITY, c(90L, 60L, 40L))), c("90", "60", "40"))
out_dir <- if (length(args) >= 1) args[1] else file.path("Output-EFSA/appendix-belowres/0_figures", COMMUNITY)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
BRES <- names(ROOTS)
STRESSORS <- c("biomass", "SEbiomass", "survival", "establishment", "sterility", "seednumber")
ENDPOINTS <- c(shootmass = "above-ground biomass", NInd = "number of individuals",
               richness = "number of PFTs", shannon = "Shannon diversity")
GROUPS <- c("5 % PaR", "Rest (50 % least sensitive)", "Community")
x_from <- 15

# ---- 1. weekly endpoints -> yearly means, per community (cached) ----
read_root <- function(b) {
  cache <- file.path(out_dir, sprintf("cache_b%s.rds", b))
  if (file.exists(cache)) return(readRDS(cache))
  dirs <- dirname(list.files(ROOTS[[b]], "^Pt\\.csv\\.gz$", recursive = TRUE, full.names = TRUE))
  message("belowres ", b, ": ", length(dirs), " communities")
  res <- lapply(dirs, function(d) {
    com <- fread(file.path(d, "community.csv"))
    runs <- fread(file.path(d, "runs.csv"))
    n_sp <- nrow(com)
    rank <- setNames(frank(-com$u, ties.method = "first"), com$Species)
    pt <- fread(file.path(d, "Pt.csv.gz"), select = c("level", "stressor", "Time", "PFT", "Inds", "shootmass"))
    pt <- pt[Time > (x_from - 1) * 30, .(Inds = sum(Inds), shootmass = sum(shootmass)), by = .(level, stressor, Time, PFT)]
    full <- CJ(run = unique(paste(pt$level, pt$stressor)), Time = unique(pt$Time), PFT = com$Species)
    full[, c("level", "stressor") := tstrsplit(run, " ")][, run := NULL]
    pt <- pt[full, on = .(level, stressor, Time, PFT)]
    pt[is.na(Inds), `:=`(Inds = 0, shootmass = 0)]
    pt[, year := (Time - 1) %/% 30 + 1]
    ep <- pt[, .(NInd = as.numeric(sum(Inds)), shootmass = sum(shootmass), richness = as.numeric(sum(Inds > 0)),
                 shannon = { p <- Inds[Inds > 0] / sum(Inds); -sum(p * log(p)) }),
             by = .(level, stressor, year, Time)]
    ep <- ep[, lapply(.SD, mean), by = .(level, stressor, year), .SDcols = names(ENDPOINTS)]
    pt[, rk := rank[PFT]]
    members <- list(1, (n_sp / 2 + 1):n_sp, seq_len(n_sp))
    par <- rbindlist(Map(function(g, m) pt[rk %in% m, .(NInd = sum(Inds)), by = .(level, stressor, Time, year)][
      , .(NInd = mean(NInd)), by = .(level, stressor, year)][, group := g], GROUPS, members))
    # control composition, last 5 years: mean shoot mass and individuals per species
    comp <- pt[stressor == "NO" & year > max(year) - 5, .(shoot = mean(shootmass), inds = mean(Inds)), by = PFT]
    comp <- com[, .(PFT = Species, u)][comp, on = "PFT"]
    id <- list(biome = basename(dirname(d)), MC = basename(d))
    list(ep = ep[, names(id) := id], par = par[, names(id) := id], comp = comp[, names(id) := id],
         com = com[, .(Species, u, template = if ("template" %in% names(com)) template else NA_character_)][, names(id) := id],
         runs = runs[, .(level, stressor, seed, reseed, belowres_run = belowres, ok, seconds)][, names(id) := id])
  })
  out <- lapply(setNames(nm = c("ep", "par", "comp", "com", "runs")),
                function(k) rbindlist(lapply(res, `[[`, k))[, belowres := as.integer(b)])
  saveRDS(out, cache)
  out
}
all <- lapply(BRES, read_root)
get <- function(k) rbindlist(lapply(all, `[[`, k))
ep <- get("ep"); par <- get("par"); comp <- get("comp"); com <- get("com"); runs <- get("runs")
rm(all)

# ---- 2. integrity and pairing ----
sink(file.path(out_dir, "task2_checks.txt"), split = TRUE)
cat("communities per belowres:\n"); print(runs[, .(communities = uniqueN(paste(biome, MC)), runs = .N,
                                                   all_ok = all(ok), belowres_in_runs = paste(unique(belowres_run), collapse = ",")),
                                               by = belowres])
key <- com[, .(sig = paste(Species, signif(u, 10), collapse = ";")), by = .(belowres, biome, MC)]
same <- dcast(key, biome + MC ~ belowres, value.var = "sig")
cat("same community (species and u) as belowres 90:",
    "60:", sum(same[["60"]] == same[["90"]], na.rm = TRUE), "/", nrow(same),
    " 40:", sum(same[["40"]] == same[["90"]], na.rm = TRUE), "/", nrow(same), "\n")
sd_ <- dcast(runs, biome + MC + level + stressor ~ belowres, value.var = "seed")
cat("same seeds as belowres 90: 60", all(sd_[["60"]] == sd_[["90"]]), " 40", all(sd_[["40"]] == sd_[["90"]]), "\n")
cat("run time per run (s), median [max]:\n")
print(runs[, .(median = median(seconds), max = max(seconds), total_h = sum(seconds) / 3600), by = belowres])
sink()

# ---- 3. controls: the effect of the resource alone ----
theme_rep <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e7e7e7", linewidth = .2),
        strip.text = element_text(face = "bold"), legend.position = "top",
        plot.caption = element_text(hjust = 0, size = 7.5), plot.caption.position = "plot")
PAL <- c("90" = "#0e3d7e", "60" = "#257de0", "40" = "#9dc8f7") # sequential, dark = more resource
herb_layer <- annotate("rect", xmin = 20.5, xmax = 30.5, ymin = -Inf, ymax = Inf, fill = "#d73027", alpha = .08)
save_fig <- function(p, name, w, h) {
  ggsave(file.path(out_dir, name), p, width = w, height = h, units = "cm", dpi = 300, bg = "white")
  message("written: ", name)
}
ctl <- melt(ep[stressor == "NO"], id.vars = c("belowres", "biome", "MC", "year"), measure.vars = names(ENDPOINTS),
            variable.name = "endpoint", variable.factor = FALSE)
cs <- ctl[, .(median = median(value), q025 = quantile(value, .025, names = FALSE),
              q975 = quantile(value, .975, names = FALSE)), by = .(belowres, endpoint, year)]
cs[, endpoint := factor(endpoint, names(ENDPOINTS), ENDPOINTS)]
p <- ggplot(cs, aes(year, colour = factor(belowres, BRES), fill = factor(belowres, BRES))) + theme_rep +
  geom_ribbon(aes(ymin = q025, ymax = q975), colour = NA, alpha = .15) + geom_line(aes(y = median), linewidth = .5) +
  facet_wrap(~endpoint, scales = "free_y") +
  scale_colour_manual(values = PAL, name = "below-ground resources") + scale_fill_manual(values = PAL, name = "below-ground resources") +
  labs(x = "Time (years)", y = "control (yearly mean)",
       caption = "Controls (no herbicide) of the 90 communities, all biomes pooled. Line: median; band: 95 % interval over the communities.")
save_fig(p, "fig_task2_controls.png", 17, 13)

# per biome, end of the run (years 46-50), ratio to belowres 90 of the same community
cend <- ctl[year > 45, .(value = mean(value)), by = .(belowres, biome, MC, endpoint)]
cend <- cend[cend[belowres == 90, .(biome, MC, endpoint, ref = value)], on = .(biome, MC, endpoint)]
cend[, rel := value / ref]
cb <- cend[belowres != 90, .(median = median(rel), lo = min(rel), hi = max(rel)), by = .(belowres, biome, endpoint)]
fwrite(cb, file.path(out_dir, "task2_controls_end_by_biome.csv"))
cb[, endpoint := factor(endpoint, names(ENDPOINTS), ENDPOINTS)]
p <- ggplot(cb, aes(median, biome, colour = factor(belowres, BRES))) + theme_rep +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40", linewidth = .3) +
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(.5), linewidth = .4) +
  geom_point(position = position_dodge(.5), size = 1.6) + facet_wrap(~endpoint, scales = "free_x") +
  scale_colour_manual(values = PAL[-1], name = "below-ground resources") +
  labs(x = "control at the given resource / control at 90 (same community, years 46-50)", y = NULL,
       caption = "Point: median over the 10 communities of the biome; line: range.")
save_fig(p, "fig_task2_controls_by_biome.png", 17, 13)

# species: share of the community, and species lost from the controls (no individual in years 46-50)
comp[, share := shoot / sum(shoot), by = .(belowres, biome, MC)]
lost <- comp[, .(n_species = .N, lost = sum(inds == 0), below_1pc = sum(share < .01)), by = .(belowres, biome, MC)]
ls_ <- lost[, .(mean_lost = mean(lost), max_lost = max(lost), mean_below_1pc = mean(below_1pc)), by = .(belowres, biome)]
fwrite(ls_, file.path(out_dir, "task2_controls_species_lost.csv"))
# dominance: share of the first species
dom <- comp[, .(top_share = max(share)), by = .(belowres, biome, MC)]
fwrite(dom[, .(median_top_share = median(top_share)), by = .(belowres, biome)], file.path(out_dir, "task2_controls_dominance.csv"))
# which species win or lose with less resource (change of share, paired)
sw <- dcast(comp, biome + MC + PFT ~ belowres, value.var = "share")
sp <- sw[, .(n = .N, share90 = mean(`90`), d60 = mean(`60` - `90`), d40 = mean(`40` - `90`)), by = PFT][order(d40)]
fwrite(sp, file.path(out_dir, "task2_species_share_change.csv"))

# ---- 4. herbicide effects at each resource level: paired ratio treatment / control ----
long <- melt(ep, id.vars = c("belowres", "biome", "MC", "level", "stressor", "year"), measure.vars = names(ENDPOINTS),
             variable.name = "endpoint", variable.factor = FALSE)
ref <- long[stressor == "NO", .(belowres, biome, MC, year, endpoint, control = value)]
eff <- ref[long[stressor != "NO"], on = .(belowres, biome, MC, year, endpoint)]
eff[, ratio := fifelse(control > 0, value / control, NA_real_)]
eff[stressor == "null", level := "null"]
rm(long)
pp <- eff[, .(median = median(ratio, na.rm = TRUE), q025 = quantile(ratio, .025, na.rm = TRUE, names = FALSE),
              q975 = quantile(ratio, .975, na.rm = TRUE, names = FALSE)), by = .(belowres, endpoint, stressor, level, year)]
fwrite(pp, file.path(out_dir, "task2_effects_pooled_yearmean.csv"))

# summary per community: mean ratio over the herbicide years 21-30, and at the end (years 46-50)
win <- eff[, .(herb = mean(ratio[year %in% 21:30], na.rm = TRUE), end = mean(ratio[year > 45], na.rm = TRUE)),
           by = .(belowres, biome, MC, endpoint, stressor, level)]
fwrite(win, file.path(out_dir, "task2_effects_by_community.csv"))
sm <- melt(win, measure.vars = c("herb", "end"), variable.name = "window", value.name = "ratio")
sm <- sm[, .(median = median(ratio, na.rm = TRUE), q025 = quantile(ratio, .025, na.rm = TRUE, names = FALSE),
             q975 = quantile(ratio, .975, na.rm = TRUE, names = FALSE)), by = .(belowres, endpoint, stressor, level, window)]
fwrite(sm, file.path(out_dir, "task2_effects_summary.csv"))
nullband <- sm[stressor == "null", .(belowres, endpoint, window, nlo = q025, nhi = q975)]
for (w in c("herb", "end")) {
  s <- sm[window == w & stressor %in% STRESSORS]
  s[, `:=`(stressor = factor(stressor, STRESSORS), endpoint = factor(endpoint, names(ENDPOINTS), ENDPOINTS),
           z = as.integer(sub("z", "", level)))]
  nb <- nullband[window == w][, endpoint := factor(endpoint, names(ENDPOINTS), ENDPOINTS)]
  nb <- nb[, .(nlo = min(nlo), nhi = max(nhi)), by = endpoint]
  p <- ggplot(s, aes(z, median, colour = factor(belowres, BRES), fill = factor(belowres, BRES))) + theme_rep +
    geom_rect(data = nb, aes(xmin = -Inf, xmax = Inf, ymin = nlo, ymax = nhi), inherit.aes = FALSE, fill = "grey60", alpha = .25) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey30", linewidth = .3) +
    geom_ribbon(aes(ymin = q025, ymax = q975), colour = NA, alpha = .12) +
    geom_line(linewidth = .45) + geom_point(size = .9) +
    facet_grid(endpoint ~ stressor, scales = "free_y") + scale_x_continuous(breaks = c(1, 3, 5, 7, 9)) +
    scale_colour_manual(values = PAL, name = "below-ground resources") + scale_fill_manual(values = PAL, name = "below-ground resources") +
    labs(x = "SSD level (z01-z09)", y = sprintf("treatment / control (%s)",
                                               if (w == "herb") "mean of the herbicide years 21-30" else "mean of years 46-50, after recovery"),
         caption = paste("Paired ratio treatment / control of the same community at the same resource level; line: median,",
                         "\nband: 95 % interval over the 90 communities. Grey: 95 % interval of null run / control (no herbicide), widest of the 3 levels."))
  save_fig(p, sprintf("fig_task2_effects_vs_level_%s.png", w), 17, 18)
}

# paired difference of the effect: ratio at 60 or 40 minus ratio at 90, same community, same level
dw <- dcast(win, biome + MC + endpoint + stressor + level ~ belowres, value.var = "herb")
dw <- rbind(dw[, .(biome, MC, endpoint, stressor, level, belowres = 60L, diff = `60` - `90`)],
            dw[, .(biome, MC, endpoint, stressor, level, belowres = 40L, diff = `40` - `90`)])
ds <- dw[, .(median = median(diff, na.rm = TRUE), q025 = quantile(diff, .025, na.rm = TRUE, names = FALSE),
             q975 = quantile(diff, .975, na.rm = TRUE, names = FALSE), frac_stronger = mean(diff < 0, na.rm = TRUE)),
         by = .(belowres, endpoint, stressor, level)]
fwrite(ds, file.path(out_dir, "task2_effect_difference_vs_b90.csv"))

# ---- 5. PFT at risk: ratio of the sums over the communities ----
pc <- par[stressor == "NO", .(belowres, biome, MC, year, group, control = NInd)]
pr <- pc[par[stressor != "NO"], on = .(belowres, biome, MC, year, group)]
pr[stressor == "null", level := "null"]
prs <- pr[year %in% 21:30, .(ratio = sum(NInd) / sum(control)), by = .(belowres, group, stressor, level)]
fwrite(prs, file.path(out_dir, "task2_par_ratio_herbyears.csv"))
q <- prs[stressor %in% STRESSORS][, `:=`(stressor = factor(stressor, STRESSORS), group = factor(group, GROUPS),
                                         z = as.integer(sub("z", "", level)))]
p <- ggplot(q, aes(z, ratio, colour = factor(belowres, BRES))) + theme_rep +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey30", linewidth = .3) +
  geom_line(linewidth = .45) + geom_point(size = .9) + facet_grid(group ~ stressor, scales = "free_y") +
  scale_x_continuous(breaks = c(1, 3, 5, 7, 9)) + scale_colour_manual(values = PAL, name = "below-ground resources") +
  labs(x = "SSD level (z01-z09)", y = "treatment / control: number of individuals (years 21-30)",
       caption = paste("x % PaR: the x % most sensitive PFTs of each community (5 %: 1 PFT); Rest: the 10 least sensitive.",
                       "\nRatio of the sums over the 90 communities."))
save_fig(p, "fig_task2_par_vs_level.png", 17, 13)

# ---- 6. console summary ----
options(width = 200)
cat("\ncontrols, years 46-50, median over 90 communities:\n")
print(dcast(ctl[year > 45, .(v = mean(value)), by = .(belowres, biome, MC, endpoint)][
  , .(v = median(v)), by = .(belowres, endpoint)], endpoint ~ belowres, value.var = "v"), digits = 3)
cat("\nspecies lost from controls (mean per community):\n"); print(dcast(ls_, biome ~ belowres, value.var = "mean_lost"), digits = 2)
cat("\nmedian effect over herbicide years (z05, z09), by belowres:\n")
print(dcast(sm[window == "herb" & level %in% c("z05", "z09", "null")], endpoint + stressor ~ level + belowres, value.var = "median"), digits = 3)
cat("\npaired difference vs 90 at z09 (median, share of communities with stronger effect):\n")
print(dcast(ds[level == "z09"], endpoint + stressor ~ belowres, value.var = c("median", "frac_stronger")), digits = 2)
