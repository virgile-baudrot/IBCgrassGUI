# Pictures and animations of the IBC-grass grid, drawn from the plant log of a run
# (model arguments 21 LogEvery > 0 and 22 LogSeeds = 1 or 2; see the README).
#
# Six layers, the same colour scale in every frame:
#   1 above-ground ZOI   number of plants (alive and dead) shading the cell
#   2 below-ground ZOI   number of living plants taking up nutrients in the cell
#   3 canopy species     PFT with the largest shoot over the cell (3 most frequent + other)
#   4 local richness     number of PFTs covering the cell above ground
#   5 seed bank          seeds in the cell, all PFTs (log scale)
#   6 seed spread        seeds of one PFT (default: the most frequent canopy PFT)
#
# Outputs in out_dir: grid_layers.gif, grid_layers.mp4 (if ffmpeg is installed),
# grid_snapshots.png (layers x five dates) and frames/ (one PNG per logged week).
#
# Usage, from the repository root:
#   Rscript Model-files/tools/ibc_grid_animation.R <run_dir> <out_dir> [PFT] [fps] [herb_years]
# herb_years, e.g. "6-15" (Tinit+1 to Tinit+HerbDuration), labels each frame
# "before herbicide", "herbicide year k of n" or "recovery year k" and puts the
# snapshot dates around the herbicide years. Give "" for PFT to keep the default.

suppressPackageStartupMessages({ library(data.table) })
here <- local({
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else "Model-files/tools"
})
source(file.path(here, "ibc_rasters.R"))
source(file.path(here, "ibc_draw.R"))

args    <- commandArgs(TRUE)
run_dir <- args[1]
out_dir <- args[2]
pft_seed <- if (length(args) >= 3 && nzchar(args[3])) args[3] else NULL
fps     <- if (length(args) >= 4 && nzchar(args[4])) as.numeric(args[4]) else 8
herb    <- parse_herb_years(if (length(args) >= 5) args[5] else NULL)
dir.create(file.path(out_dir, "frames"), recursive = TRUE, showWarnings = FALSE)

# ---- read the log and rasterise every logged week -------------------------
message("reading the log of ", run_dir)
lg <- read_cell_log(run_dir)
N  <- lg$N
run_type <- if (grepl("_type_treatment_", lg$id)) "treatment run" else "control run"
times <- sort(unique(c(lg$plants$Time, if (!is.null(lg$seeds)) lg$seeds$Time)))
times <- times[times %in% lg$plants$Time]               # weeks with plants
message(length(times), " logged weeks, grid ", N, " x ", N)
W <- lapply(times, function(t) rasterise_week(lg, t))
names(W) <- times

# the three PFTs most often on top of the canopy over the whole run
canopy_freq <- tabulate(unlist(lapply(W, function(w) w$canopy_pft[!is.na(w$canopy_pft)])),
                        nbins = length(lg$pft))
top3 <- order(canopy_freq, decreasing = TRUE)[1:3]
if (is.null(pft_seed)) pft_seed <- lg$pft[top3[1]]
seed_by_pft <- !is.null(lg$seeds) && !all(lg$seeds$PFT == "all")
if (!is.null(lg$seeds) && seed_by_pft) {
  ws <- lapply(times, function(t) rasterise_week(lg, t, pft = pft_seed)$seeds)
} else ws <- NULL

# fixed scales over the run
qmax <- function(f) max(1, ceiling(max(sapply(W, function(w) max(f(w))))))
max_above <- qmax(function(w) w$above)
max_below <- qmax(function(w) w$below)
max_rich  <- qmax(function(w) w$richness)
has_seeds <- !is.null(W[[1]]$seeds)
max_seed  <- if (has_seeds) qmax(function(w) w$seeds) else 1
max_seed1 <- if (!is.null(ws)) max(1, max(sapply(ws, max))) else 1

frame_header <- function(t) {
  p <- lg$plants[lg$plants$Time == t & lg$plants$dead == 0]
  ph <- phase_label(year_of(t), herb)
  sprintf("Year %d, week %2d%s   |   %s living plants, %d PFTs",
          year_of(t), week_of(t), if (nzchar(ph)) paste0(" (", ph, ")") else "",
          format(nrow(p), big.mark = " "), uniqueN(p$PFT))
}

draw_frame <- function(i) {
  w <- W[[i]]; t <- times[i]
  layout(matrix(c(1, 1, 1, 2, 4, 6, 3, 5, 7, 8, 10, 12, 9, 11, 13), 5, byrow = TRUE),
         heights = c(0.55, 5, 0.85, 5, 0.85))
  par(bg = surface, family = "sans")
  par(mar = c(0, 0.5, 0, 0)); plot.new()
  text(0, 0.65, sprintf("IBC-grass, %d x %d cm, %d PFTs, %s   %s", N, N, length(lg$pft),
                        run_type, frame_header(t)), adj = 0, cex = 1.2, col = ink, font = 2)
  # 1 above-ground ZOI
  draw_map(count_cols(w$above, blue, max_above), "Above-ground ZOI (shading plants)")
  ramp_legend(blue, 1, max_above, "plants per cell")
  # 2 below-ground ZOI
  draw_map(count_cols(w$below, blue, max_below), "Below-ground ZOI (root overlap)")
  ramp_legend(blue, 1, max_below, "plants per cell")
  # 3 canopy species
  draw_map(canopy_cols(w$canopy_pft, top3), "Canopy species (largest shoot)")
  cat_legend(c(pretty_pft(lg$pft[top3]), "other PFTs", "no plant"), c(cat3, other, bare))
  # 4 local richness
  draw_map(count_cols(w$richness, blue, max_rich), "Local richness (PFTs per cell)")
  ramp_legend(blue, 1, max_rich, "PFTs covering the cell")
  # 5 seed bank
  if (has_seeds) {
    draw_map(count_cols(w$seeds, orange, max_seed, log = TRUE), "Seed bank, all PFTs")
    ramp_legend(orange, 1, max_seed, "seeds per cell (log scale)", log = TRUE)
  } else { plot.new(); plot.new() }
  # 6 seed spread of one PFT
  if (!is.null(ws)) {
    draw_map(count_cols(ws[[i]], orange, max_seed1, log = TRUE),
             paste0("Seeds of ", pretty_pft(pft_seed)))
    ramp_legend(orange, 1, max_seed1, "seeds per cell (log scale)", log = TRUE)
  } else { plot.new(); plot.new() }
}

# ---- frames, GIF, MP4 ------------------------------------------------------
message("drawing ", length(times), " frames")
files <- file.path(out_dir, "frames", sprintf("frame_%05d.png", times))
for (i in seq_along(times)) {
  png(files[i], width = 1500, height = 1080, res = 110, bg = surface)
  draw_frame(i); invisible(dev.off())
}
write_movie(files, out_dir, "grid_layers", fps)

# ---- snapshots: layers x five dates (mid-season week of chosen years) ------
yrs <- snapshot_years(max(year_of(times)), herb)
pick <- sapply(yrs, function(y) times[which.min(abs(times - ((y - 1) * 30 + 15)))])
lay <- list(
  list("Above-ground ZOI", function(w, i) count_cols(w$above, blue, max_above)),
  list("Canopy species",   function(w, i) canopy_cols(w$canopy_pft, top3)),
  list("Local richness",   function(w, i) count_cols(w$richness, blue, max_rich)),
  list("Seed bank",        function(w, i) count_cols(w$seeds, orange, max_seed, log = TRUE)),
  list(paste("Seeds of", pretty_pft(pft_seed)),
       function(w, i) count_cols(ws[[i]], orange, max_seed1, log = TRUE)))
if (!has_seeds) lay <- lay[1:3] else if (is.null(ws)) lay <- lay[1:4]
top_m <- if (is.null(herb)) 4 else 5                    # one more line for the phase
png(file.path(out_dir, "grid_snapshots.png"), width = 300 * length(pick) + 260,
    height = 300 * length(lay) + 150 + 20 * (top_m - 4), res = 110, bg = surface)
layout(cbind(matrix(seq_len(length(lay) * length(pick)), length(lay), byrow = TRUE),
             length(lay) * length(pick) + seq_along(lay)),
       widths = c(rep(1, length(pick)), 0.9))
par(bg = surface, oma = c(0, 0, top_m, 0))
for (r in seq_along(lay)) for (k in seq_along(pick)) {
  i <- match(pick[k], times)
  draw_map(lay[[r]][[2]](W[[i]], i),
           if (k == 1) lay[[r]][[1]] else "")
  if (r == 1) {
    mtext(sprintf("year %d, week %d", year_of(pick[k]), week_of(pick[k])),
          side = 3, line = top_m - 2.1, cex = 0.9, col = ink2)
    if (!is.null(herb)) mtext(phase_label(year_of(pick[k]), herb), side = 3, line = 1.9,
                              cex = 0.8, col = muted)
  }
}
for (r in seq_along(lay)) {
  nm <- lay[[r]][[1]]
  if (nm == "Canopy species") cat_legend(c(pretty_pft(lg$pft[top3]), "other", "no plant"), c(cat3, other, bare))
  else if (nm == "Above-ground ZOI") ramp_legend(blue, 1, max_above, "plants per cell", ylim = c(-3, 4))
  else if (nm == "Local richness") ramp_legend(blue, 1, max_rich, "PFTs per cell", ylim = c(-3, 4))
  else if (nm == "Seed bank") ramp_legend(orange, 1, max_seed, "seeds (log)", log = TRUE, ylim = c(-3, 4))
  else ramp_legend(orange, 1, max_seed1, "seeds (log)", log = TRUE, ylim = c(-3, 4))
}
mtext(sprintf("IBC-grass grid, %d x %d cm, %d PFTs (%s)", N, N, length(lg$pft), run_type),
      outer = TRUE, side = 3, line = top_m - 1.6, adj = 0.01, cex = 1.15, font = 2, col = ink)
invisible(dev.off())
message("written: ", paste(list.files(out_dir, pattern = "\\.(gif|mp4|png)$"), collapse = ", "))
