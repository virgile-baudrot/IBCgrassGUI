# Control and treatment grids side by side, drawn from the plant logs of a paired run
# (same seed, same Fieldedge.txt; treatment = herbicide years). See the README.
#
# Each frame: one row per run (control, treatment), four layers with one colour
# scale shared by both runs and all weeks:
#   above-ground ZOI, canopy species (3 most frequent PFTs over both runs + other),
#   local richness, seeds of one PFT (log scale);
# below them, the number of living plants of that PFT in both runs over time
# (from Pt_), herbicide years shaded, the current week marked.
# The default PFT is the one that loses the largest share of its plants in the
# treatment during the herbicide years, among PFTs with at least 20 plants
# (mean over these years) in the control.
#
# Outputs in out_dir: grid_compare.gif, grid_compare.mp4 (if ffmpeg is installed),
# grid_compare_snapshots.png (layers x runs x five dates), frames_compare/.
#
# Usage, from the repository root:
#   Rscript Model-files/tools/ibc_grid_compare.R <control_dir> <treatment_dir> <out_dir> <herb_years> [PFT] [fps]
#   herb_years e.g. "6-15" (Tinit+1 to Tinit+HerbDuration)

suppressPackageStartupMessages({ library(data.table) })
here <- local({
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else "Model-files/tools"
})
source(file.path(here, "ibc_rasters.R"))
source(file.path(here, "ibc_draw.R"))

args <- commandArgs(TRUE)
stopifnot(length(args) >= 4)
dirs <- c(control = args[1], treatment = args[2])
out_dir <- args[3]
herb <- parse_herb_years(args[4])
pft_sel <- if (length(args) >= 5 && nzchar(args[5])) args[5] else NULL
fps <- if (length(args) >= 6 && nzchar(args[6])) as.numeric(args[6]) else 8
dir.create(file.path(out_dir, "frames_compare"), recursive = TRUE, showWarnings = FALSE)

# ---- living plants per PFT over time (Pt_) and the default PFT --------------
pt <- rbindlist(lapply(names(dirs), function(r)
  fread(list.files(dirs[[r]], "^Pt_.*\\.txt$", full.names = TRUE)[1])[, run := r]))
if (is.null(pft_sel)) {
  hw <- pt[year_of(Time) >= herb[1] & year_of(Time) <= herb[2], .(n = mean(Inds)), by = .(run, PFT)]
  hw <- dcast(hw, PFT ~ run, value.var = "n", fill = 0)
  hw <- hw[control >= 20][, loss := 1 - treatment / control][order(-loss)]
  if (!nrow(hw)) stop("no PFT with 20 plants in the control: give the PFT")
  pft_sel <- hw$PFT[1]
  message("PFT with the largest loss in the herbicide years: ", pft_sel,
          sprintf(" (%.0f%% fewer plants)", 100 * hw$loss[1]))
}

# ---- rasters of both runs -------------------------------------------------
lgs <- lapply(dirs, read_cell_log)
N <- lgs$control$N
stopifnot(lgs$treatment$N == N)
pfts <- sort(unique(c(lgs$control$pft, lgs$treatment$pft)))   # common PFT codes
times <- sort(Reduce(intersect, lapply(lgs, function(l) unique(l$plants$Time))))
message(length(times), " logged weeks in both runs, grid ", N, " x ", N)
W <- lapply(lgs, function(l) {
  lapply(times, function(t) {
    w <- rasterise_week(l, t, pft = pft_sel)
    # recode PFT indices of this run into the common list
    w$canopy_pft[] <- match(l$pft[w$canopy_pft], pfts)
    w
  })
})
canopy_freq <- tabulate(unlist(lapply(W, function(ww) lapply(ww, function(w) w$canopy_pft[!is.na(w$canopy_pft)]))),
                        nbins = length(pfts))
top3 <- order(canopy_freq, decreasing = TRUE)[1:3]
qmax <- function(f) max(1, ceiling(max(sapply(W, function(ww) sapply(ww, function(w) max(f(w)))))))
max_above <- qmax(function(w) w$above)
max_rich  <- qmax(function(w) w$richness)
has_seeds <- !is.null(W$control[[1]]$seeds)
max_seed  <- if (has_seeds) qmax(function(w) w$seeds) else 1

# ---- time series of the PFT --------------------------------------------------
ts <- pt[PFT == pft_sel, .(Time, Inds, run)]
ts_cols <- c(control = cat3[1], treatment = cat3[2])
draw_series <- function(t_now) {
  par(mar = c(3, 4.2, 1.8, 1.5))
  yl <- c(0, max(ts$Inds, 1) * 1.05); xl <- c(0, max(pt$Time) / 30)
  plot.new(); plot.window(xl, yl, xaxs = "i", yaxs = "i")
  rect(herb[1] - 1, yl[1], herb[2], yl[2], col = "#f0efea", border = NA)
  text((herb[1] - 1 + herb[2]) / 2, yl[2] * 0.93, "herbicide years", col = ink2, cex = 0.8)
  abline(h = pretty(yl), col = "#e9e8e2", lwd = 0.8)
  for (r in names(ts_cols)) {
    s <- ts[run == r]
    lines(s$Time / 30, s$Inds, col = ts_cols[[r]], lwd = 2)
  }
  abline(v = t_now / 30, col = ink, lwd = 1)
  axis(1, at = pretty(xl), col = muted, col.axis = ink2, cex.axis = 0.8, lwd = 0.6)
  axis(2, at = pretty(yl), col = muted, col.axis = ink2, cex.axis = 0.8, las = 1, lwd = 0.6)
  mtext("years since the start of the run", side = 1, line = 2, cex = 0.75, col = ink2)
  mtext("living plants", side = 2, line = 3, cex = 0.75, col = ink2)
  mtext(paste("Living plants of", pretty_pft(pft_sel)), side = 3, line = 0.4, adj = 0,
        cex = 0.95, font = 2, col = ink)
  # line key so that identity is not colour alone
  legend("topright", legend = names(ts_cols), col = ts_cols, lwd = 2, horiz = TRUE, bty = "n",
         inset = c(0, -0.2), xpd = NA, cex = 0.85, text.col = ink, seg.len = 1.6)
}

layers <- list(
  list("Above-ground ZOI", function(w) count_cols(w$above, blue, max_above)),
  list("Canopy species",   function(w) canopy_cols(w$canopy_pft, top3)),
  list("Local richness",   function(w) count_cols(w$richness, blue, max_rich)),
  list(paste("Seeds of", pretty_pft(pft_sel)), function(w) count_cols(w$seeds, orange, max_seed, log = TRUE)))
if (!has_seeds) layers <- layers[1:3]
L <- length(layers)
legend_of <- function(k, ylim = c(-0.9, 1.05)) {
  nm <- layers[[k]][[1]]
  if (nm == "Canopy species") cat_legend(c(pretty_pft(pfts[top3]), "other PFTs", "no plant"),
                                         c(cat3, other, bare), cex = 0.8)
  else if (nm == "Above-ground ZOI") ramp_legend(blue, 1, max_above, "plants per cell", ylim = ylim)
  else if (nm == "Local richness") ramp_legend(blue, 1, max_rich, "PFTs per cell", ylim = ylim)
  else ramp_legend(orange, 1, max_seed, "seeds per cell (log)", log = TRUE, ylim = ylim)
}
row_label <- function(lab) {
  par(mar = c(0, 0, 0, 0)); plot.new()
  text(0.5, 0.5, lab, srt = 90, cex = 1.15, font = 2, col = ink)
}
n_alive <- function(r, t) {
  p <- lgs[[r]]$plants; sum(p$Time == t & p$dead == 0)
}

draw_frame <- function(i) {
  t <- times[i]
  nr <- 1 + L                                        # label column + maps
  m <- rbind(rep(1, nr),
             c(2, 3:(2 + L)),
             c(3 + L, (4 + L):(3 + 2 * L)),
             c(0, (4 + 2 * L):(3 + 3 * L)),
             rep(4 + 3 * L, nr))
  layout(m, widths = c(0.22, rep(1, L)), heights = c(0.5, 4, 4, 0.9, 2.3))
  par(bg = surface, family = "sans")
  par(mar = c(0, 0.5, 0, 0)); plot.new()
  ph <- phase_label(year_of(t), herb)
  text(0, 0.55, sprintf("IBC-grass, %d x %d cm, %d PFTs   Year %d, week %2d (%s)   |   living plants: control %s, treatment %s",
                        N, N, length(pfts), year_of(t), week_of(t), ph,
                        format(n_alive("control", t), big.mark = " "),
                        format(n_alive("treatment", t), big.mark = " ")),
       adj = 0, cex = 1.1, col = ink, font = 2)
  for (r in names(W)) {
    row_label(if (r == "control") "Control" else "Treatment")
    for (k in seq_len(L)) draw_map(layers[[k]][[2]](W[[r]][[i]]), layers[[k]][[1]], cex = 0.9)
  }
  for (k in seq_len(L)) legend_of(k)
  draw_series(t)
}

message("drawing ", length(times), " frames")
files <- file.path(out_dir, "frames_compare", sprintf("frame_%05d.png", times))
for (i in seq_along(times)) {
  png(files[i], width = 1500, height = 1140, res = 110, bg = surface)
  draw_frame(i); invisible(dev.off())
}
write_movie(files, out_dir, "grid_compare", fps)

# ---- snapshots: (layer x run) rows x five dates ------------------------------
yrs <- snapshot_years(max(year_of(times)), herb)
pick <- sapply(yrs, function(y) times[which.min(abs(times - ((y - 1) * 30 + 15)))])
rows <- expand.grid(run = names(W), k = seq_len(L), stringsAsFactors = FALSE)
png(file.path(out_dir, "grid_compare_snapshots.png"), width = 280 * length(pick) + 260,
    height = 280 * nrow(rows) + 170, res = 110, bg = surface)
nmap <- nrow(rows) * length(pick)
lm <- cbind(matrix(seq_len(nmap), nrow(rows), byrow = TRUE),
            nmap + rep(seq_len(L), each = 2))
layout(lm, widths = c(rep(1, length(pick)), 0.95))
par(bg = surface, oma = c(0, 0, 5, 0))
for (j in seq_len(nrow(rows))) for (c in seq_along(pick)) {
  i <- match(pick[c], times)
  r <- rows$run[j]; k <- rows$k[j]
  draw_map(layers[[k]][[2]](W[[r]][[i]]),
           if (c == 1) paste0(layers[[k]][[1]], ", ", r) else "", cex = 0.8)
  if (j == 1) {
    mtext(sprintf("year %d, week %d", year_of(pick[c]), week_of(pick[c])),
          side = 3, line = 2.9, cex = 0.85, col = ink2)
    mtext(phase_label(year_of(pick[c]), herb), side = 3, line = 1.9, cex = 0.75, col = muted)
  }
}
for (k in seq_len(L)) legend_of(k, ylim = c(-4, 5))
mtext(sprintf("IBC-grass grid, %d x %d cm, %d PFTs: control and treatment (herbicide years %d-%d)",
              N, N, length(pfts), herb[1], herb[2]),
      outer = TRUE, side = 3, line = 3.4, adj = 0.01, cex = 1.1, font = 2, col = ink)
invisible(dev.off())
message("written: ", paste(list.files(out_dir, pattern = "^grid_compare.*\\.(gif|mp4|png)$"), collapse = ", "))
