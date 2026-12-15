# Drawing helpers shared by ibc_grid_animation.R and ibc_grid_compare.R
# (base graphics, reference palette of the dataviz method, light surface).

surface <- "#fcfcfb"; ink <- "#0b0b0b"; ink2 <- "#52514e"; muted <- "#898781"
bare    <- "#e1e0d9"                                  # no plant over the cell
# ramps start one step darker than the palest so that "1" stands out from bare ground
blue    <- c("#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b")
orange  <- colorRampPalette(c("#f6b99d", "#eb6834", "#b8461b", "#6e2508"))(6)
cat3    <- c("#2a78d6", "#eb6834", "#1baf7a")          # validated all-pairs (3 slots)
other   <- "#898781"

# count layer: 0 -> bare, 1..max -> ramp (binned into the ramp steps)
count_cols <- function(m, ramp, mx, log = FALSE) {
  v <- as.vector(m)
  v1 <- pmax(v, 1)                       # 0 cells are painted `bare` below
  k <- if (log) log10(v1) / log10(max(mx, 2)) else (v1 - 1) / max(mx - 1, 1)
  idx <- pmin(length(ramp), 1 + floor(k * length(ramp) * 0.9999))
  matrix(ifelse(v > 0, ramp[idx], bare), nrow(m), ncol(m))
}
# canopy layer: the `top` PFT codes get cat3, the others `other`, NA bare
canopy_cols <- function(cp, top) {
  matrix(ifelse(is.na(cp), bare, ifelse(cp %in% top, cat3[match(cp, top)], other)), nrow(cp), ncol(cp))
}
draw_map <- function(colmat, title, cex = 0.95) {
  N <- nrow(colmat)
  par(mar = c(0.3, 0.3, 2.2, 0.3))
  plot.new(); plot.window(c(0, N), c(0, N), asp = 1, xaxs = "i", yaxs = "i")
  # rasterImage wants rows = y from the top
  rasterImage(as.raster(t(colmat)[N:1, ]), 0, 0, N, N, interpolate = FALSE)
  rect(0, 0, N, N, border = muted, lwd = 0.5)
  mtext(title, side = 3, line = 0.6, adj = 0, cex = cex, col = ink, font = 2)
}
ramp_legend <- function(ramp, lo, hi, unit, log = FALSE, ylim = c(-0.9, 1.05)) {
  par(mar = c(0.2, 2, 0.2, 2))
  plot.new(); plot.window(c(0, length(ramp) + 1), ylim, xaxs = "i", yaxs = "i")
  rect(0, 0.35, 1, 1, col = bare, border = NA)
  rect(seq_along(ramp), 0.35, seq_along(ramp) + 1, 1, col = ramp, border = surface, lwd = 2)
  hi_lab <- if (log) format(hi, big.mark = " ") else hi
  text(c(0.5, 1.5, length(ramp) + 0.5), 0.05,
       c("0", if (log) "1" else lo, hi_lab), col = ink2, cex = 0.8)
  text((length(ramp) + 1) / 2, -0.45, unit, cex = 0.8, col = muted, xpd = NA)
}
cat_legend <- function(labs, cols, cex = 0.95) {
  par(mar = c(0.2, 0.5, 0.2, 0.5))
  plot.new(); plot.window(c(0, 1), c(0, length(labs)))
  y <- rev(seq_along(labs)) - 0.5
  rect(0.01, y - 0.32, 0.07, y + 0.32, col = cols, border = NA)
  text(0.1, y, labs, adj = 0, cex = cex, col = ink)
}
pretty_pft <- function(x) sub("_aggr$", " agg.", gsub("_", " ", x))

# year and week of model time t (30 weeks per year)
year_of <- function(t) (t - 1) %/% 30 + 1
week_of <- function(t) (t - 1) %% 30 + 1

# herbicide years "6-15" -> c(6, 15); "" or NULL -> NULL
parse_herb_years <- function(x) {
  if (is.null(x) || !nzchar(x)) return(NULL)
  v <- as.integer(strsplit(x, "-", fixed = TRUE)[[1]])
  if (length(v) == 1) v <- c(v, v)
  stopifnot(length(v) == 2, !anyNA(v), v[1] <= v[2])
  v
}
# phase of year y: "before herbicide", "herbicide year k/n", "recovery year k"
phase_label <- function(y, herb) {
  if (is.null(herb)) return("")
  if (y < herb[1]) "before herbicide"
  else if (y <= herb[2]) sprintf("herbicide year %d of %d", y - herb[1] + 1, diff(herb) + 1)
  else sprintf("recovery year %d", y - herb[2])
}
# years of the snapshot figures: evenly spaced, or around the herbicide years
snapshot_years <- function(last_year, herb = NULL) {
  if (is.null(herb)) return(unique(round(seq(1, last_year, length.out = 5))))
  unique(pmin(last_year, c(herb[1] - 1, herb[1] + 1, round(mean(herb)), herb[2], last_year)))
}

# GIF (900 px wide) and MP4 from PNG frames; ffmpeg streams the frames
# (ImageMagick hits its memory limits on long runs), magick is the fallback.
# The MP4 has every frame; the GIF at most max_gif frames, to keep it small.
write_movie <- function(files, out_dir, name, fps, max_gif = 150) {
  gif_file <- file.path(out_dir, paste0(name, ".gif"))
  glob <- file.path(dirname(files[1]), "frame_*.png")
  if (nzchar(Sys.which("ffmpeg"))) {
    ff <- function(...) system2("ffmpeg", c("-y", "-loglevel", "error", "-framerate", fps,
                                            "-pattern_type", "glob", "-i", shQuote(glob), ...))
    # the GIF keeps at most max_gif frames (every k-th frame, same duration)
    k <- max(1, ceiling(length(files) / max_gif))
    ff("-vf", shQuote(paste0(if (k > 1) sprintf("select=not(mod(n\\,%d)),setpts=N/(%g*TB),", k, fps / k) else "",
                             "scale=900:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=96[p];[b][p]paletteuse=dither=none")),
       "-r", fps / k, shQuote(gif_file))
    ff("-vf", shQuote("scale=trunc(iw/2)*2:trunc(ih/2)*2,format=yuv420p"), "-c:v", "libx264",
       "-crf", "26", shQuote(file.path(out_dir, paste0(name, ".mp4"))))
  } else {
    gif <- magick::image_join(lapply(files, function(f)
      magick::image_quantize(magick::image_scale(magick::image_read(f), "900"), max = 128, dither = FALSE)))
    magick::image_write(magick::image_animate(gif, delay = max(1, round(100 / fps)), optimize = TRUE), gif_file)
  }
}
