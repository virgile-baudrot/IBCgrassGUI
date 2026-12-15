# Rebuild the IBC-grass grid as rasters from the plant log of a run.
#
# The model writes the log when it is called with the optional 21st argument
# LogEvery > 0 (and the 22nd LogSeeds for the seed bank), see the README:
#   Plants_<RunID>.txt  one line per plant and logged week
#   ZOI_<RunID>.txt     cell offsets in the order used by CGrid::CoverCells()
#   Seeds_<RunID>.txt   seed bank (LogSeeds = 1: per cell and PFT, 2: total per cell)
#
# A plant covers above ground the first nAbove cells of ZOI_ around its stem
# cell (x, y), and below ground the first nBelow cells, on a torus. This is the
# rule of CoverCells(), so the rebuilt layers are those the model used in that
# week (checked cell by cell against the model's own lists).
#
# Layers of rasterise_week():
#   stems     1 in the cell holding the stem of a living plant
#   stem_pft  index (in lg$pft) of the PFT of that plant, NA elsewhere
#   above     number of plants (alive and dead) covering the cell above ground
#   below     number of living plants covering the cell below ground
#   richness  number of PFTs (living plants) covering the cell above ground
#   canopy_pft index (in lg$pft) of the PFT with the largest shoot over the cell
#   seeds     number of seeds in the cell (if the seed bank was logged)
#   above_pft / below_pft  cover by the PFT(s) given in `pft`
# Matrices are [x + 1, y + 1] (model coordinates start at 0). Cells are 1 cm.
#
# Usage, from the repository root:
#   source("Model-files/tools/ibc_rasters.R")
#   lg <- read_cell_log("path/to/run_dir")             # reads *_<RunID>.txt
#   unique(lg$plants$Time)                              # logged weeks
#   w  <- rasterise_week(lg, Time = 301)                # list of matrices
#   image(w$above)
#   r  <- as_spatraster(lg, times = unique(lg$plants$Time)[1:10], layer = "above")
#   terra::writeCDF(r, "above.nc")                      # or writeRaster(r, "above.tif")

suppressPackageStartupMessages(library(data.table))

#' Read the log files of one run.
#' @param dir run directory
#' @param id  RunID (part after "Plants_"), e.g. "_type_control_Scenario_1_MCrun_1".
#'            NULL takes the only Plants_*.txt of the directory.
read_cell_log <- function(dir, id = NULL) {
  if (is.null(id)) {
    f <- list.files(dir, pattern = "^Plants_.*\\.txt$")
    if (length(f) != 1) stop("give `id`: ", length(f), " Plants_ files in ", dir)
    id <- sub("^Plants_(.*)\\.txt$", "\\1", f)
  }
  fp <- file.path(dir, paste0(c("Plants_", "ZOI_", "Seeds_"), id, ".txt"))
  plants <- fread(fp[1], sep = "\t")
  zoi    <- fread(fp[2], sep = "\t")
  seeds  <- if (file.exists(fp[3])) fread(fp[3], sep = "\t") else NULL
  N <- as.integer(round(sqrt(nrow(zoi))))
  if (N * N != nrow(zoi)) stop("ZOI file is not N x N")
  pft <- sort(unique(c(plants$PFT, if (!is.null(seeds)) setdiff(seeds$PFT, "all"))))
  list(plants = plants, zoi = zoi, seeds = seeds, N = N, pft = pft, id = id)
}

# linear indices (1-based, column-major on an N x N matrix [x+1, y+1]) of the
# first n[i] ZOI cells around each stem (x[i], y[i]); returns index and owner
zoi_cells <- function(x, y, n, zoi, N) {
  keep <- n > 0
  x <- x[keep]; y <- y[keep]; n <- n[keep]
  if (!length(n)) return(list(cell = integer(0), owner = integer(0)))
  owner <- rep(which(keep), n)
  rank  <- sequence(n)                       # 1..n for each plant
  cx <- (rep(x, n) + zoi$dx[rank]) %% N
  cy <- (rep(y, n) + zoi$dy[rank]) %% N
  list(cell = cx + cy * N + 1L, owner = owner)
}

count_cells <- function(cells, N) {
  m <- matrix(0L, N, N)
  if (length(cells)) {
    t <- tabulate(cells, nbins = N * N)
    m[] <- t
  }
  m
}

#' Rasters of one logged week.
#' @param pft optional PFT name(s): adds above_pft and below_pft for these PFTs
rasterise_week <- function(lg, Time, pft = NULL) {
  N <- lg$N
  # logical vectors are computed outside `[`: inside a data.table `[`, a name
  # such as Time would be read as the column, not as the argument
  sel_p <- lg$plants$Time == Time
  p <- lg$plants[sel_p]
  sel_s <- if (!is.null(lg$seeds)) lg$seeds$Time == Time else logical(0)
  if (!nrow(p) && !any(sel_s)) stop("week ", Time, " was not logged")
  out <- list()
  alive <- p[p$dead == 0]
  out$stems <- matrix(0L, N, N)
  out$stems[alive$x + alive$y * N + 1L] <- 1L
  out$stem_pft <- matrix(NA_integer_, N, N)
  out$stem_pft[alive$x + alive$y * N + 1L] <- match(alive$PFT, lg$pft)
  a <- zoi_cells(p$x, p$y, p$nAbove, lg$zoi, N)
  b <- zoi_cells(p$x, p$y, p$nBelow, lg$zoi, N)
  out$above <- count_cells(a$cell, N)
  out$below <- count_cells(b$cell, N)
  # living plants only: number of PFTs covering the cell above ground, and the
  # PFT of the largest shoot covering it (the species on top of the canopy)
  out$richness <- matrix(0L, N, N)
  out$canopy_pft <- matrix(NA_integer_, N, N)
  live <- p$dead[a$owner] == 0
  if (any(live)) {
    pa <- data.table(cell = a$cell[live], pft = match(p$PFT[a$owner[live]], lg$pft),
                     m = p$mshoot[a$owner[live]])
    u <- unique(pa, by = c("cell", "pft"))
    out$richness <- count_cells(u$cell, N)
    setorderv(pa, c("cell", "m"), c(1L, -1L))
    first <- !duplicated(pa$cell)
    out$canopy_pft[pa$cell[first]] <- pa$pft[first]
  }
  if (!is.null(pft)) {
    sel <- p$PFT %in% pft
    out$above_pft <- count_cells(a$cell[sel[a$owner]], N)
    out$below_pft <- count_cells(b$cell[sel[b$owner]], N)
  }
  if (!is.null(lg$seeds)) {
    s <- lg$seeds[sel_s]
    if (!is.null(pft) && !all(s$PFT == "all")) {
      keep <- s$PFT %in% pft
      s <- s[keep]
    }
    out$seeds <- matrix(0L, N, N)
    if (nrow(s)) {
      agg <- s[, .(n = sum(n)), by = .(x, y)]
      out$seeds[agg$x + agg$y * N + 1L] <- as.integer(agg$n)
    }
  }
  out
}

#' One layer over several weeks, as a terra SpatRaster (one band per week).
#' Rows of the raster are y (top row y = 0), columns are x; extent in cm.
as_spatraster <- function(lg, times, layer = "above", pft = NULL) {
  if (!requireNamespace("terra", quietly = TRUE)) stop("install the terra package")
  N <- lg$N
  bands <- lapply(times, function(t) {
    m <- rasterise_week(lg, t, pft = pft)[[layer]]
    terra::rast(t(m), extent = terra::ext(0, N, 0, N))
  })
  r <- terra::rast(bands)
  names(r) <- paste0(layer, "_T", times)
  terra::time(r) <- as.integer(times)
  r
}
