# Habitat-constrained (non-random) communities of the BE2TH biomes (Task 2, CT/PLANTS/2025/36).
# Used by run_4.4_stressor_effects.R (COMMUNITY=habitat) and appendix-belowres/01_cooccurrence.R.
#
# Each species has an expert fuzzy membership to 10 ecological groups of arable land and field
# margins (BE2TH_ecogroups.txt; draft, no plot data). A field-margin type (template of groups)
# is drawn among the types with at least MIN_CORE core species in the biome, then the species
# are drawn without replacement with probability cos(profile, template)^K.
# Crops (flag CROP) have no ecological group: a community gets one crop with probability
# HAB_P_CROP (crop volunteer from the adjacent field), drawn uniformly among the crops of the pool.
# v2 (14 Dec 2026), after the review by gemini-3.1-pro-preview: RUP split into DAU and NIT, crops
# out of the groups, margin templates with segetal groups capped at 0.5, nitrophilous margin added.

HAB_GROUPS <- c("CAL", "ACI", "HOE", "RUA", "DAU", "NIT", "MES", "DRY", "MED", "WET")
HAB_GROUP_NAMES <- c(CAL = "basiphilous segetal", ACI = "acidophilous segetal", HOE = "root-crop nitrophilous",
                     RUA = "annual ruderal", DAU = "dry-mesic perennial ruderal", NIT = "nitrophilous tall herb",
                     MES = "mesic grassland", DRY = "dry grassland", MED = "Mediterranean annual", WET = "wet ground")
# Off-field margins are not ploughed: perennial groups lead, segetal groups (CAL, ACI, HOE) are
# spill-over from the field and weigh at most 0.5.
HAB_TEMPLATES <- list(
  "margin of cereal field, base-rich" = c(DAU = 1, CAL = .5, MES = .4),
  "margin of cereal field, acid"      = c(MES = 1, ACI = .5, DAU = .3),
  "grassy margin"                     = c(MES = 1, DAU = .5, NIT = .3),
  "nitrophilous tall-herb margin"     = c(NIT = 1, HOE = .4, WET = .2),
  "dry margin"                        = c(DRY = 1, DAU = .5, CAL = .3, RUA = .2),
  "Mediterranean margin"              = c(MED = 1, DAU = .4, CAL = .4, RUA = .3),
  "moist margin"                      = c(WET = 1, MES = .5, NIT = .4)
)
HAB_K <- 4         # sharpness of the draw
HAB_MIN_CORE <- 6  # minimal number of core species (cos >= 0.6) to use a type in a biome (10 in v1)
HAB_P_CROP <- 0.2  # probability that a community contains one crop (volunteer); to be discussed
HAB_EPS <- 1e-6    # background weight of the wild species, so that a draw never runs out of species

# species x group membership matrix (rows named by the BE2TH species name); crops have a row
# of zeros and attribute "crop" TRUE
read_memberships <- function(file = file.path(Sys.getenv("IBC_ROOT", "."), "Input-EFSA", "data", "BE2TH_ecogroups.txt")) {
  lines <- grep("^#|^\\s*$", readLines(file), value = TRUE, invert = TRUE)
  sp <- sub(";.*", "", lines); memb <- sub("^[^;]*;", "", lines)
  M <- matrix(0, length(lines), length(HAB_GROUPS), dimnames = list(sp, HAB_GROUPS))
  crop <- setNames(memb == "CROP", sp)
  for (i in which(!crop)) for (tok in strsplit(memb[i], " ")[[1]]) {
    g <- substr(tok, 1, 3); stopifnot(g %in% HAB_GROUPS)
    M[i, g] <- as.numeric(sub("^\\.", "0.", substring(tok, 4)))
  }
  stopifnot(!anyDuplicated(sp), all(rowSums(M[!crop, , drop = FALSE]) > 0))
  attr(M, "crop") <- crop
  M
}

hab_template_vec <- function(t) { v <- setNames(rep(0, length(HAB_GROUPS)), HAB_GROUPS); v[names(t)] <- t; v }

hab_is_crop <- function(M, sp) unname(attr(M, "crop")[sp])

# draw weight of each species of sp for template t (0 for crops)
hab_weights <- function(M, sp, t) {
  A <- M[sp, , drop = FALSE]; v <- hab_template_vec(t)
  w <- pmax(as.vector(A %*% v) / (sqrt(rowSums(A^2)) * sqrt(sum(v^2))), 0)^HAB_K
  w <- w + HAB_EPS
  w[hab_is_crop(M, sp)] <- 0
  w
}

# number of core species of each template among sp
hab_core <- function(M, sp) sapply(HAB_TEMPLATES, function(t) sum(hab_weights(M, sp, t) >= 0.6^HAB_K + HAB_EPS))

# one community: indices into sp and the template drawn (uses the current RNG state)
draw_habitat_community <- function(M, sp, n) {
  stopifnot(all(sp %in% rownames(M)))
  ok <- names(which(hab_core(M, sp) >= HAB_MIN_CORE))
  tn <- ok[sample.int(length(ok), 1)]
  crops <- which(hab_is_crop(M, sp))
  n_crop <- if (length(crops) > 0) rbinom(1, 1, HAB_P_CROP) else 0L
  i_crop <- crops[sample.int(length(crops), n_crop)]
  w <- hab_weights(M, sp, HAB_TEMPLATES[[tn]])
  i_wild <- sample.int(length(sp), n - n_crop, prob = w)
  list(index = c(i_wild, i_crop), template = tn)
}
