# BE2TH species pool cleaned for the model: data/BE2TH_traits.csv -> data/BE2TH_cleaned.csv
#   Rscript Input-EFSA/prepare/02_clean_traits.R      (run prepare/01_life_span.R first)
# Removes the species with unknown clonal status, with a missing trait passed to the model, and trees.
dBE2TH_full <- read.csv("Input-EFSA/data/BE2TH_traits.csv", header=TRUE, sep=",", stringsAsFactors=FALSE)
dBE2TH_full <- dBE2TH_full[!dBE2TH_full$Clonal %in% c("unknown", ""), ] # "" is a missing clonal status
# life span -> MaxAge (see prepare/01_life_span.R)
dLifeSpan <- read.csv("Input-EFSA/data/BE2TH_lifespan.csv", stringsAsFactors=FALSE)
dBE2TH_full$MaxAge <- dLifeSpan$MaxAge[match(dBE2TH_full$Species, dLifeSpan$Species)]
# remove species with NA in any trait passed to the model (see build_Fieldedge_BE2TH)
trait_cols <- c("LMR", "MaxMass..mg.", "mSeed..mg.", "Dist..m.", "Gmax", "SLA.comb.", "Memo..weeks.",
                "Clonal", "meanSpacerLength..cm.", "sdSpacerLength..cm.", "Resshare", "MaxAge")
dBE2TH_full <- dBE2TH_full[complete.cases(dBE2TH_full[, trait_cols]), ]
dBE2TH_full <- dBE2TH_full[dBE2TH_full$Note != "Tree", ] # remove Trees
write.csv(dBE2TH_full, file="Input-EFSA/data/BE2TH_cleaned.csv", row.names=FALSE)

# select biogeography
# "STE_I1", "ANA_I1", "BLS_I1", "ALP_I1", "ATL_I1", "BOR_I1", "CON_I1", "PAN_I1", "MED_I1", "MAC_I1"
grBE2TH = c("STE_I1", "BLS_I1", "ALP_I1", "ATL_I1", "BOR_I1", "CON_I1", "PAN_I1", "MED_I1", "MAC_I1")
ls_dBE2TH <- setNames(
  lapply(grBE2TH, function(g) dBE2TH_full[dBE2TH_full[[g]] == 1, ]),
  grBE2TH
)
lapply(ls_dBE2TH, nrow) # check number of species per group

