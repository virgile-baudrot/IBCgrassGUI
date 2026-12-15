# Input-EFSA

Scripts and input data of the IBC-grass simulations made for EFSA. The folders `report/`,
`appendix-belowres/` and `setac2027/` have the same names as the folders of `Output-EFSA/`:
a script writes into the folder of `Output-EFSA/` with the same name.
Run every script from the repository root, for example
`Rscript Input-EFSA/report/1_runtime/runtime.R`. The arguments and default paths of a script
are given at its top.

## Folders

| Folder | What is in it |
|---|---|
| `data/` | `BE2TH_traits.csv`: the BE2TH trait data base. `BE2TH_lifespan.csv` and `BE2TH_cleaned.csv`: made by `prepare/`. `BE2TH_ecogroups.txt`: ecological groups of each species (habitat communities). |
| `prepare/` | `01_life_span.R` (life span -> `MaxAge`), then `02_clean_traits.R` (the species pool used by the model). |
| `lib/` | Functions used by the other scripts. `simulation.R`: settings and call of the model. `analysis.R`: reading and analysis of the outputs. `habitat_communities.R`: habitat communities. |
| `run/` | The simulations: `run_4.1_single_species.R`, `run_4.3_control_design.R` (§4.2 and §4.3), `run_4.4_stressor_effects.R` (§4.4 and the appendix). New runs go to `Output-EFSA/new_runs/`. |
| `scaleway/` | Docker image and scripts to run the simulations on Scaleway (see `scaleway/README.md`). |
| `report/` | The figures and tables of the report, one folder per section. |
| `appendix-belowres/` | The appendix on below-ground resources. |
| `setac2027/` | The figures of the SETAC Europe 2027 abstract. |

## Order of the scripts

In a folder, the number at the start of a file name gives the order.

1. `report/1_runtime/runtime.R`, `report/be2th_species/BE2TH_explore.R`,
   `report/4.1_single_species/*.R`, `report/4.2_control/control_dominance.R`,
   `report/4.3_control_design/01` to `03`: any order.
2. `report/4.4_stressor_effects/`:
   - `01_effects.R`: the tables `effects_*.csv`;
   - `02_ssd.R` to `08_yearly_mean.R` (`03_composition.R` for the levels z05 and z09);
   - `../../setac2027/figures.R`: also writes `species_herbyears_z05.csv`;
   - `09_report_figures.R`: the figures of the report, from the tables above.
3. `appendix-belowres/01_cooccurrence.R`, then `02_compare.R`
   (`COMMUNITY=random`, then `COMMUNITY=habitat`). The PaR figures of each resource level are made by
   `report/4.4_stressor_effects/06_par.R` and `09_report_figures.R` (`PAR_ONLY=1`) on the folder of
   the level.
