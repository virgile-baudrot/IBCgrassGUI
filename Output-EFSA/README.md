# Output-EFSA

Outputs of the IBC-grass simulations made for EFSA: simulation results and figures.
The scripts that make them are in `Input-EFSA/`, in folders with the same names (run them from the repository root).

In every folder, `0_figures/` holds the figures and tables. The other subfolders hold the simulation results.

## Simulation results

A run folder is `<biome>/<MC>/` (for example `ALP_I1/MC01/`). It contains:

- `Grd.csv.gz`: the community, every week (biomass, individuals, diversity).
- `Pt.csv.gz`: each plant functional type (PFT), every week.
- `runs.csv`: the list of runs (stressor, level, seed).
- `community.csv`: the 20 PFTs of the community and their sensitivity (only in §4.4 and the appendix).
- `provenance.json`: the settings and the version of the model.

The 9 biomes are ALP, ATL, BLS, BOR, CON, MAC, MED, PAN and STE (`_I1` is the initial size).
`MC01` to `MC10` are the 10 communities drawn in each biome.

## `report/`: the figures of the report

| Folder | Section | What is in it |
|---|---|---|
| `1_runtime/` | §1 | Run time against grid size (figures only). |
| `be2th_species/` | §4 | The species of the BE2TH pools: co-occurrence between biomes, correlation, species and PFTs. Script: `Input-EFSA/report/be2th_species/BE2TH_explore.R`. |
| `4.1_single_species/` | §4.1 | One species alone. `stressors/`: the 6 stressors. `variability/`: the replicates. |
| `4.2_control/` | §4.2 | Controls (no herbicide), 9 biomes. Per biome, 4 initial community sizes: `full` (the whole pool of the biome), `s50`, `s25` and `s10` (50, 25 and 10 species drawn at random), 5 replicates each. |
| `4.3_control_design/` | §4.3 | Biome BOR only. The runs are the grid sizes, from 10 x 10 (`g010`) to 350 x 350 (`g350`). The figures are those of §4.3.1 (whole pool) and §4.3.2 (grid size). |
| `4.4_stressor_effects/` | §4.4 | 6 stressors x 9 SSD levels (z01 to z09) on 90 communities (9 biomes x 10). |

Subfolders of `4.4_stressor_effects/0_figures/`:

- `ssd/`: the sensitivity (SSD) of each community.
- `weekly/`, `yearly_mean/`: the effects with weekly values and with yearly means.
- `supplementary/`: other figures.

## `appendix-belowres/`: appendix on below-ground resources

The same simulations as §4.4, with less below-ground resources (soil nutrients).
In the folder name, `b090` is a resource level of 90 (as in §4.4), and `b060` and `b040` are lower levels.

| Folder | Communities | Resources |
|---|---|---|
| `random_b090/` | random, the same as §4.4 | 90. Link to `report/4.4_stressor_effects/`, no copy. |
| `random_b060/`, `random_b040/` | random, the same as §4.4 | 60 and 40 |
| `habitat_b090/`, `habitat_b060/`, `habitat_b040/` | drawn by habitat | 90, 60 and 40 |

Random communities: species drawn at random from the pool of the biome.
Habitat communities: species drawn from the species that live in the same habitat.
At every level, the communities and the seeds are the same, so only the resources change.

`0_figures/`:

- `random/` and `habitat/`: the comparison of the 3 levels (`fig_task2_*`).
    - `par_b090/`, `par_b060/`, `par_b040/`: the effects on the most sensitive PFTs (PaR) at each level, the same figures as `fig_4.4_par_*_pooled` of §4.4. Their `supplementary/` subfolders hold the other PaR figures.
    - `ssd/`: the sensitivity of each community. In `random/`, it is a link to the §4.4 figures (same communities).
- `cooccurrence/`: the species that grow together, used to draw the habitat communities.

The `random/par_b090/` figures are the §4.4 figures.

## `setac2027/`

Figures of the abstract for SETAC Europe 2027.

## Not in the repository

- `new_runs/`: new runs go here by default.
- `_logs/`: logs of the cloud jobs.
- `_fetch/`: downloads from the cloud before they are moved.
