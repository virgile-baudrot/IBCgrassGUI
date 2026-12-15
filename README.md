# IBCgrassGUI
Individual-based community model for grassland communities: version with herbicide impacts. Incl. graphical user interface

## About this fork (EFSA TASK 5-8 report)

This repository is a fork of [JetteReeg/IBCgrassGUI](https://github.com/JetteReeg/IBCgrassGUI)
(last upstream commit `e0dd994`). It was made for the EFSA
report "Review of IBC grass model for Risk Assessment".

It contains the code used to
run the simulations of the report, the R scripts that draw its figures, the figures, and the
simulation outputs they are drawn from. The model itself is the one of Jette Reeg; the changes
listed below are small and are needed to run it in batch on Linux and to pair the runs.

### What was changed in the model (`Model-files/`)

| File | Change | Effect on the results |
|---|---|---|
| `GMHerbicideEffect.cpp` | Optional 19th argument: seed of the random number generator. It is used for `initLCG` and `srand`. Without it, the seed is the process ID and the time, as before. | A control run and its treatment runs can use the same seed (paired runs). |
| `GMHerbicideEffect.cpp`, `CGridEnvir.cpp`, `RunPara.*` | Optional 20th argument: a second seed, set again at the start of year Tinit+1. | Gives a "null run": a control that only differs from its paired control by the random stream after Tinit, as a treatment run does. It measures the effect of stochasticity alone. |
| `CTKmodel.cpp` | The application rate is read as a `double` instead of an `int`. | Before, rates below 1 were truncated to 0 and other rates were rounded down. Results with integer rates are unchanged. |
| `SPftTraits.cpp` | The PFT file reader stops with an error when a mandatory trait is missing or is not a number (e.g. `NA`). | Before, such values were read as 0, and `memory = 0` made the run loop without end. `overwintering` and `comp_power` stay optional. |
| `CGridEnvir.cpp` | The per-plant output buffer (`IndOutData`) is no longer filled. | It was never written to a file. Removing it saves memory and time. No output changes. |
| `Makefile` (new) | Builds the static command-line binary on Linux: `make -C Model-files`. | None. |
| `CGridEnvir.cpp` (`setCover`, `GetOutput`) | The cover of each PFT is computed in one pass over the cells, instead of one pass per PFT, and the seeds are counted without copying the PFT name. Same values, added in the same order. PFT names are kept everywhere (no number coding). | **None: `Pt_` and `Grd_` are byte-identical** to the previous binary (checked with `cmp` on control and treatment runs, 100 x 100 and 173 x 173). Runs are **2.3x faster at 100 x 100 and 2.8x faster at 173 x 173** (10 years, 88 species). See `Model-files/PERFORMANCE_AND_GRID_OUTPUT.md`. |
| `GMHerbicideEffect.cpp`, `RunPara.*`, `CGrid.*`, `CGridEnvir.cpp` | Optional 21st argument `LogEvery` and 22nd argument `LogSeeds`: plant and seed-bank log, to draw the grid as rasters after the run (see "Plant log and rasters" below). | None. The log draws no random number: `Pt_` and `Grd_` are byte-identical with and without it. |
| `Plant.*`, `CTDPlant.cpp` | Each plant gets a unique number `ID` (kept when a plant is turned into a herbicide plant), written in the plant log. | None. |

### Plant log and rasters (arguments 21 and 22)

```bash
# 18 usual arguments, then seed, Reseed (0 = none), LogEvery, LogSeeds
IBCgrassGUI 3 173 50 20 Fieldedge.txt 10 90 100 0 0 0 0 1 10 0 0 1 1  777 0  1 2
```

- `LogEvery` = n > 0 writes the plants every n weeks (weeks 1, 1+n, 1+2n, ... of the run; `Time` as in `Grd_`). 0 = no log.
- `LogSeeds` = 1 also writes the seed bank per cell and PFT, 2 the total per cell only, 0 nothing.
- The log is taken each logged week just after the resource competition (`DistribResource`): the zones of influence (ZOI) of the week are complete, the uptake is known and no plant has been removed yet. The seed bank is the one of that moment (before the dispersal of the week).

| File | Content |
|---|---|
| `Plants_<RunID>.txt` | One line per plant (alive and dead): `Time ID genet PFT x y dead age generation mshoot mroot mrepro Auptake Buptake stress nAbove nBelow`. `nAbove`/`nBelow` = number of cells covered above / below ground (0 below for dead plants). |
| `ZOI_<RunID>.txt` | Written once: the cell offsets `dx dy` in the order used by `CGrid::CoverCells()` (cells sorted by distance). |
| `Seeds_<RunID>.txt` | `Time x y PFT n` for the cells with seeds (`PFT` = `all` when `LogSeeds` = 2). |

A plant covers the first `nAbove` (above ground) or `nBelow` (below ground) cells of `ZOI_` around its stem cell, on a torus, exactly as in the model. `Model-files/tools/ibc_rasters.R` (R, `data.table`, optional `terra`) and `Model-files/tools/ibc_rasters.py` (Python, `numpy`) rebuild the layers of any logged week: stems, PFT of the stem, number of plants covering each cell above and below ground (all PFTs or chosen PFTs), and seeds. They export to `terra` (NetCDF/GeoTIFF) or `.npz`. Both were checked against the model's own cell lists: all cells match, in every logged week.

```r
source("Model-files/tools/ibc_rasters.R")
lg <- read_cell_log("path/to/run_dir")
w  <- rasterise_week(lg, Time = 301, pft = "Poa_pratensis_aggr")   # w$above, w$below, w$seeds, ...
r  <- as_spatraster(lg, times = unique(lg$plants$Time), layer = "above")
terra::writeCDF(r, "above.nc")
```

`Model-files/tools/ibc_grid_animation.R` draws, from the same log, an animation (GIF and MP4) and a figure of snapshots of six layers: above-ground ZOI, below-ground ZOI, canopy species (PFT with the largest shoot; the three most frequent PFTs and "other"), local richness (PFTs covering the cell), seed bank, and seeds of one PFT. Example (173 x 173, 10 years, 88 PFTs, log every 2 weeks; run 97 s, drawing about 1 min; outputs in `Model-files/tools/examples/grid_log/`):

```bash
cd run_dir    # holds Fieldedge.txt and HerbFact.txt
/path/to/Model-files/IBCgrassGUI 3 173 10 5 Fieldedge.txt 10 90 100 0 0 0 0 1 10 0 0 1 1 777 0 2 1
cd -
Rscript Model-files/tools/ibc_grid_animation.R run_dir out_dir [PFT for the seed map] [frames per second] [herbicide years]
```

With the herbicide years (for example `6-15`, that is Tinit+1 to Tinit+HerbDuration), each frame says "before herbicide", "herbicide year k of n" or "recovery year k", and the snapshot dates are taken around these years. `Model-files/tools/ibc_grid_compare.R` draws a control and a treatment run of the same seed side by side: above-ground ZOI, canopy species, local richness and seeds of one PFT, with one colour scale for both runs, and below them the number of living plants of that PFT in both runs (from `Pt_`). By default, the PFT is the one that loses the largest share of its plants in the treatment during the herbicide years. Example (BOR_I1 community of MC 1 in §4.4, 20 PFTs, survival stressor at level z09, 173 x 173, 20 years, herbicide years 6-15, log every 2 weeks; each run about 100 s, each drawing about 2 min and up to 4 GB of memory; set-up script and outputs in `Model-files/tools/examples/grid_log/herbicide/`):

```bash
Rscript Model-files/tools/examples/grid_log/herbicide/run_setup.R run_root   # writes run_root/control and run_root/treatment
# in each run directory: /path/to/Model-files/IBCgrassGUI $(cat args.txt)
Rscript Model-files/tools/ibc_grid_animation.R run_root/treatment out_dir Gnaphalium_uliginosum 8 6-15
Rscript Model-files/tools/ibc_grid_compare.R run_root/control run_root/treatment out_dir 6-15 [PFT] [frames per second]
```

The two runs are identical up to the end of year 5 (`Pt_`, `Plants_` and `Seeds_`; in `Grd_` only the five columns that repeat an end-of-run value differ, see R§5.2). The GIF keeps at most 150 frames; the MP4 keeps every logged week.

Sizes measured at 100 x 100, 10 years, 88 species, `LogEvery` = 1: `Plants_` 33 MB, `Seeds_` 43 MB (`LogSeeds` = 2) or 485 MB (`LogSeeds` = 1). They grow with the number of cells and of logged weeks: at 173 x 173 over 50 years, count about 0.5 GB for `Plants_` and 0.6 GB (totals) to 7 GB (per PFT) for `Seeds_`. Use `LogEvery` > 1 (e.g. 30 = once a year) or `LogSeeds` = 2 for long runs.

### What was added

- `Model-files/tools/ibc_rasters.R`, `ibc_rasters.py`: rebuild the grid as rasters from the plant log (see above).
- `Model-files/tools/ibc_grid_animation.R`, `Model-files/tools/examples/grid_log/`: animation and snapshots of the grid layers (see above).
- `Model-files/tools/ibc_grid_compare.R`, `ibc_draw.R`, `Model-files/tools/examples/grid_log/herbicide/`: control and treatment side by side, and the drawing functions shared by both scripts (see above).
- `Model-files/PERFORMANCE_AND_GRID_OUTPUT.md`: profile of the model, speed-up options (threads, GPU, Rust) and design of the plant log.
- `Input-EFSA/`: scripts and input data of the report, in folders that mirror `Output-EFSA/` (see [`Input-EFSA/README.md`](Input-EFSA/README.md)).
  - `data/`: the BE2TH trait data base and the species pool built from it; `prepare/`: the scripts that build it (life span mapped to the trait `MaxAge`, species with a missing trait removed).
  - `lib/`: functions shared by the scripts (settings and call of the model, analysis of the outputs, habitat communities).
  - `run/`: one run script per section of Chapter 4. Each run has its own directory, its seed and a `provenance*.json` file.
  - `report/`, `appendix-belowres/`, `setac2027/`: figures and tables, one folder per folder of `Output-EFSA/`.
  - `scaleway/`: Docker image and scripts used to run §4.3 and §4.4 on Scaleway Serverless Jobs.
- `Output-EFSA/`: the simulation outputs and the figures of the report, one folder per section, each with its runs and a `0_figures/` subfolder (the `0_` puts it first in the folder) (stored with Git LFS, see below).
- `Dockerfile`, `Dockerfile.vnc`, `start.sh`, `run_control.R`, `run_herbicide.R`: run the model without the GUI, or the GUI in a browser (see the end of this file).

### What was not changed

- The ecological processes of IBC-grass (growth, competition, seed production, dispersal, germination, mortality, grazing, trampling, cutting) and the herbicide effect model (dose-response and txt modes).
- The default parameters (`Model-files/RunParams.txt`, `Input-files/`) and the PFT definitions of the GUI.
- The graphical user interface (`R-files/`). Only the order of the loaded packages was changed, for Linux.
- When the optional arguments 19 to 22 are not given, the model runs as the upstream version, faster. The speed change gives the same outputs.

The bundled Windows R distribution (`R/`) and the R libraries (`Rlibraries/`) of the upstream
repository were removed. R and the packages are installed by the Dockerfiles instead.

### Simulation outputs and figures (`Output-EFSA/`, Git LFS)

The outputs are stored with [Git LFS](https://git-lfs.com) (about 6 GB). Install Git LFS
before cloning, or run `git lfs pull` after the clone. A short description of every folder is in
[`Output-EFSA/README.md`](Output-EFSA/README.md).

| Folder | Content | Read by (in `Input-EFSA/`) |
|---|---|---|
| `Output-EFSA/report/1_runtime/0_figures/` | §1, run time against grid size | `report/1_runtime/runtime.R` |
| `Output-EFSA/report/be2th_species/` | species of the BE2TH pools (co-occurrence between biomes, traits, species and PFTs) | `report/be2th_species/BE2TH_explore.R` |
| `Output-EFSA/report/4.1_single_species/` | §4.1, single species (stressors and variability) | `report/4.1_single_species/*.R` |
| `Output-EFSA/report/4.2_control/` | §4.2 and §4.3.1, control runs (9 biomes, 4 initial sizes, 5 replicates); the figures of §4.3.1 are in `4.3_control_design/0_figures/` | `report/4.2_control/`, `report/4.3_control_design/01`, `02`, `report/1_runtime/` |
| `Output-EFSA/report/4.3_control_design/` | §4.3.2, grid sizes 10 x 10 to 350 x 350 (Boreal pool); figures of §4.3.1 and §4.3.2 | `report/4.3_control_design/03`, `report/1_runtime/` |
| `Output-EFSA/report/4.4_stressor_effects/` | §4.4, stressor effects (9 biomes, 10 communities per biome, SSD levels z01 to z09), below-ground resources 90. `0_figures/`: figures of the report (`09`), `ssd/` (`02`), `weekly/` (`07`), `yearly_mean/` (`08`), `supplementary/` (`01`, `03` to `06`) | `report/4.4_stressor_effects/01` to `09`, `report/4.2_control/`, `setac2027/` |
| `Output-EFSA/appendix-belowres/random_b090` | link to `report/4.4_stressor_effects` (the same runs, not a copy) | `appendix-belowres/02_compare.R` |
| `Output-EFSA/appendix-belowres/random_b060`, `random_b040` | §4.4 design with below-ground resources 60 and 40: same communities, seeds and runs, only the resource changes | `appendix-belowres/02_compare.R` |
| `Output-EFSA/appendix-belowres/habitat_b090`, `habitat_b060`, `habitat_b040` | §4.4 design with habitat-constrained communities (field-margin types), below-ground resources 90, 60 and 40 | `appendix-belowres/02_compare.R` (`COMMUNITY=habitat`) |
| `Output-EFSA/appendix-belowres/0_figures/` | tables and figures of the appendix: `cooccurrence/` (`appendix-belowres/01`), `random/` and `habitat/` (`appendix-belowres/02`); in each, `par_b090/`, `par_b060/`, `par_b040/` (PaR over time, `report/4.4_stressor_effects/06`, then `09` with `PAR_ONLY=1`) and `ssd/` (`report/4.4_stressor_effects/02`; for `random/` a link to the §4.4 figures) | |
| `Output-EFSA/setac2027/` | figures for SETAC Europe 2027 | `setac2027/figures.R` |

Each run directory holds the `Grd.csv.gz` and `Pt.csv.gz` outputs of the model, `runs.csv` and a
`provenance*.json` file (date, commit, seed and settings of the run). The figures are drawn
from the repository root, for example:

```bash
Rscript Input-EFSA/report/4.4_stressor_effects/09_report_figures.R
```

To run the simulations again, build the model (`make -C Model-files`) and run the
`Input-EFSA/run/run_*.R` script of the section (new runs go to `Output-EFSA/new_runs/`, published runs are not overwritten). The full §4.4 design was run on Scaleway
(`Input-EFSA/scaleway/README.md`).

---

*The original README of Jette Reeg follows.*

## Author
Jette Reeg
### Authors of earlier versions of IBCgrass
Felix May, Ines Steinhauer, Katrin Koerner, Lina Weiss, Hans Pfestorf
## Short discription
The IBC-grass GUI was developed to facilitate the use of the plant community model IBC-grass for herbicide risk assessments of non-target terrestrial plant communities in Central Europe.  Users are able to run simulations for various plant communities, which may differ in their species composition, environmental parameter settings and herbicide settings. Several different outputs can be generated on population as well as on community level.
Detailed information on the model can be found in the ODD-protocol and GMP document. 
For support, please contact Jette Reeg (jreeg@uni-potsdam.de).

Licence  
This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or any later version.
This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with this program.  If not, see <http://www.gnu.org/licenses/>.

## Language
The IBCgrass model is written in C++(11) and needs to be compiled with g++.
The Graphical User Interface (GUI) is written in R using the packages RGtk2, RGtk2Extras, data.table, reshape2, foreach, doParallel, ggplot2 and ggthemes.

## Requirements

To run the IBCgrass GUI, following software need to be installed on the local machines:

GTK		The R package RGtk2 depends on gtk. It might be necessary to install gtk by hand. 

C++ compiler	e.g. MinGW (http://www.mingw.org/wiki/Getting_Started)

The software was tested on Windows 7, Windows 10 with following version:

R		3.4.1 and 3.5.2    
g++		4.8.1    
RGtk2		2.20.35 (with gtk 2.22.1)    
RGtk2Extras	0.6.1 (not supported anymore under R Version >=3.6)    
data.table	1.12.0   
reshape2	1.4.3   
foreach		1.4.4   
doParallel	1.0.14   
ggplot2		3.1.0   
ggthemes	4.0.1   

The software might be used on Ubuntu OS, if R including all necessary
packages are installed locally.
In that case the file "RunIBCgrassGUI.bat" needs to be adapted.
(Please contact jreeg@uni-potsdam.de for further details.)



# Using the Docker Image to Run IBC-grass without

Build the image:
```bash
docker build -t ibcgrass-runner .
```

Run a container:
```bash
docker run -it --rm ibcgrass-runner
```
To have after running from
```bash
docker ps
docker exec -it <CID> bash
docker exec -it 2f82c469abf bash
```

Inside the container, run a simulation:
```bash
Rscript run_control.R
# or
Rscript run_herbicide.R
```

Output files will be located in /home/rstudio/IBCgrass/Model-files/
To get files out of the container, use `docker cp` or mount a volume:
```bash
docker run -it --rm -v $(pwd)/output:/home/rstudio/IBCgrass/Model-files ibcgrass-runner
```
This will map the container's output directory to a local 'output' directory.

# Using the Docker Image to Run IBC-grass with GUI

```bash
docker build -t ibcgrassgui:vnc -f Dockerfile.vnc .
docker run --rm -it -p 6080:6080 ibcgrassgui:vnc
```

Then open http://localhost:6080 in the browser.

You can access directly to the software by using:
```bash
http://localhost:6080/vnc.html?autoconnect=1&host=localhost&port=6080&path=websockify
```

If required, we can access the image using:
```bash
docker run --rm -it --entrypoint bash ibcgrassgui:vnc
```

```bash
docker ps # and record the container ID
CID="d4214b172be7"
# remplace <CID> par l’ID/nom du conteneur déjà en marche
docker exec -it -e DISPLAY=:1 -e XDG_RUNTIME_DIR=/tmp/runtime-root $CID R
# Or to go in the bash
docker exec -it -e DISPLAY=:1 -e XDG_RUNTIME_DIR=/tmp/runtime-root $CID bash
```