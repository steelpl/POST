# POST: Parameter Optimization and Simulation Toolkit for flood warning

MATLAB toolkit for the three-parameter flood-warning model of Kim et al. (2018), IEEE JSTARS (see [Citation](#citation)).

The model has three modules (runoff generation by soil moisture accounting, transfer along the D8 flow tree, accumulation over p days) and three parameters (alpha, beta, p) per catchment. It is calibrated by maximising Pearson R between observed and simulated daily flow, and flood warnings are evaluated with a top 1% exceedance contingency table.

Version 2.0 (2026) is a refactor of the original code (v1.0, UNSW, 2017; first commit of this repository). With the default settings it gives the same simulated flows as v1.0 (see Verification).

## Layout

```
config_POST.m            paths and settings (edit this, not the scripts)
step1_opt_para.m         calibrate alpha, beta, p for every station (ga)
step2_sim_valPeriod.m    simulate the validation period
step3_calScores.m        R and contingency table per station
step4_plot_CDF_TS.m      CDF and time-series plots for one station
functions/               model and helper functions
tests/run_tests.m        regression tests against the v1.0 code (MATLAB or Octave)
Input/, Output/          data folders (not tracked)
```

## Requirements

- MATLAB R2016b or later (implicit expansion, local functions in scripts)
- TopoToolbox 2 (Schwanghart and Scherler, 2014; GPL-3.0, installed separately: https://github.com/wschwanghart/topotoolbox), on the MATLAB path
- Global Optimization Toolbox (`ga`), step 1 only
- Parallel Computing Toolbox (optional)

The Mapping Toolbox (`deg2km`, `distdim`) and Statistics Toolbox (`nan*`, `corr`, `ecdf`) are no longer needed.

## Input data

Same files and formats as v1.0, under `Input/`:

| File | Content |
|---|---|
| `DS_HRS.mat` | cell array `DS`: station ID, name, lat, lon, elevation, DEM row, DEM col, area (km^2), [datenum, Q (m^3/s), rain (mm/day)] for the calibration period |
| `MD_005.tif` | DEM, 0.05 deg |
| `HWSD_CN_MD.tif` | Curve Number, same grid |
| `SM_CCI_cal_10.mat`, `SM_CCI_val_25.mat` | soil moisture, rows x cols x days (one variable per file) |
| `P_AWAP_cal_10.mat`, `P_AWAP_val_25.mat` | rainfall, rows x cols x days |
| `HRS_all/<station ID>.csv` | BoM HRS discharge (10 header lines) |

The calibration discharge series must have the same number of days as the calibration grids; step 1 stops with a message otherwise.

## Running

```matlab
step1_opt_para        % Output/Optimised_pars.mat: [stn#, alpha, beta, p, maxR]
step2_sim_valPeriod   % Output/<stn#>.mat (valResults, same layout as v1.0)
step3_calScores       % Output/Scores.mat
step4_plot_CDF_TS     % Output/CDF_<ID>.tif, Output/TS_<ID>.tif
```

Output files keep the v1.0 layout, so results produced by either version can be read by the other.

## Changes from v1.0

### Performance

- Transfer module: v1.0 built a `digraph` and an all-pairs `distances` matrix for every day and every lag inside the cost function, with the edge table grown by concatenation. v2.0 accumulates travel times to the outlet along the flow tree, level by level, for all days at once. One evaluation costs O(p x days x edges) instead of p x days all-pairs shortest-path solves. Example (Octave, 681 cells, 3650 days, p = 15): about 1.8 s per evaluation.
- Topography (`FLOWobj`, flow distance, gradient) is computed once for all stations; v1.0 recomputed it twice per station.
- Gridded soil moisture and rainfall are loaded once and only the catchment cells are passed to workers; v1.0 reloaded the full grids for every station (and on every worker in step 2).
- `m2v`, `upSlopeIdx`, the HRS daily averaging and the accumulation module are vectorised; `eval`-based loading removed.
- Step 1 runs stations in parallel (`cfg.parallelMode = 'stations'`) with serial `ga`. The v1.0 scheme (stations in sequence, `ga` population in parallel) is available as `'ga'`.
- Calibration and validation now share one model function (`post_simulate`), removing about 200 duplicated lines.

### Bugs fixed (no effect on results that v1.0 could produce)

- p = 1 gave a 0/0 accumulation weight, so the whole series and R were NaN. The weight is now 1.
- If the NRCS lag gave fewer than 6 h, the upper bound of p was 0 (below the lower bound of 1) and `ga` failed. The bound is now at least 1.
- Step 1 printed alpha, beta and p under the wrong labels (saved values were correct).
- The parallel pool opened by step 1 and step 2 was never closed (`delete` was called on an empty handle).
- A NaN objective (e.g. no valid pairs) is passed to `ga` as the worst value (+1) instead of NaN.
- Windows-only paths replaced by `fullfile`; `genDateList` no longer needs `dateyear365/366.mat`.

### Options that change results (defaults reproduce v1.0)

- `cfg.areaScaling = 'legacy'`: in v1.0 the runoff of an isochrone band is multiplied by the number of cells in that band (`size(effNodes)*UArea*1000*nansum(...)`), so the contribution grows with the square of the band size rather than as a volume. `'volume'` uses runoff depth x cell area only. This changes the shape of the simulated series and therefore R and the optimised parameters; recalibrate before comparing.
- `cfg.scoreNaN = 'legacy'`: days with missing observations are classified as "no observed event" in the contingency table. `'exclude'` drops them.

### Known approximations kept from v1.0

- Distances and cell area use `deg2km` on geographic coordinates, ignoring cos(latitude). Cell area is a constant factor and does not affect R; flow lengths and slopes in the east-west direction are overestimated.
- Validation R (step 2/3) includes the first p days, whereas calibration excludes them.
- `ga` is not seeded by default; set `cfg.rngSeed` for reproducible calibration.
- Edges with undefined storage (all soil moisture missing in the averaging window) block travel paths, so upstream cells contribute nothing on those days.

## Verification

`tests/run_tests.m` compares v2.0 with verbatim copies of the v1.0 routines (`tests/legacy/`) on random synthetic D8 catchments with and without missing data:

- upstream edge detection, maximum lag, HRS daily averaging and contingency tables: identical
- simulated flow series and R for several (alpha, beta, p): identical to machine precision (largest relative difference 0 in the current tests)

All tests pass in GNU Octave 8.4, where `tests/octave_shims/` provides minimal versions of `digraph`, `rmnode`, `distances` and the other MATLAB-only functions used by the v1.0 code. Run `run_tests` in MATLAB once to confirm the same result with the native graph functions.

## Citation

If you use this toolkit, please cite the original article:

> Kim, S., Paik, K., Johnson, F. M., & Sharma, A. (2018). Building a flood-warning framework for ungauged locations using low resolution, open-access remotely sensed surface soil moisture, precipitation, soil, and topographic information. *IEEE Journal of Selected Topics in Applied Earth Observations and Remote Sensing*, 11(2), 375-387. https://doi.org/10.1109/JSTARS.2018.2790409

```bibtex
@article{Kim2018POST,
  author  = {Kim, Seokhyeon and Paik, Kyungrock and Johnson, Fiona M. and Sharma, Ashish},
  title   = {Building a Flood-Warning Framework for Ungauged Locations Using Low Resolution, Open-Access Remotely Sensed Surface Soil Moisture, Precipitation, Soil, and Topographic Information},
  journal = {IEEE Journal of Selected Topics in Applied Earth Observations and Remote Sensing},
  year    = {2018},
  volume  = {11},
  number  = {2},
  pages   = {375--387},
  doi     = {10.1109/JSTARS.2018.2790409}
}
```

The transfer module uses TopoToolbox; please also cite:

> Schwanghart, W., & Scherler, D. (2014). Short Communication: TopoToolbox 2 - MATLAB-based software for topographic analysis and modeling in Earth surface sciences. *Earth Surface Dynamics*, 2(1), 1-7. https://doi.org/10.5194/esurf-2-1-2014

The runoff generation module follows the soil moisture accounting form of the SCS-CN method of Michel, C., Andreassian, V., & Perrin, C. (2005). Soil Conservation Service Curve Number method: How to mend a wrong soil moisture accounting procedure? *Water Resources Research*, 41. https://doi.org/10.1029/2004WR003191

## Licence

MIT License. See [LICENSE](LICENSE).
