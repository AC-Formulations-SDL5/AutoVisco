# AutoVisco data

All data supporting *AutoVisco: Physics-Informed Autonomous Rheometry of Liquids, Gels, and Pastes for Self-Driving Laboratories* are provided here as CSV files and
released under [CC BY 4.0](LICENSE.md).

Units unless stated otherwise: heights and Z positions in **mm**, spindle speed in **rpm**, torque in
**percent of full scale** (100% = 7,187.0 dyne·cm), viscosity in **cP** in the raw files
(1 Pa·s = 1,000 cP; the article uses Pa·s), time in **s**.
Rotational drag is `Torque_% / RPM`. Files named `peg*` hold the poly(ethylene oxide) (PEO) samples, called PEO in
the article. Nominal viscosities written as `kcP` in file names and labels equal Pa·s.

## Folder guide

| Folder | Files | Description | Manuscript |
| --- | --- | --- | --- |
| `01_manual_descent/` | `manual_vs_auto_drag.csv` | Manual descent (13 µm increments) for 60, 10, and 1 Pa·s silicone oils, side by side with two automated trials. Two header rows: group (`Manual`, `Auto_trial1`, `Auto_trial2`) and column name. | Fig. 2B–D |
| `02_hitpoints/` | `hitpoints.csv` | Detected container-contact Z height for each of 18 cells across repeated runs. | Fig. 3D, Table S2 |
| `03_silicone_calibration/` | `calibration_*.csv`, `full_run_*.csv`, `silicone_10kcP_*.csv`, `silicone_60kcP_*.csv`, `height_normalized.csv` | Automated descents on silicone standards (1–125 Pa·s) with live feedback diagnostics; `height_normalized.csv` holds per-oil drag versus re-zeroed height used for the calibration, each sweep truncated by hand at contact. | Fig. 3B and 3F, Fig. 5A–C, Fig. S2, Fig. S8 |
| `04_reproducibility/` | `silicone_12p5kcP_*.csv`, `silicone_37kcP_*.csv` | Repeat runs of one oil across cells and washing protocols. Labels carry no reference values. | Acquisition Performance and Reproducibility |
| `05_time_series/` | `torque_time_series_v2.csv`, `torque_time_series_v3.csv` | Torque versus elapsed time at each Z height for every silicone standard (columns encode oil and rpm). | Table S2 |
| `06_materials/` | `silicone.csv`, `peg.csv`, `peg2.csv`, `sepineo.csv`, `sepineo2.csv`, `solagum.csv`, `solagum2.csv`, `carbopol.csv`, `syy.csv`, `sekisui_b41.csv`, `hy500.csv`, `tims.csv`, `rheology_pipeline_summary.csv` | Multi-rpm descents for every material family and the per-sample summary of the first manuscript version (superseded, see below). | Fig. 3E, Fig. 5D–E, Fig. 6A–D, Fig. 7A–B, Table S5 |
| `07_reference_viscometry/` | `manual_reference_readings.csv` | Manual reference readings (rpm, shear rate, viscosity, torque, shear stress, accuracy). | Fig. 6D, Table S4 |
| `08_analysis_outputs/` | `sweep_*.csv`, `model_comparison_*.csv`, `params_*`, `metrics_*`, `bootstrap_*`, `loo_cv.csv`, `master_curve*.csv`, `per_fluid_fits.csv`, `amplitudes.csv`, `normalized_drag_summary.csv`, `nonnewtonian_predictions.csv` | Model selection, fitted parameters, 500-iteration bootstrap, leave-one-out validation, and master-curve analysis. Some files are superseded, see below. | Fig. 3C, Fig. S8 |
| `09_simulation/` | `torque_vs_h.csv` | Lubrication-model torque versus gap (header lines start with `#` and give μ and cone angle). | Not used; Fig. 3A is computed by `revision_figures.py` |
| `10_peo_campaign/` | `peo_formulations.csv` | All 99 entries of the PEO campaign table: composition, test status, temperature, *K*, *n*, and outcome. The article uses 60 measurements of 54 formulations, selected by `revision_reanalysis.py`. | Fig. 6E–F, Table S6 |
| `11_external_rheometer/` | `hr3_flow_sweeps.csv` | Flow sweeps of five PEO formulations on a TA Discovery HR-3 rotational rheometer (40 mm 1° cone, 20 °C), measured by the Structural & Biophysical Core Facility, The Hospital for Sick Children (Toronto). | Table S7, Fig. S9 |
| `calibration/` | `discovery_bulk_calibration.json` | Bulk calibration used by the software's discovery mode. | Software |

## Column dictionary

**Descent records** (`03_*`, `04_*`, `06_*`). Some files start with `#` metadata lines; the table starts at the
row beginning `row,cell`.

| Column | Meaning |
| --- | --- |
| `row`, `cell` | Deck row and cell index |
| `Cell_Label` | Sample label (e.g. `l10000_sl_a11860` = nominal 10,000 cP, reference 11,860 cP; `2%sep_50110` = 2% Sepineo, reference 50,110 cP) |
| `Z_Height_mm` | Spindle Z coordinate (more negative = closer to the container floor) |
| `RPM` | Spindle speed |
| `Elapsed_Time_s` | Time since the speed step began |
| `Torque_%` | Torque, percent of full scale |
| `Rotational_Drag` | `Torque_% / RPM` |
| `CV`, `R2`, `Trend_Slope`, `Second_derivative*`, `R2_*` | Windowed feedback diagnostics used for contact detection |
| `Hit_*`, `Hit_Point_Confidence`, `Hit_Detected`, `Hit_Reasons` | Contact-detection flags, composite confidence (hit at ≥ 0.8), and reason |

**PEO campaign** (`10_peo_campaign/peo_formulations.csv`), main columns. *K* and *n* are the values reported by the
platform software, not corrected against the HR-3.

| Column | Meaning |
| --- | --- |
| `sample_id`, `batch`, `trial` | Formulation, batch, and trial |
| `mw_kg_mol`, `conc_wt_pct` | Molar mass (kg mol⁻¹) and concentration (wt%) of each component; blends are written `10 + 100` |
| `wt_2k` … `wt_600k`, `total_polymer_wt_pct`, `water_wt_pct` | Composition by grade, total polymer, and water, in wt% |
| `Mw_blend_kg_mol` | Weight-average molar mass of the blend |
| `test_temp_C` | Sample temperature (not controlled), °C |
| `K_Pa_sn`, `n` | Consistency index (Pa·sⁿ) and flow index |
| `fit_method` | How the operator accepted the fit in the software: `auto`, `raw`, or `edit` |
| `outcome`, `qc_flags`, `is_duplicate_entry` | Measurement outcome and the flags used for selection |
| `eta_1_mPas` … `eta_1000_mPas` | Viscosity calculated from *K* and *n* at 1–1,000 s⁻¹, mPa·s; an extrapolation wherever the rate lies outside the measured window |

**HR-3 flow sweeps** (`11_external_rheometer/hr3_flow_sweeps.csv`). The first line starts with `#` and gives the test
conditions. `shear_rate_1_s` is the shear rate (s⁻¹), and `eta_S1_Pas` … `eta_S5_Pas` are viscosities in Pa·s.

| Sample | Formulation |
| --- | --- |
| S1 | PEO 100 kg mol⁻¹, 25 wt% |
| S2 | PEO 600 kg mol⁻¹, 5 wt% |
| S3 | PEO 300 kg mol⁻¹, 10 wt% |
| S4 | PEO 10 + 100 + 600 kg mol⁻¹, 10 + 10 + 3 wt% |
| S5 | PEO 600 kg mol⁻¹, 10 wt% |

**Rheology summary** (`06_materials/rheology_pipeline_summary.csv`): `sample`, `label`, reference viscosity
`true_mu_cP`, number of speeds `n_rpms`, `regime`, flow index `n_idx`, apparent viscosity `mu_app_cP`,
mean drag-fit `R2_drag_mean`, and power-law `R2_powerlaw`.

## Superseded files

The files below belong to the first version of the manuscript. The calibration behind them divided the drag by the
rotation speed twice. They are kept for traceability. Do not use them for quantitative work; use
[`analysis/revision/outputs/`](../analysis/revision/outputs) instead.

| File | Use instead |
| --- | --- |
| `08_analysis_outputs/amplitudes.csv`, `per_fluid_fits.csv`, `loo_cv.csv` | `calibration_loo.csv`, `lubrication_vs_hyperbola.csv` |
| `08_analysis_outputs/nonnewtonian_predictions.csv`, `06_materials/rheology_pipeline_summary.csv` | `nonnewtonian_powerlaw.csv`, `nonnewtonian_flowcurve_points.csv` |

## Reproducing results

The scripts in [`analysis/revision/`](../analysis/revision) read this folder and recompute every number, table and data
figure of the article. See the main [README](../README.md#reproducing-the-paper) for the commands.
