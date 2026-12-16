<div align="center">

# AutoVisco

### Physics-informed autonomous rheometry of liquids, gels, and pastes for self-driving laboratories

**Rotational rheometry, rebuilt as a measurement layer for self-driving laboratories.**

[![Website](https://img.shields.io/badge/website-AutoVisco-1a73e8?style=for-the-badge&logo=googlechrome&logoColor=white)](https://ac-formulations-sdl5.github.io/AutoVisco/)
[![Code: MIT](https://img.shields.io/badge/code-MIT-34a853?style=for-the-badge)](LICENSE)
[![Data: CC BY 4.0](https://img.shields.io/badge/data-CC%20BY%204.0-fbbc05?style=for-the-badge)](data/LICENSE.md)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25302600-1a73e8?style=for-the-badge)](https://doi.org/10.5281/zenodo.25302600)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-4285f4?style=for-the-badge&logo=python&logoColor=white)](pyproject.toml)

[Website](https://ac-formulations-sdl5.github.io/AutoVisco/) ·
[Data](data/README.md) ·
[Quick start](#quick-start) ·
[Reproduce the figures](#reproducing-the-paper) ·
[Cite](#citation)

<img src="docs/assets/platform.png" alt="AutoVisco platform: Cartesian motion stage, cone-shaped torquemeter, 18-cell deck and washing station" width="820">

</div>

---

## Why AutoVisco

Self-driving laboratories can already *decide* which formulation to make next. What they usually cannot do is
**measure how a viscous formulation flows** without a person at the bench. For viscosity, automation has mostly
repurposed liquid-handling robots or cameras as proxies, and each returns a **single, largely Newtonian viscosity
value**. Shear-thinning and structure-forming formulations, the ones that matter for coatings, adhesives,
personal care, and polymer processing, then look alike to the optimizer.

AutoVisco addresses that gap. Instead of setting an absolute gap, it records torque while the spindle **descends**
into the sample at several speeds, and uses lubrication theory to turn the record into rheology.

<table>
<tr>
<td align="center"><h3>5.8%</h3>mean absolute error on 23 silicone standards, 1–125 Pa·s (leave-one-oil-out)</td>
<td align="center"><h3>10.4%</h3>mean absolute error on 74 fully unattended descents</td>
<td align="center"><h3>n = 0.16–0.84</h3>flow index across five non-Newtonian families</td>
<td align="center"><h3>54</h3>PEO formulations measured without an operator</td>
<td align="center"><h3>≈ 20 min</h3>hands-on time for an 18-sample run</td>
</tr>
</table>

## How it works

<table>
<tr>
<td width="46%"><img src="docs/assets/cone_plate.png" alt="Cone-and-plate lubrication geometry"></td>
<td>

**Physics first.** As the rotating cone approaches the plate, the liquid gap is
$H(r) = h + r\tan\alpha$ and lubrication theory gives the torque

$$T = 2\pi\mu\omega \int_0^R \frac{r^3}{H(r)}\,dr$$

continuously across the parallel-plate, transition, and cone-and-plate regimes.

**Then a constrained fit.** The rotational drag $D = T/\Omega$ (percent torque over spindle speed) follows a
regularized hyperbola

$$D(h) = \frac{A}{h + h_c} + B$$

where $A$ carries the viscosity of a Newtonian sample and $h_c$ absorbs non-ideal geometry and gap-zero
uncertainty.

**Then rheology.** For a power-law fluid, $\tau = K\dot\gamma^{\,n}$, torque at any fixed height scales exactly
as $\Omega^n$. The flow index $n$ therefore needs neither the gap zero nor the silicone calibration, and $K$
comes from the stress at the endpoint of the descent.

**And a validity check.** If torque hardly responds to the gap, the sample is slipping or yielding, and the run is
flagged.

</td>
</tr>
</table>

<img src="docs/assets/physics.png" alt="Cone-plate gap and local shear rate; velocity profiles for viscous flow, wall slip and a yielded plug; torque versus speed at fixed heights" width="100%">

### Where the idea came from

In manual descents of three silicone oils spanning a 60-fold viscosity range, drag normalized at contact falls on
one curve that matches the ideal cone–plate prediction without fitted parameters. The shape of a descent carries
the gap physics, and its amplitude carries the viscosity.

<img src="docs/assets/descent.png" alt="Manual protocol, torque versus height for three silicone oils, collapse onto the cone-plate prediction, and error of a single-gap reading" width="100%">

### Closed-loop operation

Calibration, incremental descent, contact detection, viscosity evaluation, and concurrent washing run as one
operator-free loop.

<img src="docs/assets/workflow.png" alt="Closed-loop workflow of the platform" width="100%">

### One inference chain for every material

The same code, thresholds, and calibration constants ($h_c^\star$, $k$, $p$, $\rho$, and $c_\tau$) apply to every
sample. The output is $n$, $K$, the measured shear-rate window, and a status flag.

<img src="docs/assets/pipeline.png" alt="Inference pipeline from descent record to reported rheology" width="100%">

## Results at a glance

### Calibration and validation on silicone oils

Viscosity is recovered with a leave-one-oil-out mean absolute error of 5.8% on 23 hand-trimmed calibration descents
and 10.4% on 74 unattended descents, whose endpoint is set by the contact detector alone.

<img src="docs/assets/calibration.png" alt="Drag profiles, amplitude calibration, leave-one-oil-out prediction, error on autonomous descents, and operator time" width="100%">

### Non-Newtonian materials

Poly(ethylene oxide) (PEO) solutions shear-thin moderately, Sepineo and Solagum gels strongly. Four of five Carbopol
runs and the thermal pastes give gap-independent torque and are flagged, so their indices are apparent values. Over
23 runs, viscosity agrees with single-point reference readings to a median ratio of 1.09.

<img src="docs/assets/nonnewtonian.png" alt="Flow index by two routes, flow curves, gap steepness, agreement with reference readings, and the PEO campaign" width="100%">

### Comparison with an independent rotational rheometer

Five PEO formulations were also measured on a TA Discovery HR-3 (40 mm 1° cone, 20 °C) by the Structural &
Biophysical Core Facility, The Hospital for Sick Children (Toronto). The samples were prepared to the same recipes
as the campaign batches and not drawn from them. Over the 12 matching AutoVisco runs, viscosity reads a median 19%
high and *n* a median 0.04 low. *K* is the viscosity at 1 s⁻¹, near or below the low end of most windows, so it also
carries the error in *n* and reads a median 37% high. A two-parameter correction for PEO, scored only on
formulations left out of its fit, removes most of this bias:

| Runs in agreement with the HR-3 | As measured | Corrected (held out) |
| --- | --- | --- |
| *K* within ±30% | 3 of 12 | 9 of 12 |
| *n* within ±0.04 | 6 of 12 | 8 of 12 |

The correction applies to aqueous PEO only. The campaign values in `data/` are uncorrected.

<img src="docs/assets/validation.png" alt="HR-3 flow curves with AutoVisco windows, and parity of K and n before and after the held-out correction" width="100%">

### Materials and methods side by side

<img src="docs/assets/materials.png" alt="Repeat units of the tested materials, apparent viscosity versus shear rate, and comparison with other automated viscometry methods" width="100%">

<img src="docs/assets/closed_loop.png" alt="AutoVisco as the measurement layer of a closed-loop formulation campaign" width="100%">

## Scope and limitations

- Each sample is characterized over 0.2–1 decade of shear rate, set by the 10–100% torque window and the 0.1 rpm
  speed floor. *n* and *K* describe that window only and should not be extrapolated.
- The calibrated range is 1–125 Pa·s.
- Yield-stress and slipping samples are flagged, not characterized.
- There is no temperature control yet (16.9–22.8 °C during the PEO campaign).
- Dense suspensions whose particles are not small compared with the gap are outside the validated scope.
- The independent rheometer comparison covers PEO solutions only.

---

## Quick start

```bash
git clone https://github.com/AC-Formulations-SDL5/AutoVisco.git
cd AutoVisco
python -m venv .venv && .venv\Scripts\activate      # macOS/Linux: source .venv/bin/activate
pip install -e ".[analysis,dev]"
pytest                                              # 102 tests, hardware tests are skipped
```

**Explore the data without hardware**

```bash
python examples/live_pipeline_demo.py data/06_materials/sepineo.csv
python analysis/revision/revision_reanalysis.py
```

**Run the platform (hardware + web interface)**

```bash
python run_viscometry.py        # or: python -m viscometry
```

The web dashboard (Flask + Socket.IO) streams live torque–displacement traces, batch progress, and the
fitted flow curve, with manual override, abort, and calibration controls.

<details>
<summary><b>Hardware setup</b></summary>

| Component | Role | Configure in |
| --- | --- | --- |
| Genmitsu 4040-PRO CNC (GRBL) | Cartesian motion | `src/viscometry/hardware/cnc.py` (`SERIAL_PORT`) |
| AMETEK Brookfield torquemeter, 3° cone, R = 12 mm | Torque acquisition | `src/viscometry/run/settings.py` (`VISCO_PORT`) |
| ESP32 + L298N drivers | Pumps and washing motors | `firmware/esp32/`, `ESP32_PORT` |
| Deck and washing coordinates | Sample and wash positions | `config/locations.yaml` |

The torquemeter is driven from a separate **32-bit Python** runtime (`PYTHON32` in `settings.py`) through
Brookfield's proprietary `DVT_COM.dll`, which is not redistributed here. See
[`worker32/README.md`](src/viscometry/hardware/viscometer/worker32/README.md).
Set `VISCOMETRY_SECRET_KEY` in the environment for a fixed Flask session key.

</details>

## Repository layout

```
AutoVisco/
├── src/viscometry/        Python package
│   ├── hardware/          CNC, pump (ESP32), and viscometer clients (64-bit host + 32-bit worker)
│   ├── measurement/       Real-time drag feedback and confidence-weighted hit-point detection
│   ├── analysis/          Regularized-hyperbola fitting and CSV loaders
│   ├── rheology/          Live calibration constants, flow-curve inference, characterization engine
│   ├── discovery/         Torque-ladder RPM discovery for unknown samples
│   ├── calibration/       Per-cell Z calibration store
│   ├── run/               Experiment controller, settings, and export
│   └── web/               Flask + Socket.IO dashboard backend
├── web/                   Dashboard templates and static assets
├── config/                Deck and washing-station coordinates
├── firmware/esp32/        Washing-station firmware
├── data/                  All datasets behind the manuscript (CSV), see data/README.md
├── analysis/revision/     Scripts and outputs behind every number, table and data figure of the article
├── analysis/              Earlier notebook and core module for the material descents
├── figures/               Scripts for the workflow and closed-loop schematics
├── examples/              Hardware-free demos
├── scripts/               Calibration utilities
├── tests/                 pytest suite
└── docs/                  Project website (GitHub Pages)
```

## Data availability

Every dataset behind the manuscript is in [`data/`](data/README.md) as plain CSV, released under
**CC BY 4.0**.

| Folder | Contents | Article |
| --- | --- | --- |
| [`01_manual_descent`](data/01_manual_descent) | Manual and autonomous descents of three silicone oils (manual traces used) | Fig. 2B–D |
| [`02_hitpoints`](data/02_hitpoints) | Container-contact heights per cell | Fig. 3D, Table S2 |
| [`03_silicone_calibration`](data/03_silicone_calibration) | Height-normalized calibration sweeps on silicone standards | Fig. 3B and 3F, Fig. 5A–C, Fig. S2, Fig. S8 |
| [`04_reproducibility`](data/04_reproducibility) | Repeat runs at 12.5 and 37 Pa·s | Acquisition Performance and Reproducibility |
| [`05_time_series`](data/05_time_series) | Torque versus time at each height | Table S2 (sampling and settling) |
| [`06_materials`](data/06_materials) | Multi-speed descents of all material families, including 74 autonomous silicone descents | Fig. 3E, Fig. 5D–E, Fig. 6A–D, Fig. 7A–B, Table S5 |
| [`07_reference_viscometry`](data/07_reference_viscometry) | Manual reference viscometry readings | Fig. 6D, Table S4 |
| [`08_analysis_outputs`](data/08_analysis_outputs) | Model selection, parameters, bootstrap, leave-one-out, master curve ([some files superseded](data/README.md#superseded-files)) | Fig. 3C, Fig. S8 |
| [`09_simulation`](data/09_simulation) | Lubrication-model torque versus gap | Not used; Fig. 3A is computed by the script |
| [`10_peo_campaign`](data/10_peo_campaign) | Composition, *n*, *K* and temperature of the PEO formulations | Fig. 6E–F, Table S6 |
| [`11_external_rheometer`](data/11_external_rheometer) | HR-3 flow sweeps of five PEO formulations at 20 °C | Table S7, Fig. S9 |
| [`analysis/revision`](analysis/revision) | Scripts and their outputs, including the data-removal log, the HR-3 comparison and the corrected PEO values | Figs. 2B–D and 3–7, Figs. S2, S5, S8 and S9, Tables S3–S7 |

## Reproducing the paper

Three scripts recompute every number, table and data figure of the article from `data/`. Run them in this order from
the repository root:

```bash
pip install -r requirements.txt
python analysis/revision/revision_reanalysis.py
python analysis/revision/revision_figures.py
python analysis/revision/external_validation.py "" "" analysis/revision/figures
```

| Script | Produces |
| --- | --- |
| `revision_reanalysis.py` | Calibration and validation, lubrication-integral fits, power-law parameters, data-removal log (`outputs/`) |
| `revision_figures.py` | Figs. 2B–D and 3–7, Figs. S2, S5 and S8 (`figures/`) |
| `external_validation.py` | Rotational-rheometer comparison and PEO correction, Table S7 and Fig. S9 |
| `toc_graphic.py` | Table-of-contents graphic |

The published results were obtained with Python 3.11.9 and the exact package versions pinned in `requirements.txt`.

**Earlier material.** `analysis/figure8_material_rheology.ipynb` and the scripts in `figures/` belong to the first
version of the manuscript and use its figure numbers. The workflow and closed-loop schematics are now Figs. S4 and
S7. For all other results, use `analysis/revision/`.

**Calibration constants.** The control software keeps its own live constants
(`src/viscometry/rheology/constants.py`: $h_c$ = 0.277 mm, $k$ = 0.30 % rpm⁻¹ mm (Pa·s)⁻¹). The article values come
from the recalibration in `analysis/revision/`: $h_c^\star$ = 0.232 mm, with $k$ = 0.251 for the calibration set and
0.188 for autonomous descents.

## Citation

If you use AutoVisco, its data, or its code, please cite:

```bibtex
@article{rastegardoost2026autovisco,
  title   = {AutoVisco: Physics-Informed Autonomous Rheometry of Liquids, Gels, and Pastes
             for Self-Driving Laboratories},
  author  = {Rastegardoost, Mohammad M. and Ngunga, Ian and Gaborekwe, Koketso and Bao, Zeqing and
             Naguib, Hani and Le Devedec, Frantz},
  journal = {Digital Discovery},
  year    = {2026},
  note    = {Submitted}
}
```

The version used in the article (v1.0.0) is archived on Zenodo: [doi.org/10.5281/zenodo.25302600](https://doi.org/10.5281/zenodo.25302600).

## Team

Mohammad M. Rastegardoost, Ian Ngunga, Koketso Gaborekwe, Zeqing Bao, Hani Naguib, and Frantz Le Devedec.
**Acceleration Consortium**, University of Toronto, with the University of Toronto Scarborough and the
University of Waterloo.

This research was funded in part by the Canada First Research Excellence Fund (CFREF-2022-00042) through the
Acceleration Consortium and by SEKISUI CHEMICAL CO., LTD.

## Contact

| | Email | LinkedIn |
| --- | --- | --- |
| **Mohammad (Mahdi) Rastegardoost** | [m.rastegardoost@utoronto.ca](mailto:m.rastegardoost@utoronto.ca) · [m.rastegardoost@gmail.com](mailto:m.rastegardoost@gmail.com) | [linkedin.com/in/mahdirstgr](https://www.linkedin.com/in/mahdirstgr/) |
| **Frantz Le Devedec** | [frantz.ledevedec@utoronto.ca](mailto:frantz.ledevedec@utoronto.ca) | [linkedin.com/in/frantzld56](https://www.linkedin.com/in/frantzld56/) |

Questions, collaborations, and bug reports are welcome by email or through
[GitHub issues](https://github.com/AC-Formulations-SDL5/AutoVisco/issues).

## License

Code is released under the [MIT License](LICENSE). Data in [`data/`](data) are released under
[CC BY 4.0](data/LICENSE.md).
