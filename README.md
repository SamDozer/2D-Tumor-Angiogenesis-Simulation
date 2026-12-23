# 🧬 2D Tumor Angiogenesis Simulation

![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)
![Python](https://img.shields.io/badge/Python-3.13-blue.svg)
![Made with Jupyter](https://img.shields.io/badge/Made%20with-Jupyter-orange.svg)
[![tests](https://github.com/SamDozer/2D-Tumor-Angiogenesis-Simulation/actions/workflows/tests.yml/badge.svg)](https://github.com/SamDozer/2D-Tumor-Angiogenesis-Simulation/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25343293.svg)](https://doi.org/10.5281/zenodo.25343293)

> A series of 2D models simulating tumor angiogenesis — how tumor cells diffuse,
> proliferate, and increase local vessel density for nutrient supply — implemented in
> Python with NumPy and Matplotlib using the finite-difference method.

**📄 [Read the project report (PDF, 4 pages)](corrected/report/angiogenesis-report.pdf)** · [Project history and future work (PDF, 5 pages)](corrected/report/angiogenesis-project-history.pdf)

This repository contains a series of 2D models simulating tumor angiogenesis, focusing on how tumor cells diffuse, proliferate, and interact with a continuous vessel density field for nutrient supply. The models are implemented on a 2D grid, using simplified mathematical representations of biological processes. While the models explore various levels of complexity—ranging from basic diffusion to dynamic blood vessel growth—they remain simplified approximations of real-life tumor behavior and do not aim to be fully 3D or exhaustive in biological realism.

The simulations use Python and Jupyter Notebooks, employing the finite difference method to solve the diffusion and proliferation equations that govern tumor growth. Additionally, blood vessel growth (irrigation) is modeled to simulate how vessels dynamically develop to supply nutrients to the tumor. These models serve as educational tools for understanding basic angiogenesis processes in a 2D framework.

---

## Table of Contents

- [Key Findings](#key-findings)
- [Who Made What](#who-made-what)
- [Overview](#overview)
- [Repository Structure](#repository-structure)
- [Results Gallery](#results-gallery)
- [Mathematical Background](#mathematical-background)
- [The Original Models](#the-original-models)
- [Corrected Versions](#corrected-versions)
- [Known Issues in the Original Notebooks](#known-issues-in-the-original-notebooks)
- [Extension: Vessels Set the Carrying Capacity](#extension-vessels-set-the-carrying-capacity)
- [Extension: New Vessels from a Parent Vessel](#extension-new-vessels-from-a-parent-vessel)
- [Analyses](#analyses)
- [Limitations](#limitations)
- [Installation](#installation)
- [How to Run](#how-to-run)
- [Tests](#tests)
- [Citation](#citation)
- [Acknowledgments](#acknowledgments)
- [License](#license)

---

## Key Findings

| # | Finding | Notebooks |
|---|---|---|
| 1 | The 2024 notebooks had coding errors that changed the physics: diffusion 10× too weak in model 1, growth 20–1000× too slow in models 3–4, and one notebook that could not run on its own. All are fixed and documented; the originals are kept unchanged. | 01–05, [Known Issues](#known-issues-in-the-original-notebooks) |
| 2 | Letting vessels raise the growth *rate* barely changes the tumour (area changes by at most about 0.2 %), because the boost is close to zero at the advancing edge. | 05, 07 |
| 3 | Letting vessels set the *carrying capacity* through a nutrient does matter: where new vessels form, the tumour settles at a density of 0.45 instead of 0.27. | 06 |
| 4 | That result is not a numerical artefact (it changes by at most 0.0001 when the numerics are refined) and holds for every parameter value tested (+37 % to +74 %). | 11, 12 |
| 5 | Without angiogenesis the sustainable density depends on a single dimensionless group, the supply ratio, and a derived formula predicts it exactly. | 12, 13, 15 |
| 6 | When all parameters vary together, the vessel ceiling, the angiogenesis rate and the supply ratio control the benefit of angiogenesis, and they interact. | 15 |
| 7 | A tumour fed by a single vessel stays in a thin layer along it. When it can recruit new vessels it spreads into the tissue and is 11.9× larger by the end of the run. In this model the tumour is already next to the parent vessel when new vessels arrive; vessels crossing a gap to a distant tumour are not shown. | 16 |
| 8 | The model's new vessels advance about 70–180× slower than measured sprouts, so its timing of vascularisation is not realistic. | 17 |
| 9 | A nutrient-limited growth model fitted to published spheroid measurements predicts the size of spheroids it was not fitted to within about 2 %. It does not forecast better than a simple logistic curve, and it misses how the dead core develops over time. Three of six tests with limits set in advance pass. | 18 |

| Vessels that set the carrying capacity (06) | New vessels from a parent vessel (16) |
|:--:|:--:|
| ![Tumour density with and without angiogenesis](corrected/figures/06-vessel-dependent-carrying-capacity-2.png) | ![Tumour growth and spread with and without new vessels](corrected/figures/16-avascular-vascular-switch-2.png) |

---

## Who Made What

The repository is split into two folders so the original work and the later additions are never mixed:

| Folder | What it is |
|---|---|
| [`original/`](original/) | **My summer-school work** (Coimbra, September 2024): the five notebooks, their output figures, my handwritten derivations, course notes, planning sketch and project slides. **Kept unchanged.** |
| [`corrected/`](corrected/) | **Improvements added later (2026):** corrected versions of the five notebooks, two new models (06 and 16), analysis notebooks (07–15 and 17), a growth model fitted to measured spheroids (18), shared code with tests, results, figures, scripts and a short report. |

The repository-level files (`README.md`, `LICENSE`, `CITATION.cff`, `requirements.txt`, `.gitignore`, `.github/`) were also added in 2026. One file in `original/` was too: `original/presentation/CBSS8-project.pdf` is a PDF export of the slides, made so GitHub can display them. The `.pptx` beside it is the original. `original/course-notes/08-model-equations-slide.pptx` is course material by Matilde Palmeira, kept for reference.

---

## Overview

Tumor angiogenesis is crucial for tumor expansion, as the process allows the tumor to grow beyond a size where diffusion alone can sustain it. This process involves inducing the growth of new blood vessels to supply nutrients and oxygen to the tumor. This repository provides models that simulate this process starting with basic diffusion and adding more biological complexity, such as cell proliferation and dynamic blood vessel growth.

The main equations used in the models include:

- **Fisher–Kolmogorov equation** — models tumor cell **diffusion** and **proliferation**, combining diffusion (the Laplacian operator $\nabla^2 n$) with logistic growth.
- **Vessel growth equation** — models the growth of blood vessels as a function of tumor cell density and vessel density, regulating how the vascular network adapts to supply the growing tumor.
- **Gaussian initialization** — tumor cells are initially placed in Gaussian-shaped regions, simulating circular or irregular initial tumor shapes.
- **Finite difference method** — used to discretize the spatial derivatives (the Laplacian) and solve the partial differential equations governing tumor growth and vascular formation.

Each notebook explores a different aspect of tumor angiogenesis:

- **Diffusion** — tumor cells spread across space due to concentration gradients.
- **Proliferation** — tumor cells multiply based on local cell density, following logistic growth.
- **Irrigation** — blood vessels grow dynamically to supply the tumor with nutrients.

---

## Repository Structure

```
2D-Tumor-Angiogenesis-Simulation/
├── README.md
├── LICENSE
├── CITATION.cff                            # how to cite this work
├── requirements.txt
├── .gitignore
├── .github/workflows/tests.yml             # runs the tests on every push
├── original/                               # MY SUMMER-SCHOOL WORK (Sept 2024), unchanged
│   ├── notebooks/                          # the five original models
│   │   ├── 01-diffusion-single-region.ipynb
│   │   ├── 02-diffusion-three-regions.ipynb
│   │   ├── 03-proliferation-small-diffusion.ipynb
│   │   ├── 04-diffusion-proliferation.ipynb
│   │   └── 05-diffusion-proliferation-irrigation.ipynb
│   ├── figures/                            # one output frame from each original notebook
│   ├── derivations/                        # handwritten model derivations
│   │   └── raw/                            # original unedited photos
│   ├── course-notes/                       # summer-school lecture notes (7 pages)
│   ├── planning/                           # code-structure planning sketch
│   ├── presentation/                       # project slides (.pptx, plus a 2026 PDF export)
│   └── notes.docx                          # working notes
└── corrected/                              # IMPROVEMENTS ADDED LATER (2026)
    ├── angiogenesis.py                     # shared code imported by the notebooks
    ├── spheroid.py                         # spheroid growth model and fitting (notebook 18)
    ├── data/spheroids/                     # published measurements (CC BY 4.0) used in notebook 18
    ├── notebooks/
    │   ├── 01-…05-*.ipynb                  # corrected versions of the five originals
    │   ├── 06-vessel-dependent-carrying-capacity.ipynb   # extension model
    │   ├── 07-gamma-comparison.ipynb       # Γ = 0, 0.5, 1 from the course notes
    │   ├── 08-grid-refinement.ipynb        # is the grid fine enough?
    │   ├── 09-physical-units.ipynb         # micrometres and days
    │   ├── 10-no-flux-boundaries.ipynb     # closed edges vs wrap-around
    │   ├── 11-convergence-check.ipynb      # is model 06's result a numerical artifact?
    │   ├── 12-sensitivity-analysis.ipynb   # which parameters control the outcome? (one at a time)
    │   ├── 13-dimensionless-model06.ipynb  # which parameter combinations matter
    │   ├── 14-time-course-model06.ipynb    # model 06 over time
    │   ├── 15-global-sensitivity-morris.ipynb   # all parameters varied together
    │   ├── 16-avascular-vascular-switch.ipynb   # new vessels sprouting from a parent vessel
    │   ├── 17-comparison-with-data.ipynb   # model vessel speed vs measured sprouts
    │   └── 18-spheroid-data-fit.ipynb      # growth model fitted to measured spheroids
    ├── results/                            # every CSV the notebooks produce, each with a .json record
    ├── figures/                            # figures from the notebooks above
    │   └── upright-notes/                  # upright copies of two sideways note photos
    ├── report/                             # project report and history (PDF), and the files that build them
    ├── tests/                              # automatic tests of the shared code and scripts
    ├── pytest.ini
    └── scripts/
        ├── run_all.py                      # re-runs every notebook and regenerates all results
        └── extract_results.py              # regenerates all gallery images
```

---

## Results Gallery

Regenerate all gallery images with `python corrected/scripts/extract_results.py`.

### Corrected models

These are the models as the equations below describe them (see [Corrected Versions](#corrected-versions)).

| 4 · Diffusion + proliferation: a Fisher–Kolmogorov front |
|:--:|
| ![Corrected diffusion + proliferation](corrected/figures/04-diffusion-proliferation.png) |
| **5 · Tumour (top) and vasculature (bottom)** |
| ![Corrected irrigation model](corrected/figures/05-diffusion-proliferation-irrigation.png) |

<details>
<summary><b>Corrected models 1–3</b></summary>

![Corrected single-region diffusion](corrected/figures/01-diffusion-single-region.png)
![Corrected three-region diffusion](corrected/figures/02-diffusion-three-regions.png)
![Corrected proliferation with small diffusion](corrected/figures/03-proliferation-small-diffusion.png)

</details>

### Original notebooks

A representative frame from each original notebook. Models 1, 3, 4 and 5 are affected by the issues listed under [Known Issues](#known-issues-in-the-original-notebooks).

|  |  |
|:--:|:--:|
| ![Single-region diffusion](original/figures/01-diffusion-single-region.png) | ![Multi-region diffusion](original/figures/02-diffusion-three-regions.png) |
| **1 · Diffusion (single region)**<br>Symmetric spread from one Gaussian tumor. | **2 · Diffusion (multiple regions)**<br>Spread from several initial regions. |
| ![Proliferation, small D](original/figures/03-proliferation-small-diffusion.png) | ![Diffusion + proliferation](original/figures/04-diffusion-proliferation.png) |
| **3 · Proliferation + small diffusion**<br>Dense, slowly spreading tumor. | **4 · Diffusion + proliferation**<br>The tumor grows and fills space. |
| ![Irrigation](original/figures/05-diffusion-proliferation-irrigation.png) |  |
| **5 · Diffusion + proliferation + irrigation**<br>The vessel-density (vascular) field. |  |

---

## Mathematical Background

**Fisher–Kolmogorov equation** for tumor cell density $n$ (diffusion + logistic proliferation):

$$\frac{\partial n}{\partial t} = D\,\nabla^2 n + \alpha\,n\left(1 - \frac{n}{N_{\max}}\right)$$

where $D$ is the diffusion coefficient, $\alpha$ the proliferation rate, and $N_{\max}$ the carrying capacity.

**Finite-difference discretization** of the Laplacian on the 2D grid (5-point stencil):

$$\nabla^2 n_{i,j} \approx \frac{n_{i+1,j} + n_{i-1,j} + n_{i,j+1} + n_{i,j-1} - 4\,n_{i,j}}{(\Delta x)^2}$$

The equation is stepped forward in time with the explicit (forward Euler) method, which is stable only if $D\,\Delta t/\Delta x^2 \le 1/4$. The boundaries are **periodic**: the grid wraps around, so a tumour that reaches one edge reappears on the opposite edge.

**Vessel coupling (irrigation).** In the final model the vessel density $V$ raises the local proliferation rate, and vessels grow where there are tumour cells. As on the course's model slide ([`08-model-equations-slide.pptx`](original/course-notes/08-model-equations-slide.pptx), by Matilde Palmeira):

$$\frac{\partial n}{\partial t} = D\,\nabla^2 n + \big[\alpha_0 + \alpha_1\,(V^{\Gamma} - 1)\big]\, n\left(1 - \frac{n}{N_{\max}}\right)$$

$$\frac{\partial V}{\partial t} = \beta(x)\, V\, n \left(1 - \frac{V}{V_{\max}}\right)$$

$\Gamma$ describes how functional the irrigation is (the [handwritten notes](original/course-notes/07-vessel-model-and-gamma.jpg) try 0, 0.5 and 1): with $\Gamma = 0$ vessels give no boost at all. $\beta$ is $0.001$ on the left half of the grid and $0.1$ on the right half, which is why the vessel-density images split down the middle. (Page 7 of the handwritten notes writes the boost as $(V - 1)^{\Gamma}$; the typed slide's $V^{\Gamma} - 1$ is used here.)

> The original notebooks do not implement these equations exactly; see [Known Issues](#known-issues-in-the-original-notebooks). The [corrected versions](#corrected-versions) do.

<details>
<summary><b>📄 Original handwritten derivations, course notes &amp; planning</b></summary>

<br>

These are photos of the notebooks I worked from during the summer school, included for anyone who wants to follow the reasoning behind the code. (They are phone photos, so some are rotated.)

| Fisher–Kolmogorov | Discretization | Vessel coupling |
|:--:|:--:|:--:|
| ![Fisher–Kolmogorov derivation](original/derivations/01-fisher-kolmogorov.jpg) | ![Discretization](original/derivations/03-discretization.jpg) | ![Vessel coupling](original/derivations/05-vessel-coupling.jpg) |

- Project slides: [`original/presentation/CBSS8-project.pdf`](original/presentation/CBSS8-project.pdf) (PDF export of the original `.pptx`)
- Planning sketch: [`original/planning/code-structure.jpg`](original/planning/code-structure.jpg)
- Original unedited photos: [`original/derivations/raw/`](original/derivations/raw/)

**Course notes** ([`original/course-notes/`](original/course-notes/)) are lecture notes from the summer school, in reading order:

| | |
|:--:|:--:|
| <img src="original/course-notes/01-day2-tumour-phases-and-taxis.jpg" width="300"><br>1 · Day 2: tumour phases, chemotaxis, haptotaxis, durotaxis | <img src="original/course-notes/02-grid-and-gaussian-initial-condition.jpg" width="300"><br>2 · Grid and Gaussian initial condition |
| <img src="original/course-notes/03-diffusion-and-fisher-kolmogorov.jpg" width="300"><br>3 · Diffusion and Fisher–Kolmogorov | <img src="original/course-notes/04-finite-difference-update.jpg" width="300"><br>4 · Finite-difference update |
| <img src="original/course-notes/05-laplacian-explanation.jpg" width="300"><br>5 · What the discrete Laplacian does | <img src="corrected/figures/upright-notes/06-model-overview-and-parameters.jpg" width="300"><br>6 · Overview of models 1–4 and their parameters ([original photo](original/course-notes/06-model-overview-and-parameters.jpg)) |
| <img src="corrected/figures/upright-notes/07-vessel-model-and-gamma.jpg" width="300"><br>7 · Vessel model, β split and the meaning of γ ([original photo](original/course-notes/07-vessel-model-and-gamma.jpg)) | [`08-model-equations-slide.pptx`](original/course-notes/08-model-equations-slide.pptx)<br>8 · The course's model slide (by Matilde Palmeira): the typed tumour and vessel equations used in notebook 05 |

Pages 6 and 7 are shown from upright copies in `corrected/figures/upright-notes/`; the photos in `original/` are unchanged.

</details>

---

## The Original Models

These are the five original notebooks in [`original/notebooks/`](original/notebooks/). Parameters are listed as they are set in the code; because of the [known issues](#known-issues-in-the-original-notebooks), the effective rates in models 1, 3, 4 and 5 differ from these values.

### 1 · [`01-diffusion-single-region.ipynb`](original/notebooks/01-diffusion-single-region.ipynb)

**Description.** The simplest model in the series, simulating tumor cell diffusion from a smooth, circular region using a Gaussian distribution. Illustrates how tumor cells spread symmetrically from the center.

**Key features**
- **Initial condition:** smooth, circular tumor region.
- **Processes modeled:** tumor cell diffusion across a 100×100 grid.
- **Parameters:** $D = 1$ (diffusion coefficient), $A = 0.1$ (maximum cell density), $\sigma = 10$ (tumor width).
- **Visualization:** symmetric diffusion of the tumor, shown in real time during the simulation.

### 2 · [`02-diffusion-three-regions.ipynb`](original/notebooks/02-diffusion-three-regions.ipynb)

**Description.** Simulates diffusion starting from three distinct tumor regions, each initialized with a separate Gaussian distribution — a more complex growth pattern.

**Key features**
- **Initial condition:** three distinct regions with different widths and locations.
- **Processes modeled:** diffusion of tumor cells across a 200×200 grid.
- **Parameters:** $D = 2$ (higher diffusion for faster spread), $\sigma_1, \sigma_2, \sigma_3$ (region widths), $A = 0.05$ (maximum cell density).
- **Visualization:** tumor growth at multiple time steps (100, 480, 860, …), showing how the regions interact and spread.

### 3 · [`03-proliferation-small-diffusion.ipynb`](original/notebooks/03-proliferation-small-diffusion.ipynb)

**Description.** Introduces **cell proliferation** alongside diffusion, simulating slower cell movement with active growth. Cells grow according to a logistic model, but their movement is restricted by a small diffusion coefficient.

**Key features**
- **Initial condition:** three irregular tumor regions.
- **Processes modeled:** slow diffusion and cell proliferation.
- **Parameters:** $D_1 = 0.001$ (limited diffusion), $\alpha_0 = 2$ (proliferation rate), $N_{\max} = 1$ (carrying capacity).
- **Visualization:** tumor regions proliferate and diffuse slowly, with snapshots at time steps (100, 480, 860, …).

### 4 · [`04-diffusion-proliferation.ipynb`](original/notebooks/04-diffusion-proliferation.ipynb)

**Description.** Balances both **diffusion** and **proliferation**: cells spread moderately while actively multiplying. The tumor grows from three distinct regions.

**Key features**
- **Initial condition:** three tumor regions.
- **Processes modeled:** moderate diffusion and cell proliferation.
- **Parameters:** $D = 0.05$ (moderate diffusion), $\alpha_0 = 1$ (proliferation rate), $N_{\max} = 1$ (carrying capacity).
- **Visualization:** tumor growth at time steps (100, 200, 300, …, 999), showing how diffusion and proliferation interact.

### 5 · [`05-diffusion-proliferation-irrigation.ipynb`](original/notebooks/05-diffusion-proliferation-irrigation.ipynb)

**Description.** The most comprehensive model, incorporating **diffusion**, **proliferation**, and a **vascular network** that supplies nutrients to the growing tumor. Blood vessels grow dynamically in response to the tumor's nutrient demands.

**Key features**
- **Initial condition:** three tumor regions and a uniform vascular network.
- **Processes modeled:** diffusion, proliferation, and irrigation (blood vessel growth).
- **Parameters:** $D = 0.2$ (diffusion coefficient); $\alpha_0 = 1$, $\alpha_1 = 1$, $\Gamma = 0.5$ (proliferation parameters); $V_{\max} = 4$ (maximum vessel density); a **β matrix** controlling vascular growth rate.
- **Visualization:** both the tumor and the vascular network at multiple time steps, showing their interaction.

---

## Corrected Versions

[`corrected/notebooks/`](corrected/notebooks/) contains a corrected version of each original notebook, with the same file names. The originals in [`original/`](original/) are kept unchanged as the record of the summer-school work.

Each corrected notebook:

- implements the equations from [Mathematical Background](#mathematical-background) exactly, with the same parameters, grid and periodic boundaries as the original (notebook 05 uses the vessel equations from the course's model slide);
- runs top to bottom in a fresh kernel and uses NumPy array operations instead of nested Python loops (notebooks 01–10 run in seconds to a minute instead of many minutes);
- explains, in a "What changed from the original" note, every difference from the original;
- checks numerical stability, and for the diffusion-only models checks that the total amount of tumour cells is conserved.

One modelling choice is new: in the growth models, densities below `cutoff = 1e-3` in the initial Gaussians are set to zero. A Gaussian never reaches exactly zero, and with logistic growth its 1e-30 tails grow exponentially, so the whole grid fills up within a few hundred steps regardless of where the tumour started.

What the corrected models show:

- **With the growth term fixed, tumours saturate fast.** In model 3 the tumour reaches $N_{\max}$ within about 100 steps; in the original its peak density only rose from 0.10 to 0.14 over 2000 steps.
- **Models 3 and 4 are under-resolved.** The tumour edge is about $\sqrt{D/\alpha_0}$ wide: 0.02 grid cells in model 3 and 0.2 in model 4. When the edge is thinner than a grid cell, how fast the tumour spreads depends on the grid. [Notebook 08](corrected/notebooks/08-grid-refinement.ipynb) measures this: at $\Delta x = 1$ the front is 4.4× too fast in model 3 and 1.3× in model 4.
- **In model 5 the vessels barely affect the tumour.** On the right half the vessels approach $V_{\max}$ by about step 500 and raise the growth rate towards 2, yet re-running with $\beta = 0$ changes the tumour area by at most 0.03 %. The front is pushed by the sparse cells at its leading edge, where almost no vessels have formed yet ($V \approx 1$, so $V^{\Gamma} - 1 \approx 0$), while behind the front the tumour is already at $N_{\max}$, so a higher growth rate has nothing to act on. For the vasculature to matter, it has to act ahead of the front or limit the tumour, for example through a carrying capacity that depends on $V$. The [extension below](#extension-vessels-set-the-carrying-capacity) does exactly that.

---

## Known Issues in the Original Notebooks

| Notebook | Issue | Effect |
|---|---|---|
| 01 | Diffusion term uses `D * (delta_t/delta_x)` inside an outer `delta_t` | Effective $D = 0.1$ instead of 1 |
| 01 | Contains a logistic growth term | Not a diffusion-only model, as described |
| 02 | Loop uses `num_step` and `matrix_next`, which the notebook never defines | *Restart & Run All* fails with a `NameError`; it only ran with variables left over from another notebook |
| 02 | `range(num_step)` stops at 1999 | The step-2000 snapshot is never drawn |
| 03, 04 | Growth term is inside the `(D / delta_x**2) * (...)` bracket | Growth rate multiplied by $D$: 1000× too slow in 03, 20× in 04 |
| 05 | Same bracket issue, and `(1 - n/N_Max)` also multiplies the diffusion term | Growth multiplied by $D = 0.2$; diffusion switches off where the tumour is dense |
| 05 | Vessel growth is `Beta*n*(1 - V/V_max)`; the course's model slide has $\beta\, V\, n\,(1 - V/V_{\max})$ | Vessels grow more slowly than in the model as taught |
| 02–05 | All save figures as `matrix_step_{time}.png` in the working folder | Notebooks overwrite each other's images (these files are git-ignored) |

The diagnosis was checked by re-implementing notebook 03's update line: it reproduces every maximum density the notebook printed, from 0.0991 to 0.1384.

---

## Extension: Vessels Set the Carrying Capacity

[`corrected/notebooks/06-vessel-dependent-carrying-capacity.ipynb`](corrected/notebooks/06-vessel-dependent-carrying-capacity.ipynb) makes the vasculature matter. Vessels supply a nutrient (e.g. oxygen) that diffuses into the tissue and is consumed by tumour cells, and the local nutrient level sets the carrying capacity. Vessels grow where tumour cells are hypoxic:

$$\frac{\partial c}{\partial t} = D_c\,\nabla^2 c + s\,V\,(1 - c) - \lambda\, n\, c$$

$$\frac{\partial n}{\partial t} = D\,\nabla^2 n + \alpha_0\, n\,\frac{N_{\max}\,c - n}{N_{\max}}$$

$$\frac{\partial V}{\partial t} = \beta(x)\, n\,(1 - c)\left(1 - \frac{V}{V_{\max}}\right)$$

The mechanism follows Rui Travasso's work. In the multiscale model of Jafari Nivlouei, Soltani, Carvalho, Travasso, Salimpour & Shirani (2021, [doi:10.1371/journal.pcbi.1009081](https://doi.org/10.1371/journal.pcbi.1009081)):
- vessels release nutrients that diffuse into the tissue and are consumed by the cells;
- nutrient-starved cells become hypoxic, stop proliferating and form a necrotic core;
- hypoxic cells secrete VEGF, which recruits new vessels.

In Travasso et al. (2011, [doi:10.1371/journal.pone.0019989](https://doi.org/10.1371/journal.pone.0019989)), hypoxic cells release angiogenic factor until oxygen reaches them. Those are cell-based and phase-field models; the continuum equations above are a simplification of that mechanism, not equations from the papers.

**Result.** Angiogenesis is blocked on the left half ($\beta = 0$) and active on the right ($\beta = 0.5$).
- Once the tumour outgrows the nutrient's reach, its core becomes hypoxic and dies back.
- Where vessels form, the tumour settles at a mean density of **0.45**, against **0.27** where angiogenesis is blocked and in a control run with no angiogenesis anywhere.

| Tumour (top), nutrient = carrying capacity (middle), vessels (bottom) |
|:--:|
| ![Vessel-dependent carrying capacity](corrected/figures/06-vessel-dependent-carrying-capacity-1.png) |
| ![Tumour density with and without angiogenesis](corrected/figures/06-vessel-dependent-carrying-capacity-2.png) |

Parameters are in grid units and chosen for illustration, not calibrated to tissue. [Notebook 09](corrected/notebooks/09-physical-units.ipynb) converts them to physical units.

---

## Extension: New Vessels from a Parent Vessel

[`corrected/notebooks/16-avascular-vascular-switch.ipynb`](corrected/notebooks/16-avascular-vascular-switch.ipynb) asks what model 06 assumes away: in model 06 vessels can appear anywhere, but real tumours first grow without their own blood supply and can grow much larger once new vessels reach them. Model 16 adds an angiogenic factor $g$ (VEGF) and new vessels $V_n$ that sprout from one fixed parent vessel $V_0$ along the left edge ($x < 5$). The tumour starts at $x = 40$ in a closed box 200 cells wide and 400 cells long, with the parent vessel along the long side.

$$\frac{\partial c}{\partial t} = D_c\,\nabla^2 c + s\,(V_0 + V_n)(1 - c) - \lambda_h\, c - \lambda\, n\, c$$

$$\frac{\partial n}{\partial t} = D\,\nabla^2 n + \alpha_0\, n\,\frac{N_{\max}\,c - n}{N_{\max}}$$

$$\frac{\partial g}{\partial t} = D_g\,\nabla^2 g + \sigma\, n\,(1 - c) - \delta\, g - \mu\,(V_0 + V_n)\, g$$

$$\frac{\partial V_n}{\partial t} = D_V\,\nabla^2 V_n - \nabla\cdot\left(\chi\, V_n\, \nabla g\right) + \beta\, V_n\, g\left(1 - \frac{V_0 + V_n}{V_{\max}}\right)$$

- Starved tumour cells release VEGF. New vessels climb its gradient (chemotaxis $\chi$), spread ($D_V$) and multiply where VEGF is present ($\beta$). Vessels consume VEGF.
- Healthy tissue also uses nutrient ($\lambda_h$), so tissue far from vessels is poorly fed.
- This is a continuum form of tumour-induced angiogenesis in the spirit of Anderson & Chaplain (1998, [doi:10.1006/bulm.1998.0042](https://doi.org/10.1006/bulm.1998.0042)) and the mechanisms of Travasso et al. (2011) and Jafari Nivlouei et al. (2021); the equations are a simplification, not taken from those papers.
- Chemotaxis uses a conservative upwind scheme, and the vessel and VEGF updates take adaptive sub-steps so they stay stable. Tests check that the scheme conserves vessels, keeps them non-negative and moves them up the gradient.

**Exploratory criteria and outcomes.** Four runs: angiogenesis *blocked* ($D_V = \chi = \beta = 0$), *active*, *diffusion and chemotaxis without growth* ($\beta = 0$) and *growth only* ($D_V = \chi = 0$).

| Criterion | Result | Value |
|---|:--:|---|
| 1 · The tumour stalls without new vessels (relative growth < 0.002 at the end) | FAIL | 0.0039 |
| 2 · The tumour ends ≥ 25 % larger with angiogenesis | PASS | 11.9× (8,239 vs 695) |
| 3a · Diffusion and chemotaxis without growth stay close to blocked (within 25 % of blocked) | PASS | 1.00× |
| 3b · Vessel growth alone does not help (within 25 % of blocked) | FAIL | 1.55× |
| 4 · Vessels reach the tumour while it is still ≥ 15 cells from the parent vessel | FAIL | tumour edge at x = 5 |

- **Without new vessels** the tumour grows toward its nutrient source, the parent vessel, and then creeps along it. Its outer edge (density 0.05) stays within 28 cells of the left side ($x = 23$ at the end), while its total amount keeps rising slowly. This resembles *vessel co-option*, in which real tumours grow along existing vessels (Kuczynski et al. 2019, [doi:10.1038/s41571-019-0181-9](https://doi.org/10.1038/s41571-019-0181-9)).
- **With new vessels**, which reach the tumour at about $t = 46$, it spreads away from the parent vessel to $x = 116$. It does **not** show vessels migrating across tissue to a distant tumour.
- **Correction to version 1.1.** That version reported that the tumour stalls without new vessels (criterion 1: 0.0018, PASS). It used a 200-cell box, and the tumour had reached both ends of the vessel by $t = 250$; its growth slowed for that reason. In a longer box it keeps growing and the criterion fails. Boxes of 400 and 600 cells agree to better than 0.001 %, and the notebook now stops with an error if a tumour comes near the ends.
- **Separate movement from growth.** The historical `chemotaxis_only` run enables both diffusion and chemotaxis. With growth disabled, that combination gives 1.003× the blocked mass. Growth confined to the parent strip gives 1.55×. The [eight matched controls](corrected/mechanisms/) isolate the two movement terms. With growth enabled, removing chemotaxis changes final mass by less than 1 % (+0.83 %) when vessels also diffuse, and reduces it by 83.7 % when they do not.

![Tumour mass by movement and growth setting](corrected/mechanisms/controls.svg)
- **Checks.** In the active run through t = 60, halving grid spacing changes arrival by one time unit (45 vs 46). The [mass difference](corrected/mechanisms/grid.svg) peaks at 3.51 % relative to the original grid. The t = 300 ratio has no matching fine-grid check, and it is still rising at that time. With hypoxic cell death added, the ratio is 16.9×.
- **How the settings were reached.** The run length ($t = 300$) was chosen after a first run to $t = 150$ failed criterion 1, and the VEGF settings were revised after a code review showed the first design was misleading. Criterion 4 was added at that point, and the box was lengthened later. The notebook reports this history in full.
- **Timing.** The new vessels advance far slower than real sprouts ([notebook 17](corrected/notebooks/17-comparison-with-data.ipynb)), so the timing cannot be directly extrapolated to tissue.

| Tumour without new vessels (top row), then tumour, VEGF and new vessels in the active run. The parent vessel runs along the bottom of each panel. |
|:--:|
| ![Model 16 snapshots](corrected/figures/16-avascular-vascular-switch-1.png) |
| **Left:** tumour amount in the four runs; the dotted line marks vessel arrival. **Right:** how far the tumour reaches from the left side. Only the tumour with new vessels spreads into the tissue. |
| ![Model 16 growth curves and fronts](corrected/figures/16-avascular-vascular-switch-2.png) |
| **Box check:** tumour amount without new vessels in boxes of three lengths. The 200-cell box of version 1.1 made the growth level off. |
| ![Model 16 box length check](corrected/figures/16-avascular-vascular-switch-3.png) |

---

## Analyses

Twelve notebooks in `corrected/notebooks/` (07–18) test how far the models can be trusted, why they behave as they do, and how they compare with measurements:

| Notebook | Question | Answer |
|---|---|---|
| [07 · Γ comparison](corrected/notebooks/07-gamma-comparison.ipynb) | The course notes try Γ = 0, 0.5 and 1 ("how functional the irrigation is"). What changes? | Almost nothing. Γ = 0 is identical to having no vessel growth, and Γ = 0.5 or 1 change the tumour area by at most about 0.2 %, because the boost $V^{\Gamma} - 1$ is still near zero at the advancing edge. Raising the growth *rate* is the wrong lever; raising the *carrying capacity* (06) is the one that matters. |
| [08 · Grid refinement](corrected/notebooks/08-grid-refinement.ipynb) | Is $\Delta x = 1$ fine enough? | No, not for small $D$. Fronts are **4.4×** too fast in model 3, **1.3×** in model 4 and **1.1×** in model 5. Theory predicts the error to within 2–3 %. A spacing no larger than the front width $\sqrt{D/\alpha}$ keeps the error near 5 %. |
| [09 · Physical units](corrected/notebooks/09-physical-units.ipynb) | What are the models in µm and days? | With 10 µm per cell and a 24 h doubling time: grids are 1–2 mm of tissue, growth runs cover 140–290 days, and fronts move 0.6–6 µm/day. Model 06's nutrient reach (80 µm) is about half the ~170 µm measured for oxygen in tumours (Thomlinson & Gray 1955, [doi:10.1038/bjc.1955.55](https://doi.org/10.1038/bjc.1955.55)). |
| [10 · Closed edges](corrected/notebooks/10-no-flux-boundaries.ipynb) | What if the grid does not wrap around? | With no-flux edges the tumour no longer reappears on the far side. Totals change by about 4 % or less, and model 06's result (0.455 vs 0.27) is unchanged. |
| [11 · Convergence check](corrected/notebooks/11-convergence-check.ipynb) | Is model 06's result a numerical artifact? | No. Halving the time step, doubling the nutrient sub-steps or halving the grid spacing (4× more cells) changes the densities by at most 0.0001. |
| [12 · Sensitivity analysis](corrected/notebooks/12-sensitivity-analysis.ipynb) | Which parameters control model 06's outcome? | Angiogenesis raises the sustainable density for every value tested (+37 % to +74 %, comparing the same patch with and without angiogenesis); at the measured oxygen reach (~170 µm) the benefit is +47 % to +63 %. The supply ratio alone sets the density without angiogenesis, the angiogenesis rate sets the benefit until vessels saturate, and proliferation and diffusion barely matter. A derived equilibrium formula predicts the densities without angiogenesis exactly and with full vessels to within 0.01. |
| [13 · Dimensionless form](corrected/notebooks/13-dimensionless-model06.ipynb) | Which combinations of parameters control model 06? | Six groups. Multiplying every rate by 3 gives identical results (to 1e-16), so only the groups matter. The steady state depends on one of them, the supply ratio, which is why proliferation and diffusion didn't matter in 12. |
| [14 · Time course](corrected/notebooks/14-time-course-model06.ipynb) | When do things happen in model 06? | The tumour core starves by t ≈ 8–9. Without angiogenesis starvation spreads to the whole tumour by t = 100; with it, the starved core disappears after t ≈ 10. Angiogenesis takes effect at t ≈ 25, and the whole tumour ends 1.63× larger. Vessels saturate at t = 94. |
| [15 · Morris screening](corrected/notebooks/15-global-sensitivity-morris.ipynb) | Which parameters matter when all of them vary together? | For the benefit of angiogenesis: the vessel ceiling $V_{\max}$ first, then the angiogenesis rate and the supply ratio, with strong interactions between them; the rest matter little. The density without angiogenesis depends on the supply ratio alone. The top three keep the same order across two random seeds; the exact values vary by up to 1.6×. |
| [16 · New vessels from a parent vessel](corrected/notebooks/16-avascular-vascular-switch.ipynb) | What changes when a tumour can recruit new vessels from a nearby one? | Without them it stays in a thin layer along the parent vessel and keeps growing slowly; it does not stall. With them it spreads into the tissue and ends 11.9× larger (16.9× with hypoxic cell death). The tumour is already next to the parent vessel when new vessels arrive; vessels crossing a gap to a distant tumour is **not** shown. Three of five criteria fail and are reported as such. |
| [17 · Comparison with data](corrected/notebooks/17-comparison-with-data.ipynb) | How fast are the model's new vessels compared with real sprouts? | About 0.14 µm/h, roughly 70–180× slower than the measured 10–25 µm/h. The front is more sensitive to the tested increase in growth: 4× growth almost doubles the speed, while 4× chemotaxis adds 10 %. Model 16's timing is therefore not realistic. |
| [18 · Spheroid data fit](corrected/notebooks/18-spheroid-data-fit.ipynb) | Can a nutrient-limited model fitted only to the size of real tumour spheroids predict their dead core? | Partly. Fitted to melanoma spheroids from Browning et al. (2021, [doi:10.7554/eLife.73020](https://doi.org/10.7554/eLife.73020)), it predicts a new starting size with 1.0 % and 2.2 % error in two cell lines. Its forecasts of days 15–21 are less accurate than a logistic curve's. Its dead-core error is 0.098 and 0.102 of the radius against a limit of 0.10, so one cell line passes narrowly and the other fails. The model ties the core to size alone, while the measured core keeps growing after the spheroid stops (WM983b) or appears later than predicted (WM793b). |

| Γ comparison (07): raising the growth rate barely changes the tumour | Grid refinement (08): fronts too fast on a coarse grid |
|:--:|:--:|
| ![Gamma comparison](corrected/figures/07-gamma-comparison-1.png) | ![Grid refinement](corrected/figures/08-grid-refinement-1.png) |
| **Convergence check (11):** model 06 gives the same answer when the numerics are refined | **Sensitivity map (12):** benefit of angiogenesis over nutrient reach and supply ratio |
| ![Convergence check](corrected/figures/11-convergence-check-1.png) | ![Sensitivity map](corrected/figures/12-sensitivity-analysis-2.png) |
| **Dimensionless form (13):** multiplying every rate by 3 gives the same curves in scaled time | **Time course (14):** patch density, whole tumour, starvation and vessels over time |
| ![Dimensionless collapse](corrected/figures/13-dimensionless-model06-1.png) | ![Time course](corrected/figures/14-time-course-model06-1.png) |
| **Morris screening (15):** importance (μ\*) against nonlinearity or interaction (σ), two seeds | **Comparison with data (17):** model vessel front speed against measured sprouts (log scale) |
| ![Morris screening](corrected/figures/15-global-sensitivity-morris-1.png) | ![Vessel speed vs measured sprouts](corrected/figures/17-comparison-with-data-1.png) |

**Spheroid data fit (18):** measured dead core (points) against the prediction from spheroid size alone (lines), and the critical radius the images imply

![Measured and predicted dead core](corrected/figures/18-spheroid-data-fit-2.png)

---

## Limitations

- **Verified, not validated.**
  - The tests and analyses show that the equations are solved correctly (conservation, exact solutions, front speeds, convergence) and that the conclusions are robust within the model.
  - They do not show that the model behaves like a real tumour. No parameter of models 1–6 or 16 is fitted to experimental data.
  - The quantitative links to measurements are:
    - the oxygen penetration length used to set the plausible range of $L$ (Thomlinson & Gray 1955);
    - the sprout speeds compared in notebook 17, which the model misses by about two orders of magnitude;
    - the spheroid measurements in [notebook 18](corrected/notebooks/18-spheroid-data-fit.ipynb). They test nutrient-limited growth in a separate spherical model, not the 2D models or anything about vessels.
- **The spheroid fit has limits of its own.**
  - It uses one dataset with two melanoma cell lines grown in a dish. The group averages had been looked at before the test limits were set, though no model had been fitted.
  - The narrow dead-core pass for WM983b is not robust: it becomes a fail (0.104) when days with a core predicted too early are counted.
- **Vessels are a continuous density, not a network.**
  - There are no individual capillaries, tip cells or blood flow. Only model 16 has a VEGF field.
  - Models 06 and 16 are simplified continuum versions of the mechanisms in the cell-based and phase-field models cited above.
- **Model 16 does not show vessels migrating to a distant tumour.**
  - At detected arrival the tumour edge is at x = 5, adjacent to the parent strip (x < 5). Three of five checks fail, including the stall without new vessels. The horizon and criteria were revised during exploration.
  - Its new vessels are 70–180× slower than measured sprouts, so its timing is not realistic ([notebooks 16](corrected/notebooks/16-avascular-vascular-switch.ipynb) and [17](corrected/notebooks/17-comparison-with-data.ipynb)).
  - Its ratio of 11.9× is measured at t = 300, a run length chosen during exploration, and is still rising then.
- **Physical units rest on two assumptions** (10 µm per grid cell, 24 h doubling time; [notebook 09](corrected/notebooks/09-physical-units.ipynb)).
- **Models 3–5 use a grid that is too coarse** for quantitative front speeds ([notebook 08](corrected/notebooks/08-grid-refinement.ipynb)). Model 06's main result does not have this problem ([notebook 11](corrected/notebooks/11-convergence-check.ipynb)).
- **The domain is a 2D slice** with periodic boundaries by default ([notebook 10](corrected/notebooks/10-no-flux-boundaries.ipynb) compares closed edges).

---

## Installation

```bash
git clone https://github.com/SamDozer/2D-Tumor-Angiogenesis-Simulation.git
cd 2D-Tumor-Angiogenesis-Simulation
pip install -r requirements.txt
```

**Requirements:** Python 3.x, Jupyter Notebook, and the libraries `numpy`, `matplotlib` and `scipy` (installed by the command above).

---

## How to Run

Launch Jupyter and open a notebook from `corrected/notebooks/` or `original/notebooks/`:

```bash
jupyter notebook
```

Run the cells top to bottom (**Kernel → Restart & Run All**). The corrected notebooks are self-contained.
- **Fast:** notebooks 01–10, 13, 14 and 18 run in seconds to a few minutes.
- **Slow:** 11, 12 and 17 take from several minutes to about 20 minutes; 15 and 16 take an hour or more.
- **Originals:** slow (nested Python loops), and the original notebook 02 only runs after another notebook has defined `num_step` and `matrix_next` (see [Known Issues](#known-issues-in-the-original-notebooks)).

### Reproducing everything

One command re-runs every corrected notebook in order and regenerates all results and figures:

```bash
python corrected/scripts/run_all.py            # everything (several hours)
python corrected/scripts/run_all.py --fast     # skip the slow notebooks (11, 12, 15, 16, 17)
python corrected/scripts/run_all.py --check    # also fail if any saved result changes
```

- **Pinned versions.** The Python packages are pinned in `requirements.txt` to the versions the saved results were produced with (Python 3.13).
- **A record for every result.** Each CSV in [`corrected/results/`](corrected/results/) has a `.json` file beside it. That file records the parameters, the random seed (where one is used), the package versions, the git commit, and a SHA-256 fingerprint of the exact `angiogenesis.py` that produced it (and of `spheroid.py` for notebook 18).
- **Checked on every push.** GitHub re-runs the fast notebooks with `--check`, so a code change that alters a saved result makes the build fail.

To regenerate only the gallery images from the notebooks' saved outputs:

```bash
python corrected/scripts/extract_results.py
```

---

## Tests

The corrected notebooks share their numerical code through [`corrected/angiogenesis.py`](corrected/angiogenesis.py). Its tests in `corrected/tests/` check that:
- diffusion conserves the total amount of tumour cells, with both kinds of edges;
- the Laplacian is exact for quadratic functions;
- growth matches the exact logistic solution;
- the extension model's tumour core settles at its derived equilibrium density;
- a refined grid describes the same tumour, and the nutrient update stays stable on it;
- a tumour front approaches the theoretical speed $2\sqrt{D\alpha}$;
- no-flux edges do not wrap around;
- unstable time steps are rejected;
- multiplying every rate by the same factor only changes the time unit (the dimensionless form, notebook 13);
- Morris screening recovers known effects on a test function and is reproducible with a seed;
- the vessel chemotaxis scheme conserves vessels, keeps them non-negative and moves them up the gradient;
- blocked angiogenesis leaves new vessels unchanged;
- model 16 does not depend on the length of its box until the tumour nears the ends, and reports when it does;
- the spheroid model matches its exact solutions, and the fit recovers known parameters from made-up data;
- every results file gets its metadata record, and `run_all.py --check` catches changed results.

Run them with:

```bash
python -m pytest corrected
```

They also run automatically on GitHub after every push (see the badge at the top).

---

## Citation

If you use this work, please cite:

> El-Basiouny, H. M. (2026). *2D Tumor Angiogenesis Simulation* (Version 1.3) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25343293

This DOI always opens the newest version. Each version also has its own DOI, listed on that page; use it to cite one version exactly.

The same details are in [`CITATION.cff`](CITATION.cff), which GitHub's "Cite this repository" button reads.

**Use version 1.2 or later for model 16.** Version 1.1 reported that the tumour stalls without new vessels and ends 12.1× larger with them. The corrected result: without new vessels the tumour stays in a thin layer along the existing vessel and keeps growing slowly; with them it spreads into the tissue and is 11.9× larger at the end of the run ([details](#extension-new-vessels-from-a-parent-vessel)).

---

## Acknowledgments

This project was completed under the guidance of Professor Rui Travasso and Matilde Palmeira. I am deeply grateful for their support and insights, which enabled me to complete this project in under a week. This work was part of the Computational Biology Summer School in Coimbra in September 2024, and it was also the first Python project I built on my own. I'm proud to present this work and look forward to exploring more projects in computational biology and neuroscience in the future.

---

## License

Released under the [MIT License](LICENSE). The two files in [`corrected/data/spheroids/`](corrected/data/spheroids/README.md) come from Browning et al. (2021) and are under CC BY 4.0.
