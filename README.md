![Conformable SIR](assets/banner.svg)

<h1 align="center">🧬 Reproducible Conformable SIR Dynamics on Time Scales</h1>

<p align="center">
  <b>Computational companion to</b><br>
  <i>Exact Solution and Stability Analysis of Conformable Dynamic SIR Model on Time Scales</i><br><br>
  <b>Mahammad Khuddush</b> · Svetlin G. Georgiev · Jervin Zen Lobo · Sanket Tikare
</p>

<p align="center">
  <a href="https://github.com/Khuddush89/Conformable-SIR-TimeScales/actions/workflows/reproducibility.yml"><img alt="Reproducibility" src="https://img.shields.io/github/actions/workflow/status/Khuddush89/Conformable-SIR-TimeScales/reproducibility.yml?branch=main&style=for-the-badge&logo=githubactions&logoColor=white&label=Reproducibility"></a>
  <img alt="Python 3.11+" src="https://img.shields.io/badge/Python-3.11%2B-3776AB?style=for-the-badge&logo=python&logoColor=white">
  <img alt="85 of 85 checks" src="https://img.shields.io/badge/Checks-85%2F85-16A34A?style=for-the-badge&logo=pytest&logoColor=white">
  <img alt="2000 positivity trials" src="https://img.shields.io/badge/Positivity-2000%2F2000-059669?style=for-the-badge&logo=checkmarx&logoColor=white">
</p>

<p align="center">
  <img alt="Five figures" src="https://img.shields.io/badge/Figures-5-7C3AED?style=for-the-badge&logo=plotly&logoColor=white">
  <img alt="PDF SVG PNG" src="https://img.shields.io/badge/Exports-PDF%20%7C%20SVG%20%7C%20600dpi%20PNG-2563EB?style=for-the-badge">
  <img alt="Reproducible research" src="https://img.shields.io/badge/Reproducible-Research-F97316?style=for-the-badge&logo=researchgate&logoColor=white">
  <img alt="MIT license" src="https://img.shields.io/badge/License-MIT-F59E0B?style=for-the-badge&logo=opensourceinitiative&logoColor=white">
</p>

<p align="center">
  <a href="https://github.com/Khuddush89"><img alt="GitHub profile" src="https://img.shields.io/badge/GitHub-Khuddush89-181717?style=flat-square&logo=github&logoColor=white"></a>
  <a href="https://orcid.org/0000-0002-1236-8334"><img alt="ORCID" src="https://img.shields.io/badge/ORCID-0000--0002--1236--8334-A6CE39?style=flat-square&logo=orcid&logoColor=white"></a>
  <img alt="Year" src="https://img.shields.io/badge/Research-2026-DB2777?style=flat-square&logo=googlescholar&logoColor=white">
</p>

<p align="center">
  <a href="#reproduce"><img src="assets/button-run.svg" alt="Reproduce"></a>
  <a href="#gallery"><img src="assets/button-gallery.svg" alt="Figure gallery"></a>
  <a href="#verification"><img src="assets/button-checks.svg" alt="Verification"></a>
  <a href="code/output/example_values.json"><img src="assets/button-data.svg" alt="Numerical data"></a>
</p>

> [!IMPORTANT]
> **Repository scope.** This repository contains the computational model, verification scripts, numerical outputs, figure data and publication figures. The research manuscript, LaTeX source and article PDF are intentionally **not included**.

---

## 🌈 Repository at a glance

<table>
<tr>
<td align="center" width="25%"><b>🧮 85 / 85</b><br>deterministic checks</td>
<td align="center" width="25%"><b>🛡️ 2000 / 2000</b><br>positivity trials</td>
<td align="center" width="25%"><b>🖼️ 5 figures</b><br>PDF · SVG · PNG · NPZ</td>
<td align="center" width="25%"><b>🔐 Clean release</b><br>no manuscript source</td>
</tr>
</table>

| Label | Purpose | Status |
|---|---|---|
| 🟦 **MODEL** | Conformable SIR dynamics on general time scales | Included |
| 🟩 **VERIFY** | Closed form, recurrence, residual, stability and population checks | Included |
| 🟪 **FIGURES** | Reproducible publication graphics and raw NPZ arrays | Included |
| 🟧 **DATA** | Recorded outputs and machine-readable numerical values | Included |
| 🟥 **MANUSCRIPT** | Article source and submitted PDF | **Excluded by design** |

---

## 🔬 Scientific scope

The repository accompanies a study of a conformable dynamic SIR model formulated on time scales. The computational layer verifies exact and recurrence-based solutions, positivity conditions, population identities, stability estimates, threshold behaviour and representative dynamics on discrete, hybrid, quantum and continuous settings.

> [!NOTE]
> Numerical checks are reproducibility and consistency tests. They support the computations reported in the study but do not replace the mathematical proofs.

---

## 📦 Repository map

```text
Conformable-SIR-TimeScales/
│
├── 🧠 code/
│   ├── csir.py                  # model + solvers
│   ├── verify.py                # 85 deterministic checks
│   ├── positivity.py            # 2,000 positivity trials
│   ├── example_numbers.py       # numerical values used in examples
│   ├── figdata.py               # arrays underlying all figures
│   ├── figures.py               # rendering layer
│   ├── palette_check.py         # colour-accessibility audit
│   ├── requirements.txt
│   ├── requirements-lock.txt
│   └── output/                  # recorded logs and JSON outputs
│
├── 🎨 figures/
│   ├── fig1_discrete.*
│   ├── fig2_weekscale.*
│   ├── fig3_quantum.*
│   ├── fig4_beta.*
│   └── fig5_positivity.*
│
├── ✨ assets/                   # banner, buttons and section graphics
├── ⚙️ .github/workflows/       # automated reproducibility checks
├── 📚 CITATION.cff
├── 📄 LICENSE
├── 🔐 MANIFEST.sha256
├── 🛠️ Makefile
└── 🌈 README.md
```

---

<a id="reproduce"></a>

![Reproduce](assets/heading-reproduce.svg)

## 🚀 One-command reproduction

### 🪟 Windows 10 / 11

```bat
py -3.12 -m venv .venv
.venv\Scripts\activate
python -m pip install --upgrade pip
python -m pip install -r code\requirements-lock.txt
python code\verify.py
python code\positivity.py
python code\example_numbers.py
python code\figdata.py figures
python code\figures.py
python code\palette_check.py
```

### 🐧 Linux / macOS

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r code/requirements-lock.txt
make
python code/palette_check.py
```

> [!TIP]
> For the fastest scientific check, run `python code/verify.py`. For a complete visual reproduction, install the locked requirements and then regenerate the figures.

### 🎯 Individual checks

```bash
python code/verify.py            # 85 deterministic checks
python code/positivity.py        # 2,000 admissible one-step trials
python code/example_numbers.py   # numerical values quoted in examples
python code/figdata.py figures   # compare figure arrays with stored NPZ data
python code/figures.py           # regenerate all five figures
python code/palette_check.py     # colour-vision and contrast audit
```

Outputs are written to `code/output/` and `figures/`. Figure exports omit timestamps. Numerical comparisons use explicit tolerances so the reproducibility checks remain transparent.

---

<a id="verification"></a>

![Verification](assets/heading-verification.svg)

## ✅ Verification dashboard

| Check | Recorded result | Purpose |
|---|---:|---|
| 🧮 Deterministic tests | **85 / 85 passed** | exact solution, recurrence, residuals, normalisation, thresholds, stability |
| 🛡️ Random positivity tests | **2,000 / 2,000 passed** | admissible one-step positivity conditions |
| 📊 Figure data | **5 / 5 matched** | regenerated arrays vs stored NPZ references |
| 🎯 Figure tolerance | `rtol=1e-13`, `atol=1e-14` | strict numerical comparison before rendering |
| 🧪 Dense-flow comparison | DOP853 cross-check | independent continuous integration comparison |

The deterministic suite compares explicit formulas with recurrence-based solutions and independent dense integration. It also checks equation residuals, population sums, normalisation, threshold multipliers, final-size identities and subcritical stability estimates.

### 🤖 GitHub Actions

Every push to `main` and every pull request automatically installs the locked environment and runs the core verification suite. The workflow file is located at `.github/workflows/reproducibility.yml`.

---

<a id="gallery"></a>

![Explore the figures](assets/heading-gallery.svg)

## 🖼️ Figure gallery

Every time panel displays the underlying time scale in a strip below the axis. Isolated points are shown by dots and dense blocks by solid bars. Data appear only where the time scale exists.

| Time scale / parameter | Visual role |
|---|---|
| 🔵 **Discrete** `ℤ` | stacked node values, total population and normalised fractions |
| 🟢 **Hybrid** `⋃ₖ[7k,7k+5]` | exact continuous flow on working-week blocks plus jumps across gaps |
| 🟣 **Quantum** `1.2^ℕ₀` | node-only dynamics with graininess-dependent transmission/removal comparison |
| 🟠 **Conformable order** `β` | parameter dependence across continuous `β` values |
| 🔴 **Positivity regions** | admissibility regions and representative first updates |

| Discrete `ℤ` | Hybrid weekdays/weekends |
|---|---|
| ![Discrete](figures/fig1_discrete.png) | ![Hybrid](figures/fig2_weekscale.png) |

| Quantum `1.2^ℕ₀` | Conformable order `β` |
|---|---|
| ![Quantum](figures/fig3_quantum.png) | ![Order](figures/fig4_beta.png) |

<p align="center">
  <img src="figures/fig5_positivity.png" alt="Positivity regions" width="92%">
</p>

Each figure is supplied in **PDF**, **SVG**, **600-dpi PNG**, and **NPZ** data form. `code/figdata.py` computes the plotted arrays and `code/figures.py` controls only the presentation layer.

---

![Colour with purpose](assets/heading-palette.svg)

## 🎨 Colour palette and accessibility

<p align="center">
  <img alt="S susceptible" src="https://img.shields.io/badge/S%20susceptible-%231D4ED8-1D4ED8?style=for-the-badge">
  <img alt="I infected" src="https://img.shields.io/badge/I%20infected-%23DC2626-DC2626?style=for-the-badge">
  <img alt="R removed" src="https://img.shields.io/badge/R%20removed-%23059669-059669?style=for-the-badge">
  <img alt="N total" src="https://img.shields.io/badge/N%20total-%231F2937-1F2937?style=for-the-badge">
</p>

The compartment colours are reinforced with marker shapes and direct labels, so interpretation never depends on colour alone. The palette audit simulates dichromacy and reports pairwise distances and contrast statistics in [`code/output/palette_check.txt`](code/output/palette_check.txt).

---

## 📂 Numerical outputs

Useful machine-readable outputs are available directly in the repository:

- 📌 [`example_values.json`](code/output/example_values.json) for numerical values used in examples
- 📌 [`verification_summary.json`](code/output/verification_summary.json) for verification results
- 📌 [`verify_output.txt`](code/output/verify_output.txt) for the deterministic test log
- 📌 [`positivity_output.txt`](code/output/positivity_output.txt) for positivity trials
- 📌 [`figure_data_check.txt`](code/output/figure_data_check.txt) for NPZ agreement
- 📌 [`environment.json`](code/output/environment.json) for the recorded computational environment

---

## 🔐 Integrity and release policy

> [!WARNING]
> Do **not** add the journal manuscript, submission PDF, reviewer-response source or LaTeX project to this repository unless you deliberately decide to make those materials public.

The supplied `.gitignore` excludes common manuscript and LaTeX paths and files. `MANIFEST.sha256` provides SHA-256 checksums for the reproducibility package.

---

## 👥 Authors

| Author | Role in this repository |
|---|---|
| **Mahammad Khuddush** | lead repository author and reproducibility package |
| **Svetlin G. Georgiev** | co-author |
| **Jervin Zen Lobo** | co-author |
| **Sanket Tikare** | co-author |

Full citation metadata and ORCID information are stored in [`CITATION.cff`](CITATION.cff).

---

## 📚 Citation

GitHub can read `CITATION.cff` and display a **Cite this repository** option. If you use the software or numerical results, please cite the associated research article when its final bibliographic details are available.

```text
Exact Solution and Stability Analysis of Conformable Dynamic SIR Model on Time Scales
Mahammad Khuddush, Svetlin G. Georgiev, Jervin Zen Lobo, Sanket Tikare
2026
```

---

## 📄 License

The computational code is released under the **MIT License**. Figure rights remain with the authors as stated in the supplied license information.

---

<p align="center">
  <b>⭐ If this reproducibility package is useful, you can star the repository.</b><br>
  <sub>Built for transparent mathematical modelling, verification and reproducible research.</sub>
</p>
