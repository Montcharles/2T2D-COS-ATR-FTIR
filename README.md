<div align="center">

# Replicate-validated 2T2D correlation ATR-FTIR analysis

**Coating-Dependent Responses of Lettuce Leaves to Iron Oxide Nanoparticles Resolved by Replicate-Validated Two-Trace 2D Correlation ATR-FTIR Spectroscopy**

[![Paper](https://img.shields.io/badge/paper-10.xxxx%2Fxxxxx-B31B1B.svg)](https://doi.org/10.xxxx/xxxxx)
[![License](https://img.shields.io/badge/license-MIT-9C5A1E.svg)](LICENSE)
[![Python](https://img.shields.io/badge/python-3.11%2B-EE9B1E.svg)](https://www.python.org/)
[![Method](https://img.shields.io/badge/method-Noda%202T2D--COS-2E7D32.svg)](https://doi.org/10.1016/j.molstruc.2018.01.091)

Analysis code for the article

</div>

---

M. S. Pontes, J. S. Santos, G. J. Arruda, E. F. Santiago, R. Grillo, S. L. Oliveira and A. R. L. Caires, "Coating-Dependent Responses of Lettuce Leaves to Iron Oxide Nanoparticles Resolved by Replicate-Validated Two-Trace 2D Correlation ATR-FTIR Spectroscopy", *JOURNAL*, 2026. DOI: [TO COMPLETE when assigned by the publisher]

Repository: [https://github.com/Montcharles/2T2D-COS-ATR-FTIR/]

## 1. Overview

This repository contains the Python code used in the article, so that the analysis can be reproduced and applied to other data sets. **The infrared spectra of our leaves are not distributed here.** The scripts run on any pair or set of spectra provided in the input format of Section 3, and a generator of synthetic spectra is included so that the whole pipeline can be executed without them.

The code implements a replicate-validated two-trace two-dimensional correlation (2T2D-COS) workflow. A cross peak is accepted only when it clears a noise floor estimated from the within-treatment replicate pairs, an exact permutation test, and a sign consistency check across all individual replicate pairs, so the maps are not read from a single pair of mean spectra.

The scripts cover:

- preprocessing of the spectra and construction of a common wavenumber grid;
- homo-mode 2T2D-COS maps in three spectral windows and hetero-mode maps between the C=O and amide region and the CH stretching region;
- acceptance of each asynchronous cross peak against the noise floor, the permutation test and the sign consistency check;
- band intensity indices, CH stretching band positions and amide I curve fitting for secondary structure;
- univariate statistics with false discovery rate control, and multivariate PERMANOVA and PERMDISP;
- two-phase Rietveld refinement of XRD patterns, FTIR band fitting and EDS spectra of the nanoparticles;
- export of every figure as TIFF at 600 dpi and as editable SVG, and of every table as DOCX and XLSX.

**2T2D-COS convention.** The synchronous and asynchronous intensities are computed as Φ(ν₁,ν₂) = ½[s(ν₁)s(ν₂) + r(ν₁)r(ν₂)] and Ψ(ν₁,ν₂) = ½[s(ν₁)r(ν₂) − r(ν₁)s(ν₂)], where s is the sample and r the reference spectrum, following Noda (2018). A positive Ψ(ν₁,ν₂) means that the intensity ratio I(ν₁)/I(ν₂) is higher in the sample than in the reference. Inverting the assignment of s and r reverses the sign of Ψ and leaves its magnitude and the peak positions unchanged.

> **Note.** The noise floors, the acceptance thresholds and the number of accepted cross peaks are data dependent. They must be recomputed for every data set, and the values reported in the article are specific to it.

## 2. Requirements

Python 3.11 or later, with the packages listed in `requirements.txt`.

| Package | Tested version | Used for |
| :--- | :--- | :--- |
| numpy | 2.5 | array arithmetic and the correlation kernel |
| scipy | 1.18 | Savitzky-Golay filtering, curve fitting, false discovery control |
| pandas | 3.0 | result tables |
| matplotlib | 3.11 | figures |
| pingouin | 0.7 | ANOVA, Welch ANOVA, Kruskal-Wallis and post hoc tests |
| scikit-learn | 1.9 | distance matrices for PERMANOVA and PERMDISP |
| python-docx and openpyxl | current | DOCX and XLSX export |

```bash
git clone https://github.com/YOUR-USERNAME/YOUR-REPO.git
cd YOUR-REPO
python -m venv .venv && source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

## 3. Input data

### 3.1 Format

One CSV file per treatment, in `data/`. The first column holds the wavenumber in cm⁻¹, and each remaining column holds the absorbance of one replicate. Wavenumbers may be ascending or descending, and all files must share the same axis.

```text
wavenumber,R1,R2,R3,R4
4000.0,0.0421,0.0417,0.0416,0.0417
3999.5,0.0417,0.0415,0.0414,0.0417
...
```

File names, treatment labels and replicate names are set at the top of `src/prep.py`:

```python
GROUPS = ['Control', 'IONPs', 'IONPs@OA']
FILES  = {'Control': 'control.csv', 'IONPs': 'ionps.csv', 'IONPs@OA': 'ionps_oa.csv'}
REPS   = ['R1', 'R2', 'R3', 'R4']
```

Any number of treatments and replicates can be used. The comparisons are listed in `COMPS` in `src/t2d_core.py`, the spectral windows in `REGIONS`, and the grid step of the correlation analysis in `STEP`.

### 3.2 Demo data

```bash
python src/make_demo_data.py
```

This writes three CSV files of synthetic spectra to `data/demo/`, with bands at the positions used in the article and small treatment-dependent factors, so that the pipeline runs end to end and the output format can be inspected. **These spectra are a format example and a smoke test. They are not measured data and carry no biological meaning.** Replace them with your own spectra before interpreting anything.

## 4. Repository contents

```text
.
├── data/
│   └── demo/                # synthetic spectra written by make_demo_data.py
├── src/
│   ├── make_demo_data.py
│   ├── prep.py
│   ├── cos2d.py
│   ├── t2d_core.py
│   ├── t2d_run.py
│   ├── bands.py
│   ├── extra.py
│   ├── statkit.py
│   ├── coo_sens.py
│   ├── figs.py
│   ├── figlib.py
│   ├── tables.py
│   ├── qc.py
│   └── si/                  # nanoparticle characterization
├── out/                     # intermediate results, created on the first run
├── figures/                 # TIFF at 600 dpi and SVG
├── tables/                  # DOCX and XLSX
├── requirements.txt
├── LICENSE
└── README.md
```

| Script | Description |
| :--- | :--- |
| `make_demo_data.py` | Generates the synthetic spectra of Section 3.2. |
| `prep.py` | Loads the spectra and preprocesses them with Savitzky-Golay smoothing (21 points, third order), rubber band baseline correction and vector normalization over the biochemical regions, on a common 0.5 cm⁻¹ grid. |
| `cos2d.py` | 2T2D-COS kernel. Returns the synchronous and asynchronous matrices of a sample and a reference trace, in homo-mode and in hetero-mode. |
| `t2d_core.py` | Full analysis. Builds the maps of the three homo-mode windows (3000 to 2800, 1800 to 1350 and 1200 to 950 cm⁻¹) and of the hetero-mode pair, estimates the noise floor from the within-treatment replicate pairs, detects the cross peaks, and computes the exact permutation p value and the sign consistency of each one. Also runs the reference-inversion identity check and the preprocessing sensitivity test. |
| `t2d_run.py` | Runs the analysis for every comparison and exports the cross peak list and the noise floors. |
| `bands.py` | Band intensities as the mean absorbance within ±2 cm⁻¹ of each nominal position, and the band ratio indices. |
| `extra.py` | CH stretching band positions by the center of gravity of the upper 20 % of each band, log ratio spectra with bootstrap confidence intervals, amide I curve fitting with Gaussian components placed at second derivative minima, and PERMANOVA and PERMDISP. |
| `statkit.py` | Statistical battery. Shapiro-Wilk and Brown-Forsythe screening, then one-way ANOVA, Welch ANOVA or Kruskal-Wallis with Tukey HSD, Games-Howell or Dunn post hoc tests, effect sizes and Benjamini-Hochberg false discovery rate. |
| `coo_sens.py` | Sensitivity of the carboxylate to amide I index to the choice of carboxylate band, to the width of the intensity window and to the quantification method. |
| `figs.py`, `figlib.py` | Figure drivers, shared plotting helpers, color palette, and export as TIFF at 600 dpi, SVG and a PNG preview. |
| `tables.py` | Result tables as DOCX and XLSX. |
| `qc.py` | Quality control plots of the raw and preprocessed spectra. |
| `si/rietveld.py` | Two-phase Rietveld refinement of XRD patterns (inverse spinel Fd-3m and NaCl), with Cu Kα1 and Kα2 radiation, Thompson-Cox-Hastings pseudo-Voigt profile and a ten-term Chebyshev background. |
| `si/analysis.py` | Scherrer and Williamson-Hall analysis of the individual reflections, FTIR band fitting of the nanoparticles, and net EDS counts. |
| `si/struct2d.py` | Drawing of the inverse spinel unit cell from the refined parameters. |
| `si/fig_s1.py` | Assembles the nanoparticle characterization figure. |

## 5. Execution order

The scripts write their intermediate results to `out/`, so they must be run in this order the first time.

1. `python src/make_demo_data.py` (only to run on the synthetic spectra)
2. `python src/qc.py` (optional, quality control of the spectra)
3. `python src/t2d_run.py` (maps, cross peaks and noise floors)
4. `python src/extra.py` (CH positions, amide I fitting, PERMANOVA and PERMDISP)
5. `python src/coo_sens.py` (sensitivity of the carboxylate index)
6. `python src/figs.py` (all figures)
7. `python src/tables.py` (all tables)

Steps 6 and 7 need the files written by steps 3 to 5. The nanoparticle characterization figure is built separately with `python src/si/fig_s1.py`, which calls the Rietveld refinement and the FTIR and EDS analyses, and needs XRD and EDS files of its own.

Main options are set at the top of each script, namely the preprocessing routine, the spectral windows, the grid step of the correlation analysis, the significance threshold and the export switches.

### Analysis settings used in the article

| Step | Setting |
| :--- | :--- |
| Preprocessing | Savitzky-Golay, 21 points, third order; rubber band baseline; vector normalization over 950 to 1800 and 2800 to 3000 cm⁻¹ |
| Correlation grid | 1 cm⁻¹ |
| Homo-mode windows | 3000 to 2800, 1800 to 1350 and 1200 to 950 cm⁻¹ |
| Hetero-mode pair | 1800 to 1350 cm⁻¹ against 3000 to 2800 cm⁻¹ |
| Noise floor | 3σ of the asynchronous intensities of the within-treatment replicate pairs of each window |
| Cross peak acceptance | Local maximum of \|Ψ\| within an 11 × 11 point neighborhood, above the 3σ threshold of its window, and above the diagonal (ν₁ > ν₂ + 3 cm⁻¹) |
| Permutation test | Exact, over all labelings of the spectra of each comparison |
| Sign consistency | Sign of Ψ recomputed for every individual replicate pair |
| Univariate statistics | α = 0.05, Benjamini-Hochberg correction within each family of indices |
| Multivariate statistics | PERMANOVA and PERMDISP with 9999 permutations |

## 6. Notes on the method

- Asynchronous intensities scale with the product of the scaling factors of the two traces. Their signs and zero crossings are invariant to multiplicative scaling, but not to additive offsets, which is why the baseline correction precedes the correlation analysis.
- The same preprocessing routine must be applied to every spectrum. `t2d_core.py` also recomputes the signs of the accepted cross peaks under alternative routines, as a sensitivity check.
- The noise floor and the smallest attainable permutation p value depend on the number of replicates. With few replicates the permutation test saturates, and the sign consistency across replicate pairs carries most of the evidence.
- Band assignments are interpretations supported by the literature, not identifications. Overlapping contributions must be considered, as for the band near 1397 cm⁻¹, which combines the symmetric carboxylate stretching with the symmetric CH₃ bending.
- Secondary structure fractions are relative areas of the fitted amide I components and are tested on centered log ratio coordinates, since they are compositional data.
- The random generator of the bootstrap and of the multivariate permutation tests is seeded, so those results are reproducible. The 2T2D permutation test is exact and needs no seed.
- The Rietveld refinement is a custom implementation. Its output should be checked against the Scherrer and Williamson-Hall estimates of the crystallite size.

## 7. Citation

If you use this code, please cite the article:

```bibtex
@article{Pontes2026_2T2D_IONPs,
  author  = {Pontes, Montcharles S. and Santos, Jaqueline S. and Arruda, Gilberto J.
             and Santiago, Etenaldo F. and Grillo, Renato and Oliveira, Samuel L.
             and Caires, Anderson R. L.},
  title   = {Coating-Dependent Responses of Lettuce Leaves to Iron Oxide Nanoparticles
             Resolved by Replicate-Validated Two-Trace 2D Correlation ATR-FTIR Spectroscopy},
  journal = {JOURNAL},
  year    = {2026},
  note    = {DOI to be completed}
}
```

The 2T2D-COS method should be cited as I. Noda, "Two-trace two-dimensional (2T2D) correlation spectroscopy. A method for extracting useful information from a pair of spectra", *J. Mol. Struct.* **2018**, 1160, 471-478. https://doi.org/10.1016/j.molstruc.2018.01.091

## 8. Funding, license and contact

**Funding:** [TO COMPLETE with the grant numbers of CNPq, CAPES and Fundect]

**License:** MIT License. See [LICENSE](LICENSE).

**Authors and affiliations:**

- Montcharles S. Pontes, Samuel L. Oliveira and Anderson R. L. Caires: Optics and Photonic Group, Institute of Physics, Federal University of Mato Grosso do Sul (UFMS), Campo Grande, MS, Brazil.
- Jaqueline S. Santos and Renato Grillo: Environmental Nanochemistry Group, Department of Physics and Chemistry, São Paulo State University (UNESP), Ilha Solteira, SP, Brazil.
- Gilberto J. Arruda and Etenaldo F. Santiago: Plant Resources Study Group, Center for Natural Resources Study (CERNA), Mato Grosso do Sul State University (UEMS), Dourados, MS, Brazil.

**Corresponding authors:** S. L. Oliveira (samuel.oliveira@ufms.br) and A. R. L. Caires (anderson.caires@ufms.br)

**Code maintained by:** M. S. Pontes (montcharles.pontes@gmail.com)

<div align="center">
<sub>Issues and pull requests are welcome.</sub>
</div>
