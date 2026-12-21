<div align="center">

# 2T2D-COS of ATR-FTIR spectra of lettuce leaves exposed to iron oxide nanoparticles

**A label-free screening tool for assessing the coating-dependent lettuce leaf responses to iron oxide nanoparticles using two-trace two-dimensional correlation Fourier transform infrared spectroscopy**

[![Paper](https://img.shields.io/badge/paper-10.xxxx%2Fxxxxx-B31B1B.svg)](https://doi.org/10.xxxx/xxxxx)
[![Zenodo](https://img.shields.io/badge/data-10.5281%2Fzenodo.XXXXXXX-1682D4.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![License](https://img.shields.io/badge/code-MIT-9C5A1E.svg)](LICENSE)
[![Data license](https://img.shields.io/badge/data-CC%20BY%204.0-EE9B1E.svg)](https://creativecommons.org/licenses/by/4.0/)
[![Python](https://img.shields.io/badge/python-3.11%2B-2E7D32.svg)](https://www.python.org/)

Supplementary code and data for the article

</div>

---

M. S. Pontes, J. S. Santos, G. J. Arruda, E. F. Santiago, D. B. da Silva, R. Grillo, S. L. Oliveira and A. R. L. Caires, "A label-free screening tool for assessing the coating-dependent lettuce leaf responses to iron oxide nanoparticles using two-trace two-dimensional correlation Fourier transform infrared spectroscopy", *JOURNAL*, 2026. DOI: [TO COMPLETE when assigned by the publisher]

Repository: https://github.com/YOUR-USERNAME/YOUR-REPO

## 1. Overview

This repository contains the Python scripts and the exported result tables used in the article. Lettuce (*Lactuca sativa* L.) leaves were sprayed with uncapped and oleic acid-capped iron oxide nanoparticles (IONPs and IONPs@OA) at 500 mg L⁻¹, and their attenuated total reflectance Fourier transform infrared (ATR-FTIR) spectra were compared with untreated controls by two-trace two-dimensional correlation spectroscopy (2T2D-COS). The contribution is a replicate-validated screening procedure for coating chemistry, not a new correlation formalism.

The scripts cover:

- preprocessing of the spectra and construction of a common wavenumber grid;
- homo-mode 2T2D-COS maps in three spectral windows and hetero-mode maps between the C=O and amide region and the CH stretching region;
- acceptance of each asynchronous cross peak against a replicate-based noise floor, an exact permutation test and a sign consistency check;
- band intensity indices, CH stretching band positions and amide I curve fitting for secondary structure;
- univariate statistics with false discovery rate control, and multivariate PERMANOVA and PERMDISP;
- two-phase Rietveld refinement of the XRD patterns, FTIR band fitting and EDS spectra of the nanoparticles;
- every figure of the article and of the Supporting Information as TIFF at 600 dpi and as editable SVG.

**2T2D-COS convention.** The synchronous and asynchronous intensities are computed as Φ(ν₁,ν₂) = ½[s(ν₁)s(ν₂) + r(ν₁)r(ν₂)] and Ψ(ν₁,ν₂) = ½[s(ν₁)r(ν₂) − r(ν₁)s(ν₂)], where s is the sample and r the reference spectrum, following Noda (2018). A positive Ψ(ν₁,ν₂) means that the intensity ratio I(ν₁)/I(ν₂) is higher in the sample than in the reference. Inverting the assignment of s and r reverses the sign of Ψ and leaves its magnitude and the peak positions unchanged.

**Main result reproduced by the code.** The carboxylate to amide I ratio increased by 8.1 % with uncapped IONPs and decreased by 8.9 % with IONPs@OA relative to the control, and the strongest asynchronous cross peak, between amide I and the antisymmetric carboxylate band, reached 7.9 times the noise floor. Only IONPs@OA shifted the antisymmetric CH₂ stretching band 0.69 cm⁻¹ upward. Both nanoparticles reduced β-turns and increased unordered protein structures. The noise floors and the acceptance thresholds are data dependent and must be recomputed for each data set.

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

## 3. Repository contents

### 3.1 Python scripts

| Script | Description |
| :--- | :--- |
| `prep.py` | Loads the raw spectra of each leaf and preprocesses them with Savitzky-Golay smoothing (21 points, third order), rubber band baseline correction and vector normalization, on a common 0.5 cm⁻¹ grid. Provides `nu2` and the dictionary of preprocessed spectra per treatment. |
| `cos2d.py` | 2T2D-COS kernel. Returns the synchronous and asynchronous matrices of a sample and a reference trace, in homo-mode and in hetero-mode. |
| `t2d_core.py` | Full analysis. Builds the maps of the three homo-mode windows (3000 to 2800, 1800 to 1350 and 1200 to 950 cm⁻¹) and of the hetero-mode pair, estimates the noise floor from the within-treatment leaf pairs, detects the cross peaks and computes the exact permutation p value and the sign consistency of each one. Also runs the reference-inversion identity check and the preprocessing sensitivity test. |
| `t2d_run.py` | Runs `t2d_core.py` for the three comparisons and exports the cross peak list and the noise floors. |
| `bands.py` | Band intensities as the mean absorbance within ±2 cm⁻¹ of each position of Table 1, and the band ratio indices of Figure 3. |
| `extra.py` | CH stretching band positions by the center of gravity of the upper 20 % of each band, log ratio spectra with bootstrap confidence intervals, amide I curve fitting with 13 Gaussian components placed at second derivative minima, and PERMANOVA and PERMDISP. |
| `statkit.py` | Statistical battery. Shapiro-Wilk and Brown-Forsythe screening, then one-way ANOVA, Welch ANOVA or Kruskal-Wallis with Tukey HSD, Games-Howell or Dunn post hoc tests, effect sizes and Benjamini-Hochberg false discovery rate. |
| `coo_sens.py` | Sensitivity of the carboxylate to amide I index to the choice of carboxylate band, to the width of the intensity window and to the quantification method (Table S8). |
| `figs.py`, `fig_maps.py`, `fig_other.py` | Figure drivers. `fig_maps.py` builds the correlation maps, `fig_other.py` the spectra, indices and amide I figures. |
| `figlib.py`, `style.py` | Shared plotting helpers, color palette and export of every figure as TIFF at 600 dpi, SVG and a PNG preview. |
| `tables.py` | Tables of the article and of the Supporting Information, as DOCX and XLSX. |
| `qc.py` | Quality control plots of the raw and preprocessed spectra. |
| `si/rietveld.py` | Two-phase Rietveld refinement of the XRD patterns (inverse spinel Fd-3m and NaCl), with Cu Kα1 and Kα2 radiation, Thompson-Cox-Hastings pseudo-Voigt profile and a ten-term Chebyshev background. |
| `si/analysis.py` | Scherrer and Williamson-Hall analysis of the individual reflections, FTIR band fitting of the nanoparticles and net EDS counts. |
| `si/struct2d.py` | Drawing of the inverse spinel unit cell from the refined parameters. |
| `si/fig_s1.py` | Assembles Figure S1. |

### 3.2 Result tables

| File | Description |
| :--- | :--- |
| `tables/t2d_peaks.csv` | Complete list of the accepted asynchronous cross peaks, with the comparison, the spectral window, ν₁ and ν₂, the band assignments, Φ and Ψ, the ratio of \|Ψ\| to the noise floor, the sign, the sign consistency across leaf pairs, the exact permutation p value, the false discovery rate q value, the intensity ratios of the sample and of the reference, and a plain reading of each peak. |
| `tables/t2d_floors.csv` | Noise floor of each spectral window, as the standard deviation of the asynchronous intensities of the within-treatment leaf pairs and the corresponding 3σ threshold. |
| `tables/indices_stats.csv` | Band ratio indices of each leaf, with the omnibus tests, the post hoc comparisons, the effect sizes and the q values. |
| `tables/amide_fit.csv` | Amide I fit parameters of each spectrum and the resulting secondary structure fractions. |
| `tables/Tables_FTIR_2T2D.xlsx` | All of the above in one workbook, as distributed with the Supporting Information. |

### 3.3 Figures

`figures/` holds every figure of the article and of the Supporting Information as TIFF at 600 dpi and as SVG. The SVG files are editable and keep the text as text.

## 4. Execution order

The scripts write their intermediate results to `out/`, so they must be run in this order the first time.

1. `python src/qc.py` (optional, quality control of the spectra)
2. `python src/t2d_run.py` (maps, cross peaks and noise floors)
3. `python src/extra.py` (CH positions, amide I fitting, PERMANOVA and PERMDISP)
4. `python src/coo_sens.py` (Table S8)
5. `python src/figs.py` (all figures)
6. `python src/tables.py` (all tables)

Steps 5 and 6 need the files written by steps 2 to 4. Figure S1 is built separately with `python src/si/fig_s1.py`, which calls the Rietveld refinement and the FTIR and EDS analyses.

Main options are set at the top of each script, namely the preprocessing routine (`mode`), the spectral windows (`REGIONS`), the grid step of the correlation analysis (`STEP`), the significance threshold and the export switches.

### Evaluation conditions

| Analysis | Conditions |
| :--- | :--- |
| 2T2D-COS maps | Mean spectrum of each treatment, 3 comparisons, 3 homo-mode windows and 1 hetero-mode pair |
| Noise floor | Asynchronous intensities of the 18 within-treatment leaf pairs of each window |
| Cross peak acceptance | Local maximum of \|Ψ\| within an 11 × 11 point neighborhood, above the 3σ threshold of its window, and above the diagonal (ν₁ > ν₂ + 3 cm⁻¹) |
| Permutation test | Exact, over the 70 labelings of the eight spectra of each comparison, smallest attainable p value 0.029 |
| Sign consistency | Sign of Ψ recomputed for the 16 individual leaf pairs of each comparison |
| Univariate statistics | n = 4 leaves per treatment, α = 0.05, Benjamini-Hochberg correction within each family of indices |
| Multivariate statistics | PERMANOVA and PERMDISP with 9999 permutations |

## 5. Reproducibility notes

- The random generator of the bootstrap and of the multivariate permutation tests is seeded, so the reported confidence intervals and p values are reproducible. The 2T2D permutation test is exact and needs no seed.
- The same preprocessing routine is applied to every spectrum, and the sensitivity of the signs of the accepted cross peaks to that routine is reported in the Supporting Information.
- Asynchronous intensities scale with the product of the scaling factors of the two traces. Their signs and zero crossings are invariant to multiplicative scaling, but not to additive offsets, which is why the baseline correction precedes the correlation analysis.
- The noise floors, the acceptance thresholds and the number of accepted cross peaks depend on the number of replicates. They must be recomputed when the design changes.
- The band assignments of Table 1 are interpretations supported by the literature, not identifications. The band at 1397 cm⁻¹ combines the symmetric carboxylate stretching with the symmetric CH₃ bending, which is why the index of Figure 3H uses the antisymmetric carboxylate band at 1594 cm⁻¹.
- Secondary structure fractions are relative areas of the fitted amide I components and are tested on centered log ratio coordinates, since they are compositional data.
- The Rietveld refinement is a custom implementation. Its output was checked against the Scherrer and Williamson-Hall estimates of the crystallite size.

## 6. Citation

If you use this code or these data, please cite the article:

```bibtex
@article{Pontes2026_2T2D_IONPs,
  author  = {Pontes, Montcharles S. and Santos, Jaqueline S. and Arruda, Gilberto J.
             and Santiago, Etenaldo F. and da Silva, Denise B. and Grillo, Renato
             and Oliveira, Samuel L. and Caires, Anderson R. L.},
  title   = {A label-free screening tool for assessing the coating-dependent lettuce
             leaf responses to iron oxide nanoparticles using two-trace two-dimensional
             correlation Fourier transform infrared spectroscopy},
  journal = {JOURNAL},
  year    = {2026},
  note    = {DOI to be completed}
}
```

The 2T2D-COS method should be cited as I. Noda, "Two-trace two-dimensional (2T2D) correlation spectroscopy. A method for extracting useful information from a pair of spectra", *J. Mol. Struct.* **2018**, 1160, 471-478. https://doi.org/10.1016/j.molstruc.2018.01.091

## 7. License and contact


**License:** the code is released under the MIT License. The data are released under CC BY 4.0.

**Authors and affiliations:**

- Montcharles S. Pontes, Samuel L. Oliveira and Anderson R. L. Caires: Optics and Photonics Group, Institute of Physics, Federal University of Mato Grosso do Sul (UFMS), Campo Grande, MS, Brazil.
- Jaqueline S. Santos and Renato Grillo: Environmental Nanochemistry Group, Department of Physics and Chemistry, São Paulo State University (UNESP), Ilha Solteira, SP, Brazil.
- Gilberto J. Arruda and Etenaldo F. Santiago: Plant Resources Study Group, Center for Natural Resources Study (CERNA), Mato Grosso do Sul State University (UEMS), Dourados, MS, Brazil.


**Contact (corresponding author):** S.L. Oliveira (samuel.oliveira@ufms.br); A.R.L. Caires (anderson.caires@ufms.br)

<div align="center">
<sub>Issues and pull requests are welcome.</sub>
</div>
