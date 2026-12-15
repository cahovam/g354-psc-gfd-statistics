# G354 study

<div style="font-size: 1.2em">

**Gluten-free diet in primary sclerosing cholangitis: a prospective interventional study**

Alena Bohdanecká<sup>1,2*</sup>, Mojmír Hlavatý<sup>2,3*</sup>, Jan Březina<sup>3</sup>, Marie Heczková<sup>1</sup>, Miriam Brátová<sup>1</sup>, Viktoria Mikušová<sup>4</sup>, Vít Dohnálek<sup>1</sup>, Martin Leníček<sup>5</sup>, Petra Polakovičová<sup>1,6</sup>, Jaromír Hradecký<sup>7</sup>, Markéta Ibrahimová<sup>8</sup>, Libor Vítek<sup>9</sup>, Pavel Drastich<sup>3#</sup>, Monika Cahová<sup>1#</sup>

</div>

<sup>*</sup> These authors contributed equally and share first authorship.  
<sup>#</sup> These authors share last authorship.

1. Experimental Medicine Centre, Institute for Clinical and Experimental Medicine (IKEM), Prague
2. First Faculty of Medicine, Charles University, Prague
3. Department of Hepatogastroenterology, Institute for Clinical and Experimental Medicine, Prague
4. Department of Data Analysis, Institute for Clinical and Experimental Medicine, Prague
5. Institute of Medical Biochemistry and Laboratory Diagnostics, First Faculty of Medicine and General University Hospital in Prague, Charles University, Prague
6. Faculty of Science, Charles University, Prague
7. Faculty of Forestry and Wood Sciences, Czech University of Life Sciences, Prague
8. Laboratory of Immunology, Thomayer University Hospital, Prague
9. Laboratory for Research of Liver Diseases and Heme Metabolism, Institute of Medical Biochemistry and Laboratory Diagnostics, First Faculty of Medicine, Charles University, and General University Hospital in Prague

---

**General information**

This repository contains the code needed to reproduce the results of the study *Gluten-free diet in primary sclerosing cholangitis: a prospective interventional study*.

**Corresponding authors:**
- Monika Cahová, Institute for Clinical and Experimental Medicine, Center for Experimental Medicine, Vídeňská 1958, Prague, Czech Republic; tel. +420 26136 5366; [monika.cahova@ikem.cz](mailto:monika.cahova@ikem.cz)
- Pavel Drastich, Institute for Clinical and Experimental Medicine, Center for Experimental Medicine, Vídeňská 1958, Prague, Czech Republic; tel. +420 26136 2139; [pavel.drastich@ikem.cz](mailto:pavel.drastich@ikem.cz)

For questions about the code and analyses, contact [NAME] ([EMAIL]).

📄 **Citation**

[TO BE ADDED]

💾 **Data availability**

- Microbiome sequencing data: PRJEB131336
- Clinical and metabolomic data: Upon request
---

## Report info

The study is a prospective interventional study of a gluten-free diet in patients with primary sclerosing cholangitis (PSC). The visits are V0 and V1 (run-in), then V2 and V3 (on-diet). V1 and V3 are procedural visits and V0 and V2 are routine visits.

📁 **Project structure**

Each analysis folder follows the same pattern. `01_*.py` runs the analysis, `02_*.py` draws the figures, and `functions.py` is the shared module that both scripts use. The scripts read tidy CSV inputs from `--indir`. See the docstring at the top of each script for the input format and usage.

- `g354_ALP/`: longitudinal analysis of the clinical outcomes (ALP).
  - `01_clinical_longitudinal.py`, `02_figures.py`
- `g354_hepatic_outcomes/`: secondary hepatic outcomes. These are the measured parameters (bilirubin, AST, ALT, albumin, platelets, liver stiffness, ELF) and the derived scores (FIB-4, APRI). Model A, Model B, and Benjamini-Hochberg correction within each family.
  - `01_secondary_hepatic.py`, `02_figures.py`, `functions.py`
- `g354_intestinal_outcomes/`: intestinal outcomes.
  - `01_intestinal.py`, `02_plot_intestinal.py`, `functions.py`
- `g354_bile_acids/`: serum bile acids.
  - `01_serum_bile_acids.py`, `02_plot_serum_bile_acids.py`, `functions.py`
- `g354_vocs/`: faecal volatilome (VOC) analysis, following the SAP VOC addendum v1.2. QRILC imputation, PQN + log2 and CLR transformations, paired Wilcoxon tests, PERMANOVA, and predictive models.
  - `01_volatilome_analysis.py`, `02_volatilome_figures.py`, `functions.py`
- `g354_questionnaires/`: patient-reported outcomes.
  - `01_patient_reported.py`, `02_patient_reported_figure.py`, `functions.py`
- `g354_nov26_stool.qmd` / `.html`: stool microbiome analysis (R, Quarto).
- `g354_dec26_biopsies.qmd` / `.html`: mucosal biopsy microbiome analysis (R, Quarto).
- `python_environment.yml`: conda environment for the Python scripts.

⚙️ **Usage**

Create the Python environment:

```bash
conda env create -f python_environment.yml
conda activate <environment name from the yml file>
```

Run an analysis and its figures, for example:

```bash
cd g354_hepatic_outcomes
python 01_secondary_hepatic.py --indir indir
python 02_figures.py --indir indir --out G354_fig_secondary_hepatic
```

The input data are not part of this repository (see **Data availability**).

## Methodology

The full methods are described in the original publication.

- **Design:** within-patient comparisons. Paired nonparametric tests use patients with both visits, and linear mixed models (patient-level random intercept) use all available measurements. All tests are two-sided.
- **Continuous outcomes:**
  - **Model A** estimates the change from V1 to V3. Right-skewed outcomes are modelled on the log scale and reported as % change.
  - **Model B** is a segmented model over V0–V3 with a slope change at V1 and an indicator for procedure visits. The effect is the on-diet slope minus the run-in slope. Model B is supportive only, because the run-in slope can't be separated from the visit-type effect.
- **Primary endpoint:** the proportion of ALP responders among completers (n = 43), with an exact Clopper-Pearson 95% CI. The sensitivity analysis uses all 51 patients and counts missing V3 as non-response. Agreement between the V2 and V3 classifications is measured with Cohen's kappa.
- **Multiplicity:** Benjamini-Hochberg correction within families of related outcomes (see the Supplementary methods).
- **Ordinal outcomes:** exact sign test, V1 vs V3.
- **Serum bile acids:** a tiered censored approach. The primary analysis is a sign test with censoring bounds, confirmed by doubly censored multiple imputation (Rubin pooling) and checked conservatively by holding censored values at their limits.
- **Faecal volatilome:** per-feature and multivariate analyses after imputing features below detection (see the Supplementary methods).
- **Microbiota:**
  - **Faecal (V0–V3):** Models A and B on alpha diversity and the leading principal components of the CLR-transformed data.
  - **Mucosal** (terminal ileum, caecum, descending colon; V1 and V3 only): Model A for each site.
  - **Community-wide change:** PERMANOVA on Aitchison distances (permutations restricted within patients) and a sign-flip test on per-patient shifts.
 
The analyses were done in Python 3.12.16 (`g354_*` folders) and R 4.6.1 (Quarto microbiome reports).

## Results

The code with reported results for **microbiome analysis** can be found:

- [Mucosal microbiota](https://cahovam.github.io/g354-psc-gfd-statistics/g354_biopsies.html)
- [Faecal microbiota](https://cahovam.github.io/g354-psc-gfd-statistics/g354_stool.html)

---

## Acknowledgment

This study was supported by MH CR in cooperation with the Czech Health Research Council under project No. NU22-06-00269, and by MH CR – conceptual development of research organization („Institute for Clinical and Experimental Medicine – IKEM, IN 00023001“). 