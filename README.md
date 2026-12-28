# LC-MS/MS Lipidomics - 6-week Bioinformatics Self-Study

A six-week guided self-study project exploring how LC-MS/MS lipidomics data are generated, processed, annotated, quantified, and analyzed reproducibly using R and MS-DIAL.

## Learning Objective

Develop a working understanding of how LC-MS/MS data are generated, how algorithms detect, annotate, and quantify lipids, and how to use and explain scientific software and code on real public datasets.

## 6-week Roadmap

| Week | Topic| Key Focus | Status|

| :--- | :--- | :--- | :--- |

| **01**| Literature & experimental foundations | Lipid biochemistry, extraction, study design. LSI checklist | In Progress |

| **02**| Instrument data & Programming | `mzML` arrays, MS1/MS2, TIC/BPC/XIC, R basics (`mzR`) | To do |

| **03**| Peak detection & alignment | Local-max detector, `xcms`(`centWave`), RT correction | To do |

| **04**| Lipid identification & annotation | Candidate generation, cosine matching, MS-DIAL SWATH | To do |

| **05**| Quantification & quality control | Peak integration, internal standards, calibration, QC | To do |

| **06**| Applied analysis on real data | Reproducible R notebook, PCA, report & summary slides | To do |



## Repository Structure

```text

lc-msms-lipidomics-6-weeks

|-- notes/	# Weekly reading notes, What-Why-How map, method notes

|-- scripts/	# Numbered R scripts (01_read_spectra.R 02_peak_detection.R,...)

|-- notebooks/	# Reproducible R Markdown / Quarto notebooks

|-- figures/	# Lightweight output plots (.png) for notes and reports

`-- data/	# Small example/metadata tables only (raw files excluded via .gitignore)
```


