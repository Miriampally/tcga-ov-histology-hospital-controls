# Histology and CT for ovarian cancer stage in TCGA-OV, with hospital controls

Code, selected slide lists and results tables for the manuscript
"Histology and CT for ovarian cancer stage in TCGA-OV: validation with hospital controls" (working title).

Authors: Miriampally Venkata Raghavendra, Neelapala Anil Kumar.

## What this study does
- Predicts early (FIGO I-II) versus advanced (III-IV) stage from frozen H&E whole-slide images in TCGA-OV.
- Scores models pooled, within hospital, and leave-one-hospital-out (primary), with within-hospital label shuffles.
- Tests per-hospital harmonisation, a power analysis, and bootstrap intervals (done with the
  [siteaware toolkit](https://github.com/Miriampally/siteaware), DOI 10.5281/zenodo.25786377).
- Compares slide-only, CT-only and fused models in 55 patients, checks CT for survival, and audits public ovarian cohorts.

Companion CT study: DOI 10.5281/zenodo.25673319.

## Folders
- `scripts/` - census, slide selection, download, feature extraction, analysis, multimodal, survival and external-cohort audit scripts.
- `selected_slides/` - the fixed slide lists (`selected_slides.csv` 189-slide run, `selected_slides_extended.csv` 488-slide confirmatory run, `selected_slides_ct56.csv` slides for the CT patients) and the slide plan.
- `results/` - results tables from the analyses.

## Order of use
1. `overlap_census.py`, `plan_slides.py` - count slides by hospital and stage, apply the fixed selection rule.
2. `download_slides_parallel.py`, `download_extension.py`, `download_ct_patient_slides.py` - download the selected slides from the GDC (about 123 GB; not included here).
3. `extract_features.py` - EfficientNet-B0 tile features per slide (about 20x, up to 128 tiles).
4. `analyze_slides.py` - tests A, B and C. `multimodal.py`, `survival_check.py` - CT and fusion. `external_census.py` - public-cohort audit.
5. Harmonisation, power and bootstrap: run the scripts in the siteaware repository on the feature file and `selected_slides_extended.csv`.

## Not included
Slide images (public at the GDC, https://portal.gdc.cancer.gov) and extracted slide features (recreate with `extract_features.py`). CT features come from the companion study.

## Data sources
TCGA-OV slides and clinical data: Genomic Data Commons. TCGA-OV CT: The Cancer Imaging Archive (Holback et al., DOI 10.7937/K9/TCIA.2016.NDO1MDFQ).

## Caveats
Within-hospital scoring removes the between-hospital shortcut, not every hospital-specific difference. There are 45 early-stage slides, so intervals are wide. The paper reports a weak signal, not a clinical tool.

## Licence
MIT (see LICENSE).
