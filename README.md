# Senolytic selection without proliferation: why repeated killing can reshape the residual senescent-cell pool

**Author:** Ari Daniel Bradshaw ([ORCID: 0009-0008-8549-2273](https://orcid.org/0009-0008-8549-2273))  
**Affiliation:** Flygon Labs, Flygon LC, Phoenix, Arizona, USA  
**Date:** December 21, 2026  
**Article type:** Perspective & Minimal Quantitative Model  

## Contents

- `02-senolytic-selection-preprint.pdf` — Publication-formatted preprint PDF (ready for bioRxiv, OSF Preprints, and Zenodo Preprints; embedded PDF metadata for Google Scholar indexing).
- `02-senolytic-selection-preprint.html` — Self-contained HTML version with Google Scholar (`citation_*`) and Dublin Core meta tags.
- `02-senolytic-selection-manuscript.docx` — Clean journal-submission Word manuscript (for *Aging Cell* / Wiley ScholarOne).
- `02-senolytic-selection-cover-letter.docx` & `.pdf` — Cover letter for *Aging Cell*.
- `presubmission-inquiry-nature-aging.md` — Optional presubmission inquiry for *Nature Aging*.
- `figures/` — High-resolution 300 DPI PNG and vector SVG files for Figures 1–3.
- `code/` — Reproducible Python simulation model (`senolytic_selection_model.py`), unit tests (`test_model.py`), figure builder (`generate_figures.py`), and verified summary outputs (`model_summary.json`).
- `CITATION.cff` & `.zenodo.json` — Citation metadata linked to ORCID `0009-0008-8549-2273`.

## Reproduce All Model Numbers and Figures

```bash
cd code
pytest -v test_model.py
python3 senolytic_selection_model.py
python3 generate_figures.py
```

Requires Python 3.10+, `numpy`, `scipy`, `matplotlib`, and `pytest`.

## License

- Manuscript text and figures: CC BY 4.0
- Companion Python code: Apache-2.0
