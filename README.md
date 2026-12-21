# Senolytic selection without proliferation: quantitative dynamics of heterogeneous depletion, reversible survivor protection, and tissue-level replenishment

**Author:** Ari Daniel Bradshaw ([ORCID: 0009-0008-8549-2273](https://orcid.org/0009-0008-8549-2273))  
**Affiliation:** Flygon Labs, Flygon LC, Phoenix, Arizona, USA  
**Date:** December 21, 2026  
**Article type:** Research Article (Computational & Quantitative Biology)  

## Contents

- `02-senolytic-selection-preprint.pdf` — Publication-formatted Research Article preprint PDF (formatted for bioRxiv and Zenodo Preprints with embedded PDF metadata for Google Scholar indexing).
- `02-senolytic-selection-preprint.html` — Self-contained HTML version with Google Scholar (`citation_*`, including `citation_pdf_url`) and Dublin Core meta tags.
- `02-senolytic-selection-manuscript.docx` — Clean journal-submission Word manuscript.
- `manuscript.md` — Full IMRaD Markdown source containing all 11 numbered equations, complete parameter provenance table (Table 1), quantitative benchmarks (Table 2), and 26 DOI-verified references.
- `figures/` — High-resolution 300 DPI PNG and vector SVG files for Figures 1–4.
- `code/` — Reproducible Python simulation package (`senolytic_selection_model.py`), 13 automated verification tests (`test_model.py`), figure builder (`generate_figures.py`), and grid-converged benchmark JSON (`model_summary.json`).
- `requirements.txt`, `CITATION.cff`, & `.zenodo.json` — Reproducibility and citation metadata linked to ORCID `0009-0008-8549-2273`.

## Reproduce All Model Numbers and Figures

```bash
pip install -r requirements.txt
cd code
pytest -v test_model.py
python3 senolytic_selection_model.py
python3 generate_figures.py
```

Requires Python 3.10+, `numpy`, `scipy`, `matplotlib`, and `pytest`.

## License

- Manuscript text and figures: CC BY 4.0
- Companion Python code: Apache-2.0
