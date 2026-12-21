# Upload & Google Scholar Checklist — Paper 02

**Manuscript:** Senolytic selection without proliferation: why repeated killing can reshape the residual senescent-cell pool  
**Author:** Ari Daniel Bradshaw  
**ORCID:** `0009-0008-8549-2273` (`https://orcid.org/0009-0008-8549-2273`)  
**Prepared:** December 21, 2026  

---

## Step 1 — 10-Minute Author Read-Through (Do This First)

Before uploading anything publicly under your name:
1. Open `02-senolytic-selection-preprint.pdf` and read it once front-to-back (~3,400 words).
2. Confirm you are comfortable defending:
   - The four mechanisms (ecological depletion, drug-induced reversible state protection, pre-senescence bias, post-senescent escape).
   - The exact state-memory ratchet threshold: $\Delta t_{\text{crit}} = \tau_R \ln[(1-\kappa_R)/(1-\kappa_S)]$.
   - Why cancer adaptive therapy breaks in non-dividing senescent cells (no competitive suppression when $r=0$).
   - The Declarations (CRediT, Flygon LC affiliation, no external funding, AI-assistance disclosure).

---

## Step 2 — Publish the Companion Code Repo & Mint a Zenodo DOI (5 min)

1. Create a public GitHub repo under `Flygon-LC` (e.g. `Flygon-LC/senolytic-selection-model`) and push the contents of this `release/` folder (`README.md`, `CITATION.cff`, `.zenodo.json`, `code/`, `figures/`, `manuscript.md`).
2. Enable the repo in your Zenodo–GitHub integration (`https://zenodo.org/account/settings/github/`).
3. Create GitHub release tag **`v1.0.0`** → Zenodo automatically mints a permanent **DOI** linked to your ORCID **`0009-0008-8549-2273`**.
4. *(Optional)* Add that Zenodo DOI to the Data & Code Availability sentence before uploading to bioRxiv/journals.

---

## Step 3 — Upload Preprint for Google Scholar Indexing (Pick bioRxiv + Zenodo Preprint)

### Option A (Highest Biology Credibility): **bioRxiv** (`https://submit.biorxiv.org`)
- **Subject Area:** *Cell Biology* or *Bioinformatics* / *Systems Biology* (Hypothesis/Modeling paper with reproducible code).
- **Upload:** `02-senolytic-selection-preprint.pdf` (single compiled PDF with inline Figures 1–3).
- **Author ORCID:** Enter **`0009-0008-8549-2273`** and link your ORCID account.
- **License:** **CC BY 4.0** (recommended for open academic citation).
- **Google Scholar:** bioRxiv preprints are automatically crawled by Google Scholar typically within **3–10 days** of posting.

### Option B (Guaranteed Instant DOI, Zero Gatekeeping): **Zenodo Preprints** (`https://zenodo.org/uploads/new`) or **OSF Preprints** (`https://osf.io/preprints/`)
- **CRITICAL for Google Scholar:** Upload `02-senolytic-selection-preprint.pdf` as **Resource Type: `Publication` → `Preprint`** (not just a software archive!), with:
  - **Title:** `Senolytic selection without proliferation: why repeated killing can reshape the residual senescent-cell pool`
  - **Creator:** `Bradshaw, Ari Daniel` · ORCID `0009-0008-8549-2273` · Affiliation `Flygon Labs, Flygon LC`
  - **Publication date:** `2026-12-21`
  - **License:** `CC BY 4.0`
- *(Tip: If posting to bioRxiv first, wait ~2–4 days for bioRxiv screening before double-posting as a separate Zenodo Preprint so you don't split citations across two DOIs—use Zenodo for the code archive DOI and bioRxiv for the paper DOI! If bioRxiv declines on "Perspective without new wet-lab data", immediately publish the PDF directly as a Zenodo Preprint / OSF Preprint so you still get a DOI + Google Scholar indexing.)*

---

## Step 4 — Connect ORCID & Claim on Google Scholar

1. **ORCID (`https://orcid.org/0009-0008-8549-2273`):** Add the bioRxiv or Zenodo DOI under **Works** (usually auto-imports via Crossref/DataCite once linked).
2. **Google Scholar (`https://scholar.google.com/citations`):**
   - Sign in and create/verify your Scholar profile (`Ari Daniel Bradshaw`, Affiliation: `Flygon Labs, Flygon LC`, verified email domain `@flygonlc.com` if desired—note Scholar requires an institutional/organizational email domain to appear publicly in author search results, and `@flygonlc.com` works!).
   - Once the preprint is indexed (typically 1–3 weeks), click **+** → **Add articles** and claim it (or add manually with the bioRxiv/Zenodo DOI link).

---

## Step 5 — Journal Submission (Peer Review)

- **Optional high-shot first (takes 2 minutes):** Send `presubmission-inquiry-nature-aging.md` to ***Nature Aging*** editorial presubmission portal to ask if they want to see the full Perspective.
- **Primary peer-reviewed target:** Submit to ***Aging Cell*** (Wiley Research Exchange / ScholarOne) as a **Perspective**:
  - Manuscript file: `02-senolytic-selection-manuscript.docx`
  - Cover letter: `02-senolytic-selection-cover-letter.docx` (or `.pdf`)
  - High-resolution figures: `figures/figure-1-selection.png`, `figures/figure-2-model-dynamics.png`, `figures/figure-3-experiment-and-decision.png` (300 DPI PNG + vector SVGs included).
