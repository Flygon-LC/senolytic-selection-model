# Cover Letter

**Target:** Editor-in-Chief, *Aging Cell*  
**Manuscript:** "Senolytic selection without proliferation: why repeated killing can reshape the residual senescent-cell pool"  
**Article type:** Perspective  
**Date:** December 21, 2026  

Dear Editor,

Please consider our Perspective, "Senolytic selection without proliferation: why repeated killing can reshape the residual senescent-cell pool," for publication in *Aging Cell*.

Recent studies in *Aging Cell* and *Nature Aging* (including Tripathi et al., 2026; Wakita et al., 2026; Neri et al., 2025; and the 2026 senotype framework) have established that senolytic killing is routinely incomplete and leaves behind phenotypically distinct survivors. Because senescent cells are largely growth-arrested, the translational field has tended to treat this resistance as a static single-dose limitation rather than a dynamical selection process across intermittent treatment cycles.

In this Perspective, we synthesize insights from senescent-cell heterogeneity and oncology drug-tolerant persister / clonal barcoding studies (Sharma et al., 2010; Shaffer et al., 2017; Goyal et al., 2023) to separate four mechanisms that are frequently conflated under bulk "resistance": ecological depletion of pre-existing states, drug-induced reversible state protection, pre-senescence clonal bias, and post-senescent cell-cycle escape. To make this framework quantitatively testable, we introduce a minimal, open-source two-compartment repeated-pulse model alongside an in vivo tissue-turnover extension. The analysis yields two concrete insights directly relevant to senotherapeutic trial design:

1. **A quantitative state-memory ratchet:** Even for purely transient protective states with relaxation timescale $\tau_R$, repeated dosing sustains resistance whenever the inter-pulse interval satisfies $\Delta t < \tau_R \ln[(1 - \kappa_R)/(1 - \kappa_S)]$, meaning that potent selective killing requires longer drug holidays than $\tau_R$ alone would suggest.
2. **Why cancer adaptive therapy does not directly translate:** Unlike proliferating tumors in Gatenby-style adaptive therapy, non-dividing senescent cells provide no competitive suppression of resistant subpopulations. Instead, residual-guided senolysis must balance washout timing, empirically low-cross-resistance class switching (identifying an explicit cross-resistance crossover where blind alternation underperforms monotherapy), and structural protection of slowly replaced, essential $p16^{\text{High}}$ lineages.

We pair this theoretical framework with a falsifiable barcoded repeated-pulse experimental protocol, quantitative reporting standards, and open-source simulation code verified by automated unit tests (https://github.com/Flygon-LC/senolytic-selection-model). The manuscript contains no unpublished wet-lab or human-participant data, is not under consideration elsewhere, and includes a transparent disclosure of generative AI assistance, competing interests, and funding.

We believe this Perspective fits the readership of *Aging Cell* directly and extends ongoing discussions in the journal on senolytic resistance, senosensitizers, and durable translational dosing. Thank you for your time and consideration.

Sincerely,

Ari Daniel Bradshaw  
ORCID: 0009-0008-8549-2273  
Flygon Labs, Flygon LC  
Phoenix, Arizona, USA  
labs@flygonlc.com
