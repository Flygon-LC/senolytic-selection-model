# Senolytic selection without proliferation: why repeated killing can reshape the residual senescent-cell pool

**Article type:** Perspective  
**Author:** Ari Daniel Bradshaw  
**ORCID:** 0009-0008-8549-2273 (https://orcid.org/0009-0008-8549-2273)  
**Affiliation:** Flygon Labs, Flygon LC, Phoenix, Arizona, USA  
**Corresponding author:** Ari Daniel Bradshaw (labs@flygonlc.com)  
**Date:** December 21, 2026  

## Abstract

Senolytic therapies are administered intermittently in repeated "hit-and-run" pulses, yet they rarely eliminate every senescent cell in a tissue or culture. Recent studies show that senolytic susceptibility varies with cell lineage, inducing stress, cell-cycle state at entry, secretory phenotype, mitochondrial quality control, and survival-pathway dependence. This heterogeneity creates an underappreciated consequence of serial dosing: every incomplete pulse is a selection event, even when target cells do not divide. Using a minimal two-compartment mathematical model and an in vivo tissue-turnover extension, we show how four distinct mechanisms that are commonly conflated as "resistance" produce different longitudinal dynamics: ecological depletion of pre-existing sensitive states, drug-induced reversible state protection, pre-senescence clonal selection, and post-senescent cell-cycle escape. Under pure ecological depletion with zero proliferation, apparent single-pulse clearance collapses from 67.5% to 21.0% within three identical pulses. Under reversible state protection with memory relaxation time $\tau_R$, repeated pulsing sustains a resistance ratchet whenever the inter-pulse interval satisfies $\Delta t < \tau_R \ln[(1-\kappa_R)/(1-\kappa_S)]$, meaning that a potent drug requires a holiday longer than $\tau_R$ itself to restore sensitivity. We further explain why cancer adaptive therapy does not translate directly to senolytics: because senescent cells do not proliferate, sparing sensitive cells provides no competitive suppression of resistant subpopulations. Instead, residual-guided senolysis must balance three distinct levers: washout timing, low-cross-resistance class switching, and protection of slowly replaced, structurally essential senescent lineages. We outline a decisive barcoded repeated-pulse experimental protocol, quantitative falsification gates, and reporting standards centered on the composition and function of what remains after each cycle rather than first-dose clearance alone.

**Keywords:** cellular senescence; senolytics; drug resistance; non-genetic persistence; heterogeneity; senotypes; intermittent dosing; mathematical modeling

## 1. Incomplete senolysis is a biological result

The first senolytic agents were identified by targeting pro-survival signaling networks that protect senescent cells from their own pro-apoptotic, inflammatory microenvironment [1]. Even in those foundational studies, dasatinib and quercetin exhibited distinct lineage selectivity across preadipocytes, endothelial cells, and mesenchymal stromal cells, while navitoclax (ABT-263) selectively eliminated subsets of senescent cells according to BCL-2-family dependence [1,2]. To limit off-target toxicity and exploit the slow re-accumulation of senescent cells, translational protocols adopted intermittent, "hit-and-run" dosing schedules rather than continuous administration [3].

Since then, single-cell profiling has shown that senescence is not a single terminal state but a family of context-dependent phenotypes shaped by lineage, species, inducing insult, temporal stage, cell-cycle position, and tissue niche [4,5]. The recent "senotype" framework formalizes this diversity as functionally distinct senescent states with divergent secretory profiles and therapeutic vulnerabilities [6]. Consequently, a senolytic pulse that eliminates 60% of marker-positive cells does not leave behind 40% of the original population; it alters the composition of the residual pool.

Three recent experimental studies make this compositional shift concrete. Neri and colleagues demonstrated that G1- and G2-arrested senescent cells secrete different levels of IL-6 and display divergent sensitivity to ABT-263 [7]. Wakita and colleagues systematically profiled 21 candidate senolytics and found incomplete clearance even with highly active agents such as navitoclax and ARV-825, tracing resistance to mitochondrial quality control sustained by V-ATPase activity [8]. Tripathi and colleagues isolated senescent cells surviving dasatinib or quercetin and showed that although survivors retained canonical senescence markers, they secreted fewer pro-inflammatory and pro-apoptotic factors, more growth- and fibrosis-associated factors, less mitochondrial DNA, and higher levels of the immune-evasion protein GPNMB [9]. Crucially, equal numbers of resistant survivors caused less acute physical dysfunction than unsorted senescent cells when transplanted into young mice, demonstrating that drug resistance and biological harm are not synonymous.

The central translational question for intermittent senotherapy is therefore not "How do we kill the last senescent cell in a single dish?" It is "How does each pulse reshape the residual population, and what does that population do over repeated cycles?"

## 2. Four mechanisms are routinely conflated

In microbiology and oncology, declining drug efficacy across cycles typically invokes Darwinian evolution driven by heritable mutation and clonal expansion. Because canonical senescent cells are growth-arrested, resistance is often dismissed as either static baseline insensitivity or a secondary concern. In reality, oncology has already established that non-genetic drug-tolerant persister states, stochastic pre-existing transcriptional variability, and drug-induced reprogramming can drive treatment failure before classical genetic resistance emerges [10-12]. In non-dividing senescent populations, at least four mechanistically distinct processes can produce an increasingly refractory residual pool (Figure 1a), and only two involve heritability across cell divisions.

### 2.1 Ecological depletion

A heterogeneous senescent pool contains sensitive and constitutively resistant senotypes prior to treatment. Each drug pulse removes sensitive cells and enriches resistant states purely by subtraction. No cell alters its transcriptional identity, no mutation occurs, and no survivor proliferates. Yet the residual population is compositionally transformed and may exhibit altered paracrine signaling, tissue-remodeling behavior, or immune visibility.

### 2.2 Drug-induced reversible state protection

Sublethal drug exposure, or bystander signals released by dying neighbors, induces a reversible protective program in surviving senescent cells. Mechanisms documented in senescence and cancer persisters include chromatin remodeling, mitochondrial quality control, autophagy, and YAP-TEAD-mediated suppression of endoplasmic-reticulum stress [8-10,13,14]. Just as chromatin-mediated cancer drug-tolerant persisters regain drug sensitivity after extended drug withdrawal [10], a plastic protective state in senescent cells may decay over a characteristic relaxation timescale $\tau_R$ during a treatment holiday. In this regime, inter-pulse spacing becomes a primary determinant of apparent resistance.

### 2.3 Selection before senescence

Proliferating somatic or progenitor clones vary epigenetically and genetically before they ever enter senescence. As barcoded lineage-tracing platforms such as FateMap have demonstrated in clonal cancer populations, pre-existing clonal states can bias which cells survive drug exposure and which fates emerge afterward [11,12]. In aging tissues, repeated senolytic pulses may spare senescent descendants of specific progenitor clones or stress histories while depleting others. Even if senescent cells themselves never divide, new senescent cells entering the pool between pulses can become progressively enriched for refractory lineages.

### 2.4 Post-senescent escape and clonal expansion

Senescence arrest is deep but not universally irreversible [15]. Particularly in therapy-induced senescence following genotoxic chemotherapy, a subset of cells can re-enter the cell cycle with altered stem-like or malignant properties [15,16]. When such cells survive a senolytic pulse and subsequently divide, selection occurring during a non-dividing interval converts directly into classical clonal evolution.

These four mechanisms make sharply different predictions regarding lineage barcodes, within-cell state transitions, washout resensitization, and absolute cell counts (Figure 1b). A conventional repeated-pulse viability assay measuring only bulk survival cannot distinguish them.

## 3. A minimal model of selection and state memory without proliferation

To formalize how repeated pulses reshape a non-dividing senescent pool and to make the hypothesis quantitatively falsifiable, consider a minimal two-compartment model comprising drug-sensitive senescent cells $S(t)$ and resistant or persistent senescent cells $R(t)$, with total pool size $N(t) = S(t) + R(t)$ and resistant fraction $f_R(t) = R(t)/N(t)$. Because senescent cells do not proliferate during the interval between pulses, intrinsic division rates are set to zero ($r_S = r_R = 0$). Between discrete pulses separated by interval $\Delta t$, the compartments obey:

$$\frac{dS}{dt} = (1 - p_0)\eta - \gamma_S S - k_{SR} S + k_{RS} R, \qquad \frac{dR}{dt} = p_0 \eta - \gamma_R R + k_{SR} S - k_{RS} R$$

where $\eta$ is the rate of new senescent-cell entry from upstream damaged cells (with resistant entrant share $p_0$), $\gamma_S$ and $\gamma_R$ are endogenous immune clearance rates (following the turnover structure of Karin et al. [17]), $k_{SR}$ is spontaneous baseline conversion, and $k_{RS} = 1/\tau_R$ is the relaxation rate at which transient protection decays back toward sensitivity. At each senolytic pulse $k$, sensitive cells survive with probability $q_S = 1 - \kappa_S$ and resistant cells with probability $q_R = 1 - \kappa_R$ ($q_R > q_S$). A fraction $\phi \in [0,1]$ of surviving sensitive cells may additionally be induced into the protected state $R$:

$$S(t_k^+) = (1 - \phi) q_S S(t_k^-), \qquad R(t_k^+) = q_R R(t_k^-) + \phi q_S S(t_k^-)$$

Two exact analytical results emerge immediately in the closed in vitro limit ($\eta = 0$, $\gamma_S = \gamma_R$, $k_{SR} = 0$).

### 3.1 Pure ecological depletion collapses clearance within three cycles

When resistance is constitutive ($k_{RS} = 0$, $\phi = 0$), the resistant fraction after $n$ identical pulses has the closed-form solution:

$$f_R^{(n)} = \frac{1}{1 + \frac{1 - f_{R,0}}{f_{R,0}} \left(\frac{q_S}{q_R}\right)^n}$$

and the fractional clearance observed on pulse $n + 1$ is $C_{n+1} = \kappa_S (1 - f_R^{(n)}) + \kappa_R f_R^{(n)}$, which decays strictly monotonically toward $\kappa_R$. For realistic single-pulse parameters matching published incomplete clearance ($\kappa_S = 0.85$, $\kappa_R = 0.15$, initial resistant fraction $f_{R,0} = 0.25$ [8,9]), pulse 1 removes 67.5% of the pool and raises the post-pulse resistant share from 25.0% to 65.4%. Without a single cell dividing or mutating, pulse 2 removes only 39.2%, pulse 3 removes 21.0%, and pulse 4 removes 16.1%, leaving a residual pool that is 99.7% resistant (Figure 2a; Table 1).

### 3.2 Reversible plasticity creates an exact pulse-spacing ratchet

When resistance is transient and decays with relaxation time $\tau_R = 1/k_{RS}$, let $\alpha = e^{-\Delta t / \tau_R}$ denote the fraction of protected state memory surviving a treatment holiday of length $\Delta t$, and let $r = q_R / q_S = (1 - \kappa_R)/(1 - \kappa_S) > 1$ denote the selective survival ratio. The pre-pulse resistant fraction $x_k = f_R(t_k^-)$ satisfies the exact pulse-to-pulse map:

$$x_{k+1} = \alpha \frac{r x_k + \phi (1 - x_k)}{r x_k + (1 - x_k)}$$

Even without drug-induced state switching ($\phi = 0$), a non-zero resistant equilibrium $x^* > 0$ persists across pulses if and only if $\alpha r > 1$, yielding the exact critical inter-pulse interval:

$$\Delta t_{\text{crit}} = \tau_R \ln\!\left(\frac{1 - \kappa_R}{1 - \kappa_S}\right)$$

This threshold reveals a counterintuitive constraint that a purely verbal argument misses. It is **not** sufficient for the treatment holiday $\Delta t$ to merely exceed the biological memory timescale $\tau_R$. Because selective killing amplifies the relative share of $R$ by a factor $r = q_R/q_S$ on each pulse, a more selective drug widens the window in which transient protection ratchets upward. For $\kappa_S = 0.85$, $\kappa_R = 0.15$ ($\ln(q_R/q_S) = 1.735$), and a 14-day state-memory constant ($\tau_R = 14\text{ d}$), the ratchet threshold is $\Delta t_{\text{crit}} = 24.3\text{ d}$ (Figure 2b). When drug exposure also induces protection ($\phi > 0$), the unique steady-state pre-pulse resistant fraction solves the quadratic $(r - 1)(x^*)^2 + [1 - \alpha(r - \phi)]x^* - \alpha\phi = 0$. At $\phi = 0.25$ and $\tau_R = 14\text{ d}$, weekly dosing ($\Delta t = 7\text{ d}$) locks pre-pulse resistance at 54.9% and cuts steady-state clearance to 46.6%, 3-week spacing ($\Delta t = 21\text{ d}$) still retains 13.4% pre-pulse resistance (75.6% clearance), whereas a 6-week holiday ($\Delta t = 42\text{ d} = 3\tau_R$) restores steady-state clearance to 83.9% (Figure 2a,b; Table 1).

| Model scenario | Key parameters | Outcome across pulses / 1-year horizon | Mechanism implication |
| --- | --- | --- | --- |
| In vitro ecological depletion | $f_{R,0}=0.25$, $\kappa_S=0.85$, $\kappa_R=0.15$, $\tau_R=\infty$ | Clearance drops 67.5% → 39.2% → 21.0% → 16.1% (pulses 1–4); post-pulse $f_R$ reaches 99.7% | Pure subtraction drives steep efficacy collapse with zero division |
| In vitro plastic protection ($\Delta t = 7\text{ d}$) | $\tau_R=14\text{ d}$, $\phi=0.25$, $\Delta t < \tau_R$ | Steady-state pre-pulse $f_R^* = 54.9\%$; steady-state clearance $C^* = 46.6\%$ | Short spacing ratchets transient stress shield into chronic resistance |
| In vitro plastic protection ($\Delta t = 42\text{ d}$) | $\tau_R=14\text{ d}$, $\phi=0.25$, $\Delta t > \Delta t_{\text{crit}}$ | Steady-state pre-pulse $f_R^* = 1.6\%$; steady-state clearance $C^* = 83.9\%$ | Holiday exceeding $\tau_R \ln(q_R/q_S) = 24.3\text{ d}$ restores near-full efficacy |
| In vivo Repeat A (constitutive, 12 doses) | $f_{HB,0}=0.30$, $\gamma_{HA}=0.02\text{ d}^{-1}$, $\gamma_{HB}=0.01\text{ d}^{-1}$, $\chi=0$ | Mean harmful burden 0.467; post-pulse $f_{HB}$ = 85.6%; min essential $E$ = 0.567 | Enriches immune-evasive resistant pool and breaches $E_{\min} = 0.70$ |
| In vivo Escalated A (constitutive, 12 doses) | Higher kill on $H_B$ (+0.14) and collateral kill on $E$ ($\kappa_E=0.30$) | Mean harmful burden 0.377; post-pulse $f_{HB}$ = 89.4%; min essential $E$ = 0.263 | Reflexive dose escalation severely depletes slowly replaced essential cells |
| In vivo Alternating A/B (constitutive, $\chi=0$) | Orthogonal Drug B ($\kappa_{B\to HB}=0.85$, $\kappa_{B\to HA}=0.25$), 12 doses | Mean harmful burden 0.404; mean $f_{HB}$ = 28.4% (post-pulse 8.0%); min $E$ = 0.567 | Low cross-resistance suppresses enrichment and beats Repeat A by 13.3% |
| In vivo Alternating A/B (cross-resistant, $\chi=0.75$) | Shared resistance pathway reduces $\kappa_{B\to HB}$ to 0.288 | Mean harmful burden 0.500 (worse than Repeat A at 0.467) | Blind switching fails above crossover $\chi \approx 0.53$ |
| In vivo Residual-guided + $E$-floor (constitutive, $\chi=0$) | Switches to B if $f_{HB} > 0.45$; holds if $(1-\kappa_E)E < 0.70$ | Mean harmful burden 0.554; min essential $E$ = 0.703 (0 violations); 7 doses | Enforces structural safety strictly with 42% fewer doses |

**Table 1.** Quantitative summary of the minimal two-compartment in vitro model and the 1-year in vivo tissue-turnover model (exact equations and verification scripts in `code/senolytic_selection_model.py`). All untreated in vivo baselines are initialized at exact analytical steady state ($H_{\text{total}} \equiv 1.000$, $f_{HB} \equiv 0.300$, $E \equiv 1.000$).

## 4. The residual can be quieter, worse, or simply different

Maximizing first-pulse clearance is not automatically the optimal therapeutic target. Cellular senescence contributes to tumor suppression, embryonic patterning, wound healing, and structural tissue maintenance. Grosse and colleagues showed that defined $p16^{\text{High}}$ hepatic sinusoidal endothelial cells are indispensable for mouse healthspan: their continuous ablation without adequate endothelial replacement provoked perivascular fibrosis and accelerated mortality [18]. A residual population enriched for structurally essential senescent lineages could therefore be protective rather than pathological.

Conversely, a residual that scores lower on acute inflammatory cytokines may still drive slow structural pathology. In Tripathi et al., senolytic survivors secreted fewer canonical inflammatory factors but higher levels of growth- and fibrosis-associated factors alongside the immune-evasion marker GPNMB [9]. A short inflammatory biomarker panel would misclassify such a shift as straightforward improvement, even if persistent immune-evasive cells accumulate over repeated cycles because their endogenous clearance rate $\gamma_R$ is lower than $\gamma_S$.

Every repeated-pulse evaluation should therefore pair fractional clearance with three orthogonal dimensions:

1. **State:** survival-pathway dependence, cell-cycle arrest depth, mitochondrial and lysosomal state, SASP modules, immune-recognition ligands, and spatial tissue niche.
2. **Function:** paracrine senescence induction, fibrogenic signaling, regenerative inhibition, barrier preservation, and propensity for cell-cycle re-entry.
3. **Replaceability:** whether the surrounding progenitor pool can repopulate the eliminated lineage without exhausting stem-cell reserve or compromising tissue architecture.

Extending the senotype vocabulary [6] with treatment history (pretreatment senotype, first-pulse survivor, washout rebound entrant, repeat-pulse survivor, and post-senescent descendant) prevents studies from collapsing biologically distinct endpoints into a single "resistant" label.

## 5. A decisive barcoded repeated-pulse experimental protocol

Testing whether repeated senolysis selects for resistant states, and distinguishing the four mechanisms in Figure 1, requires a paired lineage- and state-resolved longitudinal design (Figure 3a).

### 5.1 In vitro lineage- and state-resolved pulse assay

The minimal in vitro matrix should span multiple primary human lineages (such as fibroblasts, endothelial cells, preadipocytes, epithelial cells, and mesenchymal stromal cells) and multiple senescence inducers (replicative exhaustion, ionizing radiation, oncogene activation, mitochondrial dysfunction, and genotoxic chemotherapy) to establish which effects generalize across origins [4,5,7]. Proliferating cells should be transduced with high-diversity heritable DNA barcodes (following FateMap-style clonal barcoding [12]) before senescence induction, and senescence should be verified with multimarker criteria rather than any single stain or transcript [19].

Matched senescent populations are then randomized across seven arms:

- repeated vehicle control;
- repeated Agent A ($A \to A \to A$);
- sequential class switch ($A \to B$);
- reverse sequence ($B \to A$);
- simultaneous $A + B$ at exposure-matched doses;
- residual-guided dosing triggered by post-pulse survivor profiling;
- a senomorphic comparator that suppresses SASP without inducing cell death.

Crucially, the protocol should include varied washout intervals ($\Delta t$ spanning short, intermediate, and extended holidays) to directly measure the relaxation timescale $\tau_R$ and test the $\Delta t_{\text{crit}}$ boundary. Sampling should occur at baseline, during acute killing, after washout immediately before each subsequent pulse, and after the final pulse. At each checkpoint, assays should quantify absolute cell counts, apoptosis, arrest stability, barcode frequencies, single-cell transcriptomics and chromatin accessibility, mitochondrial quality-control markers, secreted SASP modules, immune-evasion ligands such as GPNMB, and functional toxicity when equal numbers of surviving versus pretreatment cells are transferred to naive recipient cells.

Live-cell imaging must be paired with destructive single-cell multiomics. Snapshot multiomics alone cannot prove whether an emerging state arose from pre-existing survivors or within-cell conversion, whereas live tracking alone cannot identify molecular survival pathways.

### 5.2 Explicit falsification criteria

The repeated-pulse selection hypothesis is falsified in a given system if repeated identical pulses preserve constant fractional clearance, barcode diversity, survivor transcriptomes, and equal-cell recipient toxicity after controlling for culture age and pharmacokinetics. When clearance declines across cycles, the mechanisms separate cleanly (Figure 1b):

- **Ecological depletion:** reproducible enrichment of pre-existing barcodes across technical replicates, minimal within-barcode transcriptional drift, and no resensitization after extended washout.
- **Drug-induced reversible protection:** little consistent barcode enrichment across replicates, marked within-barcode activation of survival programs immediately post-pulse, and recovery of clearance once washout exceeds $\Delta t_{\text{crit}}$.
- **Pre-senescence selection:** progressive skewing of newly entering senescent cells toward resistant progenitor barcodes across cycles.
- **Post-senescent escape:** absolute cell-count expansion ($r > 0$) within traced barcodes after washout, demonstrating renewed proliferation.

### 5.3 In vivo validation preserving immune clearance and replacement

Culture eliminates immune surveillance, extracellular matrix, pharmacokinetics, and progenitor replacement. An accompanying in vivo test should use naturally aged mice of both sexes across at least two tissues with contrasting regenerative capacities (for example, adipose or lung versus hepatic sinusoidal endothelium [18]), incorporating inducible lineage or state tracing and conforming to MICSE reporting guidelines [19]. Exposure-matched arms should compare repeated identical pulses, alternating mechanistic classes, rational combinations, residual-guided regimens, and vehicle, with planned harvests after early, intermediate, and final cycles. Spatial transcriptomics or multiplexed imaging should map which senotypes persist and where they reside, while ex vivo re-challenge of isolated survivors against Agent A and Agent B directly measures cross-resistance ($\chi$). Two controls are indispensable: an acute-injury cohort to detect impairment of beneficial transient senescence, and a lineage-replacement readout to verify that reduced senescence markers are not purchased through barrier disruption or progenitor exhaustion.

## 6. Why cancer adaptive therapy does not directly translate, and what replaces it

It is tempting to borrow "adaptive therapy" wholesale from oncology, where intermittent or titrated dosing delays resistance by managing heterogeneous tumor populations [20,21]. That analogy breaks down at its core biological mechanism, and stating where it breaks is essential for rigorous senolytic design.

In classical cancer adaptive therapy (Gatenby et al. [20]; Zhang et al. [21]), sensitive tumor cells are deliberately left alive at sub-maximal doses because they **proliferate faster than resistant cells in the absence of drug and competitively suppress resistant clones** for shared space and nutrients (formally, a Lotka-Volterra suppression term $-\alpha_{RS} S$ inside a positive growth rate $r_R R > 0$). Non-dividing senescent cells violate this premise completely: $r_S = r_R = 0$. Leaving harmful drug-sensitive senescent cells alive does **not** competitively suppress resistant senescent cells. Worse still, because senescent cells can induce paracrine senescence in neighboring cells and because immune clearance saturates at high total burden [17], sparing inflammatory sensitive cells can actively slow endogenous clearance of the residual pool.

Adaptive senolysis therefore operates through **different control levers**, which we illustrate in a three-compartment in vivo tissue extension coupling two harmful senotypes ($H_A$, Agent-A-sensitive; $H_B$, Agent-A-resistant and slower-cleared by immune surveillance, $\gamma_{HB} < \gamma_{HA}$) with a slowly replaced, structurally essential $p16^{\text{High}}$ lineage $E$ that incurs collateral killing ($\kappa_E$) and carries an integrity floor $E_{\min} = 0.70$ (Figure 2c,d; Table 1). Initializing the untreated tissue at exact analytical steady state ($H_A^* + H_B^* = 1$, $f_{HB}^* = 0.30$, $E^* = 1$) over 12 monthly cycles reveals four clear regime boundaries:

1. **Repeated monotherapy enriches immune-evasive survivors:** Fixed monthly Drug A cuts 1-year mean harmful burden to 0.467, but drives the post-pulse resistant share from 30.0% to 85.6% (time-averaged 57.7%) while gradually eroding the essential lineage to $E = 0.567$.
2. **Reflexive dose escalation trades small gains for structural harm:** Escalating Drug A dose reduces mean harmful burden to 0.377, but leaves 89.4% resistant survivors and collapses the essential lineage to $E = 0.263$, reproducing the fibrosis-risk mechanism observed upon continuous ablation of non-replaced endothelial populations [18].
3. **Alternating orthogonal classes works only when resistance is persistent and cross-resistance is low:** When $H_A$ and $H_B$ are constitutive ($\tau = \infty$) and Drug B acts orthogonally ($\chi = 0$), alternating $A \leftrightarrow B$ lowers mean harmful burden to 0.404 (-13.3% relative to Repeat A) and cuts time-averaged resistant share in half (28.4%; post-pulse 8.0%). However, sweeping cross-resistance $\chi \in [0,1]$ reveals a sharp crossover at $\chi \approx 0.53$ (Figure 2d): when Agent A and Agent B share a common resistance axis such as mitochondrial quality control ($\chi = 0.75$ [8]), blind alternation performs *worse* than Repeat A (0.500 vs. 0.467). Similarly, when resistance is fast-relaxing plasticity ($\tau = 14\text{ d} < \Delta t = 30\text{ d}$), Repeat A (0.386) outperforms blind alternation (0.407) because the pool spontaneously resensitizes between pulses.
4. **Residual-guided gating balances burden, switching, and essential-lineage integrity:** Applying a simple state-aware policy that selects Drug B only when pre-pulse $f_{HB} > 0.45$, skips pulses when total burden is already low, and enforces the exact one-step control barrier $(1 - \kappa_E)E \ge E_{\min}$ eliminates safety-floor violations completely ($\min E = 0.703$) using 42% fewer doses (7 vs. 12), accepting a modest burden trade-off (0.554) in exchange for preserved tissue structure (Figure 2c,d; Figure 3b).

Together, these results define the true logic of adaptive senolysis: not maintaining sensitive cells as competitors, but matching pulse spacing to state-memory decay ($\Delta t > \tau_R \ln(q_R/q_S)$), switching classes only when cross-resistance is empirically low, deploying senosensitizers or antifibrotics when survivors shift toward quieter fibrotic states [9], and halting senolysis whenever essential-lineage replacement lags clearance (Figure 3b). This is a preclinical control framework, not clinical guidance; current human data cannot support individualized senolytic schedules, and candidate compounds carry non-trivial hematologic and tissue toxicities.

## 7. Implications for drug discovery, reporting, and terminology

Single-dose selectivity screens remain indispensable for hit identification, but preclinical advancement should incorporate a standardized multi-cycle residual challenge. Candidate senolytics should be profiled not only by first-pulse killing index, but also by:

- residual fraction and clearance trajectory across at least three pulses;
- empirical cross-resistance matrix ($\chi$) against mechanistically orthogonal classes;
- survivor SASP, fibrogenic profile, and immune-evasion ligand expression;
- washout resensitization kinetics (empirical estimate of $\tau_R$);
- impact on acute beneficial senescence and lineage replacement;
- exposure-matched performance in sequential versus simultaneous regimens.

Public single-cell and bulk datasets should explicitly record pulse count, washout duration, and survivor provenance. Pooling all surviving cells under an unqualified "resistant" tag obscures the difference between constitutive insensitivity, transient drug-induced adaptation, and functionally benign persistence. Conversely, optimizing a second-line agent purely to eradicate first-drug survivors risks avoidable toxicity if those survivors are less harmful than the baseline senescent population or perform essential barrier roles. Precision in terminology is therefore a prerequisite for cumulative progress (Box 1).

### Box 1. Language discipline for repeated-pulse senolytic studies

- **Persistent:** present after a senolytic pulse; implies no specific mechanism.
- **Enriched:** increased as a proportion of the residual pool following treatment.
- **Resistant:** survives a defined drug exposure that eliminates a prespecified comparator fraction.
- **Cross-resistant:** survives a second mechanistically distinct senolytic class under matched exposure conditions.
- **Plastic / adaptive:** protective state induced by exposure and demonstrated within lineage-traced surviving cells; may decay during washout.
- **Heritable:** resistance-associated trait transmitted across cell divisions in a lineage or clonal assay.
- **Post-senescent:** cell descended from a rigorously traced senescent state that subsequently re-entered the cell cycle.

## 8. Conclusion

Senolytic resistance is no longer theoretical, but the decisive translational challenge is not static resistance after a single exposure; it is repeated-pulse selection. Every incomplete cycle shifts which senotypes remain, which secretory and structural functions dominate, and which biological state confronts the next dose. As our minimal model confirms, dramatic efficacy decay and sustained resistance ratchets arise readily in completely non-proliferating populations whenever killing is selective and protective memory outlasts the scaled inter-pulse interval.

Calling every compositional shift Darwinian evolution is imprecise, and importing cancer adaptive therapy without accounting for the absence of competitive suppression is misleading. Progress will come from tracing lineages and states across repeated cycles, measuring cross-resistance and washout recovery empirically, and judging regimens by durable control of harmful senotypes while preserving essential tissue architecture.

## Figure captions

**Figure 1. Four mechanisms of apparent senolytic resistance without proliferation and their diagnostic experimental signatures.** (**a**) Schematic illustrating how incomplete senolysis reshapes a heterogeneous senescent population across repeated pulses via four distinct mechanisms: ecological depletion, drug-induced reversible state protection (relaxation timescale $\tau_R$), pre-senescence clonal selection, and post-senescent cell-cycle escape. (**b**) Diagnostic matrix distinguishing the four mechanisms across five measurable readouts in a barcoded repeated-pulse experiment paired with live-cell imaging and single-cell multiomics.

**Figure 2. Minimal two-compartment and tissue-turnover dynamics of repeated-pulse senolytic selection.** (**a**) Fractional clearance across six identical pulses in a non-dividing in vitro pool ($\kappa_S = 0.85$, $\kappa_R = 0.15$): pure ecological depletion ($f_{R,0} = 0.25$, red) collapses from 67.5% to 15.0%; reversible drug-induced protection ($\phi = 0.25$, $\tau_R = 14\text{ d}$) locks into reduced clearance at short spacing ($\Delta t = 7\text{ d}$, orange), partially recovers at $\Delta t = 21\text{ d}$ (blue), and restores near-maximal clearance after a 6-week holiday ($\Delta t = 42\text{ d}$, teal). (**b**) Exact steady-state pre-pulse resistant fraction across $(\tau_R, \Delta t)$ at $\phi = 0.25$, overlaid with the analytical ratchet boundary $\Delta t_{\text{crit}} = \tau_R \ln(q_R/q_S) = 1.735\,\tau_R$ (dashed navy) and the naive equal-timescale line $\Delta t = \tau_R$ (dotted slate). (**c**) One-year in vivo tissue dynamics (12 monthly cycles, constitutive senotypes, orthogonal Drug B $\chi = 0$) comparing normalized harmful burden $H(t)$ (solid lines) and essential lineage integrity $E(t)$ (dashed lines) relative to structural floor $E_{\min} = 0.70$ (dotted red). (**d**) Sensitivity of 1-year mean harmful burden to cross-resistance $\chi \in [0,1]$ under constitutive heterogeneity ($\tau = \infty$) versus fast-relaxing plasticity ($\tau = 14\text{ d}$), showing the crossover ($\chi \approx 0.53$) above which blind A/B alternation underperforms repeated monotherapy.

**Figure 3. Decisive repeated-pulse experimental protocol and residual-guided adaptive senolysis.** (**a**) Five-stage lineage- and state-resolved experimental workflow spanning pre-induction barcoding, seven randomized treatment arms, paired live imaging and single-cell multiomics across varied washout intervals, ex vivo cross-resistance and functional testing, and in vivo tissue replacement controls, with an explicit falsification gate. (**b**) Residual-guided adaptive senolysis decision framework replacing cancer competitive-suppression assumptions with four post-pulse observations: clearance magnitude, survivor senotype and function, washout rebound kinetics, and essential-lineage integrity.

## Declarations

**Author contributions (CRediT):** Ari Daniel Bradshaw: Conceptualization, Methodology, Software, Formal analysis, Visualization, Writing – original draft, Writing – review & editing.  
**Competing interests:** Ari Daniel Bradshaw is the founder of Flygon LC (Flygon Labs), an independent research and software company. The author declares no competing financial interests in any senolytic compound, clinical trial, or pharmaceutical company discussed in this manuscript.  
**Funding:** This work received no external grant funding and was supported internally by Flygon LC.  
**Data and code availability:** No new wet-lab or human-participant data were generated. All mathematical modeling code, automated verification tests (7/7 passing), benchmark summary tables, and figure-generation scripts are openly available under an Apache-2.0 license at https://github.com/Flygon-LC/senolytic-selection-model (`code/senolytic_selection_model.py`, `code/test_model.py`, `code/generate_figures.py`, and `code/model_summary.json`).  
**Ethics approval:** Not applicable. No human participants, clinical specimens, or live animals were involved in this theoretical Perspective and computational modeling study. Prospective experimental protocols proposed herein require institutional ethics and animal-care approvals prior to execution.  
**Declaration of generative AI and AI-assisted technologies:** Generative AI tools (OpenAI Codex, Anthropic Claude, and Google Gemini) were used during literature synthesis, code implementation, and editorial revision of this manuscript. The sole human author directed the scientific questions and analytical framework, independently audited all bibliographic references against Crossref and PubMed metadata, verified the mathematical derivations and simulation outputs, critically revised the text, approved the final manuscript, and takes full responsibility for its integrity and content.

## References

1. Zhu Y, Tchkonia T, Pirtskhalava T, et al. The Achilles' heel of senescent cells: from transcriptome to senolytic drugs. *Aging Cell*. 2015;14:644-658. doi:10.1111/acel.12344.
2. Zhu Y, Tchkonia T, Fuhrmann-Stroissnigg H, et al. Identification of a novel senolytic agent, navitoclax, targeting the Bcl-2 family of anti-apoptotic factors. *Aging Cell*. 2016;15:428-435. doi:10.1111/acel.12445.
3. Kirkland JL, Tchkonia T. Senolytic drugs: from discovery to translation. *Journal of Internal Medicine*. 2020;288:518-536. doi:10.1111/joim.13141.
4. Cohn RL, Gasek NS, Kuchel GA, Xu M. The heterogeneity of cellular senescence: insights at the single-cell level. *Trends in Cell Biology*. 2023;33:9-17. doi:10.1016/j.tcb.2022.04.011.
5. Wu R, Zhu J, Kim H, Xu M. Senescent cell heterogeneity: origins, detection, and therapeutic implications. *Trends in Cell Biology*. 2026;36:794-804. doi:10.1016/j.tcb.2026.03.015.
6. Schafer MJ, Basisty N, Hertzel AV, et al. Senotypes define the diverse landscape of senescent cells. *Nature Aging*. 2026;6:1771-1780. doi:10.1038/s43587-026-01148-5.
7. Neri F, Zheng S, Watson MA, et al. Senescent cell heterogeneity and responses to senolytic treatment are related to cell cycle status during senescence induction. *Aging*. 2025;17:2063-2078. doi:10.18632/aging.206299.
8. Wakita M, Ito K, Fujii K, et al. Comparative analysis of senolytic drugs reveals mitochondrial determinants of efficacy and resistance. *Nature Aging*. 2026;6:316-328. doi:10.1038/s43587-025-01057-z.
9. Tripathi U, Suda M, Kulshreshtha V, et al. Senolytic-resistant senescent cells have a distinct SASP profile and functional impact: the path to developing senosensitizers. *Aging Cell*. 2026;25:e70358. doi:10.1111/acel.70358.
10. Sharma SV, Lee DY, Li B, et al. A chromatin-mediated reversible drug-tolerant state in cancer cell subpopulations. *Cell*. 2010;141:69-80. doi:10.1016/j.cell.2010.02.027.
11. Shaffer SM, Dunagin MC, Torborg SR, et al. Rare cell variability and drug-induced reprogramming as a mode of cancer drug resistance. *Nature*. 2017;546:431-435. doi:10.1038/nature22794.
12. Goyal Y, Busch GT, Pillai M, et al. Diverse clonal fates emerge upon drug treatment of homogeneous cancer cells. *Nature*. 2023;620:651-659. doi:10.1038/s41586-023-06342-8.
13. Anerillas C, Mazan-Mamczarz K, Herman AB, et al. The YAP-TEAD complex promotes senescent cell survival by lowering endoplasmic reticulum stress. *Nature Aging*. 2023;3:1237-1250. doi:10.1038/s43587-023-00480-4.
14. Lacey M, Beresova L, Srovnalova A, et al. Autophagy revealed as a targetable vulnerability in senescent cells by cell painting phenotypic profiling: a mechanistic study of MCOPPB and related compounds. *GeroScience*. 2026. doi:10.1007/s11357-026-02258-z.
15. Reimann M, Lee S, Schmitt CA. Cellular senescence: neither irreversible nor reversible. *Journal of Experimental Medicine*. 2024;221:e20232136. doi:10.1084/jem.20232136.
16. Milanovic M, Fan DNY, Belenki D, et al. Senescence-associated reprogramming promotes cancer stemness. *Nature*. 2018;553:96-100. doi:10.1038/nature25167.
17. Karin O, Agrawal A, Porat Z, et al. Senescent cell turnover slows with age providing an explanation for the Gompertz law. *Nature Communications*. 2019;10:5495. doi:10.1038/s41467-019-13192-4.
18. Grosse L, Wagner N, Emelyanov A, et al. Defined p16High senescent cell types are indispensable for mouse healthspan. *Cell Metabolism*. 2020;32:87-99.e6. doi:10.1016/j.cmet.2020.05.002.
19. Ogrodnik M, Carlos Acosta J, Adams PD, et al. Guidelines for minimal information on cellular senescence experimentation in vivo. *Cell*. 2024;187:4150-4175. doi:10.1016/j.cell.2024.05.059.
20. Gatenby RA, Silva AS, Gillies RJ, Frieden BR. Adaptive therapy. *Cancer Research*. 2009;69:4894-4903. doi:10.1158/0008-5472.CAN-08-3658.
21. Zhang J, Cunningham JJ, Brown JS, Gatenby RA. Integrating evolutionary dynamics into treatment of metastatic castrate-resistant prostate cancer. *Nature Communications*. 2017;8:1816. doi:10.1038/s41467-017-01968-5.
