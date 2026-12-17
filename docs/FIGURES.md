# Figuras del manuscrito V8.1

Las imágenes y leyendas en inglés proceden del documento revisado. Son una copia para consulta. Las gráficas nuevas que se calculan a partir de las tablas están en [results/figures](../results/figures). La figura S7 corresponde a la ejecución histórica del panel B.

## Figure 1

Analytical sequence from strict murine discovery to subsequent filter sensitivity and human evaluation. The initial strict route and the later alternative universes are distinct. Human availability is a property of the supplied matrices. Repeated cross-validation, detection-only controls and cohort-specific comparisons assess different aspects of the resulting candidates; none alone establishes clinical utility.

![Figure 1](figures/1.png)

## Figure 2

Strict murine discovery across six contrasts. Bars show DEP counts. The volcano plot displays Control/Tumor log2FC against adjusted-p significance. The selection required both BH-adjusted p < 0.05 and absolute log2FC >= 1; statistical significance alone was insufficient for strict DEP status.

![Figure 2](figures/2.png)

## Figure 3

Sequence correspondence of the strict murine candidates. The conservation summary contains 42 human hits; the scatter relates murine fold change to alignment identity for representative panel-associated proteins. Identity is sequence evidence and does not establish preserved regulation, protein availability or diagnostic function. RPL23A is the original ribosomal DEP; its use as the rationale for RPL7 is a functional substitution.

![Figure 3](figures/3.png)

## Figure 4

Filter sensitivity and the distinction between evaluation experiments. A-B, murine candidate counts and Xu protein-name matches. C, initial selection, BLAST-plus-coverage selection, and fixed-list evaluation are displayed separately. Missing points indicate that a route was not evaluated in that experiment. D, initial abundance-pipeline AUC and the paired detection-only control. Every AUC refers to TNBC versus other Xu subtypes. All use the same previously processed Xu matrix and remain exploratory.

![Figure 4](figures/4.png)

## Figure 5

Fixed-list one-versus-rest ROC curves for Panel A and the Shen consensus in Xu. Curves are mean interpolated ROC curves across three repetitions; legends report mean AUC from the actual out-of-fold predictions rather than the area of the interpolated mean curve. Previously explored consensus members remain a source of selection optimism.

![Figure 5](figures/5.png)

## Figure 6

Complete-list assessment of FN1, RPN1, YARS1, UGP2 and B2M. Models were refitted within each cohort using the same five proteins. Xu and Hyon compare TNBC with other tumor subtypes; CPTAC compares Basal with other PAM50 subtypes. Matrix, platform and label differences remain. Four-class balanced accuracy near or below 0.25 in Hyon limits the interpretation of an isolated TNBC sensitivity.

![Figure 6](figures/6.png)

## Figure 7

Exploratory profiles of 17 verified human candidate correspondences. A, individual-protein one-versus-rest AUC from the fixed-feature audit. B, z-score of subtype mean log2 values after the operational threshold. C, fraction of supplied values at least 0.001, not a reconstructed original detection mask. D, mouse-to-human BLAST identity. Above-threshold coverage can contain prior imputation. AUC values describe previously processed Xu S3 and are not independent validation.

![Figure 7](figures/7.png)

## Figure 8

Variation in the reported CFL2 values. Each point represents one tumor. Horizontal spacing separates overlapping observations. A, Xu serum EV values on a logarithmic axis, with group medians in black. B, Hyon plasma EV values on the supplied scale. The two horizontal rows of points share the same value. The cohorts have different measurement scales. Only comparisons within a cohort are interpretable.

![Figure 8](figures/8.png)

## Figure S1

Sample-level heatmap of 20 selected Control/Tumor DEPs. Columns are the four control and four tumor replicates. Color represents standardized log2 abundance within each protein; it is not an absolute concentration comparison across proteins.

![Figure S1](figures/S1.png)

## Figure S2

Membership classification of the 123 unique strict DEPs across four Control-referenced contrasts. Category names describe the experimental line patterns and do not establish patient-level temporal progression.

![Figure S2](figures/S2.png)

## Figure S3

Murine discovery fold changes and human subtype profiles for Panel A. Dark bars identify the strict core; light bars identify expansions. Human values are z-scores of subtype mean log2 values after thresholding. The reference contrasts and biological matrices differ, so matching directions are descriptive rather than one-to-one regulatory validation.

![Figure S3](figures/S3.png)

## Figure S4

Distributions of supplied log2 Panel A abundance in the four reported Xu clinical subtypes after the operational threshold. Boxplots display within-subtype variation. Complete supplied values are not equivalent to a reconstructed original measurement mask.

![Figure S4](figures/S4.png)

## Figure S5

Descriptive standardized subtype means for Panel A in Xu. H2AZ2 is lower, rather than elevated, in TNBC in this view. The remaining rows show their own relative patterns. Colors do not demonstrate pathway activation or conserved direction for all proteins.

![Figure S5](figures/S5.png)

## Figure S6

Historical Panel A configuration: a 500-tree Random Forest and one stratified five-fold partition, with TNBC AUC 0.882 and its reported Gini ranking. This figure documents the configuration that motivated subsequent analyses. It is distinct from the 300-tree repeated fixed-list audit used for the main numerical comparisons; its importance values are not causal effect estimates.

![Figure S6](figures/S6.png)

## Figure S7

Accession-matched Panel B reassessment in Hyon Normal (n=30) versus TNBC (n=43). Median imputation is fitted only within training. ROC curves represent three complete out-of-fold repetitions; mean AUC is 0.718. Boxplots show supplied abundance without filling missing values. H1-5 is matched to P16401/HIST1H1B, not H1-4/P10412. This reassessment remains descriptive because member prioritization used Hyon.

![Figure S7](figures/S7.png)

## Figure S8

Available-subset context from the saved exploratory Random Forest analysis. Xu uses all five Panel A members; CPTAC uses four, with H2AZ2 correctly mapped to H2AFV; the Hyon subset has usable values for B2M and CFL2 and an empty H2AZ2 row. The Xu point follows the earlier feature ordering and is distinct from the unified Panel A estimate in Table 6. Targets are TNBC versus other subtypes in Xu, TNBC versus Normal in Hyon, and Basal versus other subtypes in CPTAC. These bars do not compare an unchanged panel or establish EV superiority over tissue.

![Figure S8](figures/S8.png)

## Figure S9

Individual-protein one-versus-rest curves in Xu alongside the fixed-order Panel A. Mean curves and legend AUCs come from the same repeated fixed-feature audit. AUC summarizes ranking for the indicated class, not an experimental knockout effect or clinical sensitivity.

![Figure S9](figures/S9.png)

## Figure S10

Sensitivity and specificity for TNBC and Luminal A from the consistent fixed-list Xu audit. Calls use the class of highest predicted probability. These operating metrics describe the same fixed lists reported in Table 6.

![Figure S10](figures/S10.png)

## Figure S11

Functional annotation context of 17 verified candidate correspondences. Modules were assigned manually from protein annotations. Associations with TNBC and Luminal A are descriptive Xu results. The grouping is not a statistical pathway-enrichment test or evidence that these modules are activated in the vesicles.

![Figure S11](figures/S11.png)

## Figure S12

Exploratory expansion of Panel A with COL4A2/YARS1/HTT, BSG/RPS25/SDCBP, or all six candidates. Bars compare abundance-pipeline and detection-only AUC in Xu. Lists were chosen after examining Xu and these values do not validate a new final panel. Table S2 gives the underlying values.

![Figure S12](figures/S12.png)
