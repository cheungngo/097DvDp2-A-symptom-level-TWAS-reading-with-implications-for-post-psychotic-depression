# **Appetite polarity and anhedonia-centered gating in a first-episode psychosis methylation neighbourhood: A symptom-level TWAS reading with implications for post-psychotic depression**

## **Abstract**

### **Background**

Depression emerging after psychosis is common, clinically consequential, and difficult to distinguish from persistent negative symptoms, medication-related impairment, demoralization, or early relapse. The former ICD-10 category F20.4, post-schizophrenic depression, described a depressive state arising after an acute schizophrenic episode had receded while some psychotic or negative symptoms remained. It also acknowledged that the depressive presentation might be incomplete and that suicide risk could be increased. ICD-11 no longer retains F20.4 as a named schizophrenia subtype, instead representing depressive symptoms dimensionally. These changes have improved nosological flexibility but have not resolved the problem of how to recognize a muted, apathetic, dysphoric, or anhedonia-led depressive state after psychosis. 

### **Methods**

KEGG maps were nominated from a first-episode psychosis blood DNA-methylation neighbourhood based on the EU-GEI resource and GEO accession GSE152026. The maps were then scored using symptom-level major depressive disorder GWAS associations from Adams et al. (2024), analyzed through S-PrediXcan and tissue-level gene Z-score aggregation. The downstream analysis used only stored map- and gene-level Z scores, Kendall’s tau, Pearson correlations, concordance statistics, and leave-one-out influence outputs. Robustness procedures included a threshold grid, gene bootstrap, map jackknife, directed-pair specificity testing, structured hub/residue/mitochondrial exclusions, leave-one-CORE-item-out analysis, and bootstrap cluster agreement.

### **Results**

Weight-loss and weight-gain predicted-expression profiles were anti-aligned in all 45 maps. Kendall’s tau was negative in 45 of 45 maps, with a mean tau of −0.255 and a binomial probability of 2.84 × 10−14 against a 50% sign expectation. The consensus Pearson correlation was −0.355, remained negative after removal of any one map, and ranged from −0.361 to −0.350 across jackknife estimates. Sleep polarity was weaker, with negative tau in 42 of 45 maps, whereas psychomotor polarity was not supported. Weight-loss versus weight-gain ranked first among 15 directed vegetative and motor pairings. At the gene level, the default analysis identified 357 weight flips, 256 sleep flips, and 202 motor flips. An anhedonia-centered intersection of CORE-negative convergence and weight divergence remained after hub, residue, and mitochondrial exclusions, shrinking from 66 to 53 genes. However, a five-item CORE-negative construct failed the pre-specified leave-one-item-out criterion because dropping anhedonia yielded a Jaccard similarity of 0.562. No map-by-symptom enrichment survived false-discovery-rate correction across 540 tests.

### **Conclusions**

Within this psychosis-nominated molecular neighbourhood, appetite direction is the most reproducible vegetative axis. Weight-loss and weight-gain should not be treated as interchangeable indicators of depressive severity after psychosis. The findings support an anhedonia-centered, incomplete post-psychotic depression hypothesis, with a stable loss-plus-insomnia pair and a less stable gain-plus-hypersomnia pattern. They do not constitute a molecular diagnosis of F20.4, a suicide biomarker, or a validated gene signature. The immediate clinical test is prospective measurement of directional appetite and sleep symptoms alongside the Calgary Depression Scale for Schizophrenia, negative-symptom measures, extrapyramidal-symptom ratings, antipsychotic exposure, and body-mass-index trajectories.

**Keywords:** post-psychotic depression; F20.4; symptom-level GWAS; TWAS; anhedonia; atypical depression; first-episode psychosis; DNA methylation.

## **1\. Introduction**

### **1.1 The clinical problem that current manuals do not name well**

Depressive symptoms are frequent during the course of schizophrenia-spectrum disorders and may be particularly consequential after an acute psychotic episode begins to recede. In this period, patients may regain sufficient insight to recognize the consequences of illness, hospitalization, stigma, disrupted relationships, educational or occupational losses, and changes in social position. Depressive symptoms may therefore coincide with a clinically vulnerable phase in which relapse, disengagement, poor adherence, functional decline, and suicidal thinking require close attention. Large observational studies have linked depressive symptoms in schizophrenia to poorer quality of life, lower satisfaction, greater service use, and safety concerns, although the causal pathways are heterogeneous \[1,2\].

The former ICD-10 diagnosis F20.4, post-schizophrenic depression, attempted to describe this phase. Its criteria required a recent schizophrenic illness, persisting schizophrenic symptoms that no longer dominated the clinical picture, and prominent depressive symptoms lasting at least two weeks. Importantly, the ICD-10 description acknowledged that it could be difficult to determine whether the depressive state had been uncovered by the disappearance of psychosis, had emerged as a psychological reaction, or represented an intrinsic component of the illness. It also explicitly recognized the difficulty of separating depression from negative symptoms, neuroleptic effects, impaired volition, and affective flattening \[3\].

The clinical picture implied by this description is not simply a conventional melancholic episode superimposed on schizophrenia. Historical and contemporary accounts emphasize an incomplete or “sterile” presentation in which apathy, anergy, emptiness, reduced initiative, and mental anesthesia may be more prominent than sustained vital sadness. The patient may describe profound distress, hopelessness, guilt, worthlessness, or loss of meaning while appearing externally flat, irritable, mildly tense, or only modestly slowed. In other cases, dysphoria and objectless inner tension may predominate over tearfulness. The depressive syndrome may be subjectively severe while the observable mood, vegetative, and motor signs remain limited.

This creates several clinical problems. First, affect may be incomplete: the patient may experience an intense loss of emotional connection without a fully developed melancholic syndrome. Second, subjective suffering may be disproportionate to the score on a global depression scale. Third, insight may be both a precipitant and a consequence of depression. The lifting of psychosis can expose losses and social fears, but the depression may also reflect a process that is not reducible to psychological reaction. Fourth, anhedonia, withdrawal, reduced activity, slowness, and low energy overlap with primary negative symptoms and medication-related akinesia. Fifth, it remains unclear why some patients develop substantial post-psychotic depression while others do not. Finally, nosology has not settled whether this is a distinct phase, a transdiagnostic depressive dimension, a reaction to psychosis, or a mixture of these processes \[2,4-6\].

The Calgary Depression Scale for Schizophrenia was developed in response to precisely this problem. It gives greater weight to subjectively experienced depressive phenomena and attempts to reduce contamination by symptoms such as blunted affect, alogia, and poverty of speech, which can be manifestations of schizophrenia itself \[7\]. Yet even a well-designed clinical scale cannot, by itself, decide whether a patient’s reduced initiative reflects depression, avolition, extrapyramidal symptoms, demoralization, or early relapse. The difficulty is not merely one of measurement reliability. It reflects the fact that the relevant clinical objects are overlapping but not identical.

### **1.2 Why sum-score depression genetics cannot answer that question**

Major depressive disorder is commonly represented as a total score or a categorical diagnosis, although the diagnostic criteria permit many combinations of symptoms. Patients meeting the same threshold may differ in appetite, sleep, psychomotor activity, cognition, anhedonia, guilt, and suicidality. Studies of symptom profiles have consequently found substantial heterogeneity even among patients who meet the same diagnostic criteria \[8-10\].

This matters for genetic analysis. A total depression score treats increased and decreased appetite as two versions of the same construct, even though appetite and weight loss may be associated with different biological correlates from appetite and weight gain. Similarly, insomnia and hypersomnia, or psychomotor agitation and psychomotor slowing, are not necessarily interchangeable indicators of one underlying liability. A total score can therefore average across opposing phenotypes and obscure the structure that is most relevant to clinical stratification. The published symptom-level work by Adams et al \[11\] is especially important in this regard because it modeled directional symptoms separately and identified a distinct appetite/weight dimension. Its conclusion that symptom directionality matters provides the conceptual basis for the present projection \[11\].

The same issue appears in the literature on melancholic and atypical depression. Melancholic presentations have been associated with altered hypothalamic–pituitary–adrenal-axis function, while atypical presentations characterized by increased appetite, weight gain, hypersomnia, fatigue, and leaden paralysis show stronger associations with metabolic and inflammatory features \[12-14\]. These observations do not imply that all patients fall into two discrete biological subtypes. They do suggest that symptom direction is not a cosmetic detail added to a common severity score.

Anhedonia introduces a further complication. It is both a depressive symptom and a transdiagnostic disturbance of reward valuation, motivation, effort, anticipatory pleasure, and consummatory experience. In schizophrenia, the term may capture several partially separable processes, including reduced motivation, reduced pleasure, impaired reward learning, altered allocation of effort, and difficulty integrating previous experience into future behavior \[15-20\]. Anhedonia is therefore clinically central but not necessarily equivalent to a unitary molecular construct.

### **1.3 Why a first-episode psychosis methylation neighbourhood is a useful projector**

The present study does not attempt to discover a blood biomarker of post-psychotic depression. Instead, it uses a molecular neighbourhood associated with first-episode psychosis as a projector through which ordinary depressive symptom liabilities can be viewed. The underlying rationale is that a psychosis-nominated neighbourhood may provide a biologically relevant context for asking whether depressive symptoms retain their usual structure or whether they form a different geometry after projection through genes linked to early psychosis.

Blood DNA methylation is an imperfect but accessible source for such a projector. It provides a peripheral molecular window into processes associated with psychosis, although blood methylation is influenced by smoking, medication, inflammation, cell composition, and other exposures. Cell-composition correction is particularly important because whole-blood methylation profiles partly reflect shifts in leukocyte proportions rather than disease-specific molecular changes \[21\]. The relevant data source, GSE152026, contains blood DNA methylation profiles from first-episode psychosis patients and controls measured using the Illumina EPIC array. The linked psychosis methylation publication is Hannon et al \[22\]; Hannon et al \[23\] is used here for the broader mQTL and schizophrenia-risk context rather than as the primary report of the GSE152026 cohort.

The gene neighbourhood was assembled from candidate psychosis-related genes and their full-membership KEGG annotations. This produced 45 overlapping pathway maps. These maps should not be interpreted as 45 independent disease mechanisms. They are overlapping representations of a shared molecular neighbourhood. Pathway labels can multiply the appearance of discovery when the same genes recur across several annotations, and gene-set membership is not equivalent to causal involvement in a pathway \[24\]. In the present analysis, KEGG titles are therefore treated as map labels or “costumes” for a shared chassis, not as proof that each named disease pathway is mechanistically active. This interpretation is also consistent with polygenic and omnigenic models in which trait-associated regulatory effects are distributed broadly through interconnected networks \[25\].

### **1.4 Question and pre-committed claims**

The central question was whether symptom-level major depressive disorder liabilities, when read inside this first-episode psychosis neighbourhood, reconstruct one depression or reveal an incomplete split. The analysis was organized around four pre-committed possibilities. The first was that appetite direction would be more informative than appetite severity, with weight loss and weight gain behaving as opposing poles. The second was that symptom packages might differ in stability, with loss plus insomnia forming a melancholic-vegetative pair and gain, hypersomnia, and psychomotor slowing forming a less tightly bound atypical package. The third was that a distributed intersection of genes might remain after removal of recurrent hubs, smoking- or immune-related residue, and mitochondrial genes. The fourth was that the broad depressive block would be anhedonia-centered but not necessarily a stable five-item “inner despair” factor.

The analysis was not designed to diagnose F20.4, to separate depression from negative symptoms, to determine whether depression was insight-triggered or process-related, or to identify a suicide-predictive molecular signal. Its intended contribution is narrower: to determine whether a clinically recognizable pattern of symptom directionality appears in a psychosis-nominated liability space. The analytic homology is therefore: FEP blood DNA methylation panel, to molecular neighbourhood, to symptom-level MDD TWAS, to weight-pole opposition and anhedonia-centered structure, to an F20.4-like clinical hypothesis.

## **2\. Methods**

### **2.1 Construction of the first-episode psychosis molecular neighbourhood**

The analysis began with a first-episode psychosis blood DNA-methylation resource associated with the EU-GEI programme. The relevant public data record, GSE152026, contains EPIC-array blood methylation profiles from first-episode psychosis patients and controls. The present manuscript does not report a new individual-level methylation analysis. Instead, previously generated candidate gene lists were used to construct a restricted molecular neighbourhood.

Candidate genes were passed through Enrichr-style KEGG annotation using a 2021 human KEGG collection. Full-membership GMT definitions were retained, meaning that a gene set was represented by all genes assigned to that map rather than only genes overlapping a smaller seed list. The resulting 45 maps were deliberately treated as overlapping annotations. The analysis did not regard each map as an independent biological disease process. Recurrent genes, particularly signaling and calcium-related genes, could appear across many maps, and this recurrence was examined directly in later hub and structured-drop analyses.

The methylation-derived neighbourhood was therefore a selection device rather than a diagnostic classifier. It was used to define the universe within which symptom-level genetic liabilities would be compared. The universe at the gene level contained 2,139 unique genes after collapsing repeated map membership. Smoking- and cell-composition-related influences were retained as interpretive limitations rather than assumed to be absent. Cell-composition effects are a recognized issue in blood methylation studies, and the molecular neighbourhood should not be read as a direct measurement of brain tissue biology \[21-23\].

### **2.2 Symptom-level TWAS inputs and meta-Z construction**

The symptom-level genetic inputs came from the major depressive disorder analyses of Adams et al \[11\]. Twelve directional symptom poles were represented: depressed mood, anhedonia, weight loss, weight gain, insomnia, hypersomnia, psychomotor agitation, psychomotor retardation, fatigue, worthlessness, concentration problems, and thoughts of death or suicide. The directional distinction was retained throughout the analysis. In particular, MDD3a and MDD3b were not collapsed, MDD4a and MDD4b were not collapsed, and MDD5a and MDD5b were not collapsed.

The stored results were generated using S-PrediXcan-style gene-based association analysis across multiple tissues. TWAS estimates genetically predicted components of gene expression and tests their association with a trait; it does not directly measure expression in the individuals represented by the GWAS, nor does it establish that a prioritized gene is causal. The method is useful for moving from variant-level associations toward gene-level interpretation, but it is vulnerable to linkage disequilibrium, correlated prediction models, tissue mismatch, and uncertainty in the expression weights \[26-28\].

For each gene and symptom pole, tissue-level Z scores were aggregated using a Stouffer-type calculation. In the primary pipeline, the meta-Z for a gene was the sum of available tissue Z scores divided by the square root of the number of contributing tissues. The resulting gene-level scores were then evaluated within each KEGG map. Map-level Stouffer values were calculated from the gene-level Z scores represented in the map. Thus, the map-level results quantify coordinated directionality among genes in a restricted neighbourhood; they do not constitute a new genome-wide GWAS or a direct assay of pathway activation.

### **2.3 Map-level tests**

The original pipeline generated map-by-symptom enrichment statistics, including the aggregated Stouffer Z, mean Z, mean absolute Z, Wilcoxon tests against zero, and competitive permutation p values. The present downstream analysis considered 540 meta-level map-by-symptom combinations, corresponding to 45 maps and 12 symptom poles. The strict enrichment screen required a permutation p value below .05 and an absolute Stouffer Z of at least 1.96. Benjamini–Hochberg correction was then applied across the 540 permutation p values \[29\].

The pipeline also generated pairwise statistics between symptoms within each map. These included Pearson correlation, Spearman correlation, Kendall’s tau, Lin’s concordance correlation coefficient, sign-concordance rate, and corresponding significance tests. For the three directed pole pairs, weight loss was compared with weight gain, insomnia with hypersomnia, and psychomotor agitation with psychomotor retardation. An inversion score was calculated by combining reversed-direction concordance measures: negative tau and negative concordance coefficients increased the score, while sign-concordance rates below 0.5 also contributed to anti-alignment.

Profile proximity was summarized across maps using Pearson correlations between symptom profiles. The consensus matrix was the mean Pearson correlation across the 45 maps. Average-linkage clustering based on one minus the correlation was used to obtain a four-cluster symptom partition. Cluster stability was subsequently evaluated by bootstrap resampling of maps, using the adjusted Rand index to compare bootstrap partitions with the all-map partition. The adjusted Rand index was interpreted as a measure of partition agreement rather than evidence that the clusters represented four biological subtypes \[30\].

### **2.4 Gene-level convergence and divergence**

The gene-level analysis removed KEGG titles from the unit of analysis. Because a gene’s stored meta-Z was constant across every map in which it occurred, the analysis collapsed repeated map membership and produced one row per gene across the 12 symptom poles. The resulting table contained 2,139 unique genes.

Four composite scores were defined as simple means of stored gene Z scores. CORE was the mean of mood, anhedonia, worthlessness, death, and fatigue. ATYP was the mean of weight gain, hypersomnia, and psychomotor retardation. MEL was the mean of weight loss and insomnia. AGIT was represented by psychomotor agitation. These composites were descriptive shape scores, not latent variables and not newly fitted factors. The PSD score was defined as Z\_CORE plus Z\_ATYP minus Z\_MEL. It was used to rank the shape of the gene-level pattern and not as a diagnostic classifier.

CORE-negative convergence required a gene to have an absolute Z score of at least 1.0 on at least three CORE poles, with the active poles showing the same negative sign. CORE-positive convergence was defined analogously. Divergence was defined for a directed pole pair when both poles had absolute Z scores of at least 1.0 and opposite signs. The PSD-pattern intersection was defined as CORE-negative convergence combined with weight-pole divergence. A motor flip was not required.

### **2.5 Robustness procedures**

Robustness was specified before the final interpretation. The threshold grid varied the active Z threshold across 0.50, 0.80, 1.00, 1.50, and 1.96 and varied the minimum number of active CORE poles across two, three, and four. This grid tested whether the ordering of weight, sleep, and motor flips and the existence of a non-hub PSD-pattern list depended on a single threshold.

Leave-one-CORE-item-out analysis recalculated the CORE-negative set after dropping mood, anhedonia, weightlessness, death, or fatigue. Jaccard similarity and retained fraction were compared with the full CORE-negative set. A Jaccard value of 0.60 was pre-specified as the boundary below which the construct would be considered at risk of being an anhedonia-only or single-item proxy.

Structured exclusions were then applied to the PSD-pattern list. The hub cassette comprised PLCB3, CACNA1D, ADCY4, ADCY9, ATF4, PRKACA, ITPR3, CALM3, ADCY3, and CREB1. The residue exclusion removed AHR, APOE, CHRNB1, CCL5, CD40, and genes with the HLA-DM prefix. The mitochondrial and bioenergetic exclusion removed genes with ATP6V, NDUFS, NDUFV, NDUF, UQCR, COX, or SDH prefixes.

Gene-level bootstrap resampling used 2,000 resamples to estimate the distribution of weight, sleep, and motor flip counts. Map-level jackknife analysis removed each map in turn from the weight-loss versus weight-gain consensus correlation. A directed-pair specificity analysis compared the weight-loss versus weight-gain flip count with all 15 pairings among the six vegetative and motor poles. Kendall’s tau signs were tested across maps using a one-sided binomial test. Finally, 500 bootstrap resamples of maps were used to assess cluster agreement, atypical-trio co-membership, melancholic-pair co-membership, and preservation of the atypical-versus-melancholic split. Bootstrap and jackknife procedures were treated as internal stability checks, not as external replication \[31\].

### **2.6 What was not done**

No raw TWAS files were reloaded after the primary pipeline. No new permutations were performed during the downstream or robustness stages. No CDSS, SANS, extrapyramidal-symptom, medication, body-mass-index, or longitudinal clinical data were available. The analysis did not create a genome-wide null outside the 2,139-gene neighbourhood. These restrictions are important because they define the interpretation: the results concern the internal structure of stored genetic liability scores within a selected psychosis-associated neighbourhood.

## **3\. Results**

### **3.1 No false-discovery-rate-significant map-by-symptom enrichment**

The enrichment catalogue was treated as a negative control for the stronger structural claims. Among the 540 meta-level map-by-symptom tests, 19 met the nominal strict criterion of permutation p below .05 and absolute Stouffer Z at least 1.96. None survived Benjamini–Hochberg correction across the full 540-test family. Eighteen of the 19 nominally strict rows met the internal leave-one-out stability criterion, but stability did not convert nominal results into false-discovery-rate-significant findings.

The strict enrichment and stability results are summarized in Table 1\.

#### **Table 1\. Strict meta-enrichment and stability results**

| Measure | Result |
| ----- | ----- |
| Meta map-by-symptom combinations | 540 |
| Nominal strict findings: permutation p \< .05 and |Z| ≥ 1.96 | 19 |
| Strict findings surviving permutation FDR \< .05 | 0 |
| Strict findings meeting internal stability criterion | 18 |
| Strongest strict hit | GNRH\_SIGNALING\_PATHWAY, MDD2\_anhedonia; Z \= −5.47; permutation p \= .0017; permutation FDR \= .918 |
| Second strongest strict hit | CELLULAR\_SENESCENCE, MDD5a\_psychomotorFast; Z \= \+4.59; permutation p \= .011; permutation FDR \= .998 |
| Third strongest strict hit | NEUROACTIVE\_LIGAND\_RECEPTOR\_INTERACTION, MDD2\_anhedonia; Z \= −4.70; permutation p \= .011; permutation FDR \= .998 |
| Fourth strongest strict hit | TASTE\_TRANSDUCTION, MDD3b\_weightGain; Z \= \+4.21; permutation p \= .0185; permutation FDR \= .998 |
| Fifth strongest strict hit | RAP1\_SIGNALING\_PATHWAY, MDD9\_death; Z \= −4.15; permutation p \= .0212; permutation FDR \= .998 |

*Note: The strict meta-FDR was applied across the 540 set-by-symptom permutation tests.*

This distinction matters because the parent significant-results summary reported 354 enrichment findings. That parent summary used a permissive logical gate: a row could enter if it met a raw permutation p threshold, a Wilcoxon p threshold, or an absolute Stouffer threshold. It did not impose the downstream strict meta-permutation and global false-discovery-rate gate. The 354-row catalogue is therefore not evidence of 354 confirmed enrichment findings.

Two nominal rows remain useful as signed background. The GnRH signaling map showed a negative anhedonia association with Stouffer Z of −5.47 and permutation p of .0017. The neuroactive ligand–receptor interaction map showed a negative anhedonia association with Z of −4.70 and permutation p of .011. Neither survived correction across 540 tests. The neuroactive ligand–receptor result was essentially unchanged after removal of the hub cassette, supporting a set-wide feature of the restricted neighbourhood rather than dependence on one recurrent signaling gene. These rows are retained as context for the anhedonia-centered pattern, not as pathway discoveries.

### **3.2 Lead result: appetite polarity**

The most reproducible result concerned the opposition between weight-loss and weight-gain symptom liabilities. Across all 45 maps, Kendall’s tau for the weight-loss versus weight-gain profile comparison was negative. The mean tau was −0.255, and the one-sided binomial test against an equal probability of positive and negative signs gave p \= 2.84 × 10−14. This was not a result driven by a subset of maps or by a single pathway annotation.

The consensus Pearson correlation between weight-loss and weight-gain profiles was −0.355. Every map contributed a negative correlation, and every jackknife consensus estimate remained negative. The range of the 45 leave-one-map-out estimates was narrow, from −0.361 to −0.350. The result therefore remained essentially unchanged when any one map was removed.

The corresponding sleep comparison was weaker but directionally similar. Kendall’s tau for insomnia versus hypersomnia was negative in 42 of 45 maps, with a mean of −0.084 and a binomial p value of 4.33 × 10−10. The psychomotor comparison did not show an analogous pattern. Tau was negative in only 22 of 45 maps, with a mean of approximately 0.003 and a binomial p value of .617. Psychomotor agitation and retardation therefore behaved as a near-null contrast in this analysis.

The principal map-level polarity metrics are summarized in Table 2\.

#### **Table 2\. Map-level polarity and consensus opposition**

| Directed pole comparison | Maps with τ \< 0 | Mean Kendall τ | Binomial p value | Consensus Pearson r | Jackknife range |
| ----- | ----- | ----- | ----- | ----- | ----- |
| Weight loss vs weight gain | 45/45 (100%) | −0.255 | 2.84 × 10−14 | −0.355 | −0.361 to −0.350 |
| Insomnia vs hypersomnia | 42/45 (93%) | −0.084 | 4.33 × 10−10 | Not reported | Not reported |
| Agitation vs retardation | 22/45 (49%) | \+0.003 | .617 | Not reported | Not reported |

The same ordering appeared in the gene-level counts. At the default absolute-Z threshold of 1.0, 357 unique genes showed opposite signs for weight loss and weight gain, compared with 256 sleep flips and 202 motor flips. The ordering of weight greater than sleep greater than motor held in all 15 cells of the threshold grid. At the most stringent grid threshold, absolute Z at least 1.96, the counts were 126 weight flips, 71 sleep flips, and 57 motor flips. The minimum CORE-pole requirement does not alter the flip counts themselves; it changes the convergence component of the PSD intersection. Thus, the threshold-grid result is primarily evidence that the directional ordering is not dependent on one choice of active Z threshold.

Bootstrap resampling of genes produced 95% intervals of 323–390 for weight flips, 227–286 for sleep flips, and 175–229 for motor flips. The weight and motor intervals did not overlap. The bootstrap probability that weight flips exceeded motor flips was 1.000, and the probability of the complete weight–sleep–motor ordering was .997. These are internal resampling probabilities. They do not represent independent replication, correction for linkage disequilibrium, or uncertainty in the original GWAS or TWAS weights.

The threshold-grid and bootstrap results are summarized in Table 3\.

#### **Table 3\. Threshold-grid and bootstrap robustness of polarity counts**

| Absolute-Z threshold | Minimum CORE poles | Weight flips | Sleep flips | Motor flips | PSD-pattern genes | PSD non-hub genes |
| ----- | ----- | ----- | ----- | ----- | ----- | ----- |
| 0.50 | 2 | 603 | 468 | 410 | 354 | 352 |
| 0.50 | 3 | 603 | 468 | 410 | 183 | 181 |
| 0.50 | 4 | 603 | 468 | 410 | 72 | 71 |
| 0.80 | 2 | 439 | 332 | 271 | 203 | 201 |
| 0.80 | 3 | 439 | 332 | 271 | 94 | 92 |
| 0.80 | 4 | 439 | 332 | 271 | 29 | 28 |
| 1.00 | 2 | 357 | 256 | 202 | 143 | 142 |
| 1.00 | 3 | 357 | 256 | 202 | 66 | 65 |
| 1.00 | 4 | 357 | 256 | 202 | 17 | 17 |
| 1.50 | 2 | 220 | 122 | 115 | 67 | 66 |
| 1.50 | 3 | 220 | 122 | 115 | 27 | 26 |
| 1.50 | 4 | 220 | 122 | 115 | 4 | 4 |
| 1.96 | 2 | 126 | 71 | 57 | 30 | 29 |
| 1.96 | 3 | 126 | 71 | 57 | 14 | 13 |
| 1.96 | 4 | 126 | 71 | 57 | 2 | 2 |

| Bootstrap quantity | Weight | Sleep | Motor |
| ----- | ----- | ----- | ----- |
| Observed flips | 357 | 256 | 202 |
| 95% bootstrap interval | 323–390 | 227–286 | 175–229 |

*Note: The weight greater than sleep greater than motor ordering held in all 15 threshold-grid cells, and the PSD non-hub list remained non-empty in all 15 cells.*

Specificity testing further strengthened the interpretation. Among 15 directed pairings formed from weight loss, weight gain, insomnia, hypersomnia, agitation, and retardation, weight loss versus weight gain ranked first in the number of opposite-sign gene profiles. The next-highest pair was insomnia versus hypersomnia, with 256 flips, while several other comparisons also produced substantial counts. The result therefore does not show that no other pair can diverge. It shows that the clinically defined appetite-opposite pair produced the maximum divergence in the tested neighbourhood.

The implication is not that first-episode psychosis causes hyperphagia or that weight gain is a molecularly distinct depressive disease. It is that, in this restricted liability space, weight direction is more informative than a generic appetite-change score. Positive correlations between mood and anhedonia profiles were common, as expected for shared depressive liability. In contrast, the negative weight-loss versus weight-gain correlation indicates opposing couplings of the neighbourhood to two symptom directions. The finding extends the principle of symptom directionality from ordinary MDD genetics into a psychosis-nominated molecular context \[8,9,11\].

### **3.3 Packages: lock the pair, loosen the trio**

The consensus clustering results separated symptom packages without supporting four replicated biological subtypes. Weight loss and insomnia co-clustered in 100% of map bootstrap samples. This was the most stable vegetative relationship in the analysis and supports treating the melancholic-vegetative pole as a pair rather than as two unrelated symptoms.

The atypical grouping was less secure. Weight gain, hypersomnia, and psychomotor retardation formed the printed cluster in the all-map partition, but the complete trio co-clustered in only 56% of map bootstraps. The atypical-versus-melancholic split was also preserved in 56% of bootstrap partitions. The mean adjusted Rand index was approximately 0.81, with a 95% interval of 0.53–1.00. This indicates generally good agreement of the broad partition, but it does not mean that every cluster member was stable. The atypical trio was partly carried by the more stable relationship between weight gain and hypersomnia, while retardation was the least secure member.

Agitation did not form a reliable opposite pole to retardation. It was not consistently attached to the melancholic pair or the atypical grouping. The map-level motor analysis similarly showed a near-null tau pattern. The most defensible description is therefore a stable loss-plus-insomnia pair, a less stable gain-plus-hypersomnia grouping, an optional relationship with retardation, and an agitation pole that remains relatively unbound.

The cluster-stability results are summarized in Table 4\.

### **3.4 A distributed PSD-like intersection, not a 66-gene signature**

The gene-level PSD-pattern intersection was defined as CORE-negative convergence plus weight-pole divergence, without requiring a motor flip. The baseline list contained 66 genes. Removal of the hub cassette reduced the list to 65 genes. Removal of the residue set reduced it to 59, mitochondrial exclusion reduced it to 61, combined hub and residue removal reduced it to 58, and removal of all three classes left 53 genes.

The structured-drop trajectory is shown in Table 5\.

#### **Table 5\. Structured exclusions applied to the PSD-pattern gene list**

| Exclusion condition | PSD-pattern genes remaining |
| ----- | ----- |
| Baseline | 66 |
| Drop hub cassette | 65 |
| Drop smoking-/immune-related residue | 59 |
| Drop mitochondrial/OXPHOS-related prefixes | 61 |
| Drop hubs plus residue | 58 |
| Drop hubs plus residue plus mitochondrial/OXPHOS prefixes | 53 |

*Representative genes remaining after all three exclusions include AMBRA1, CACNA1E, CALCRL, CCKAR, CDC25A, CDK2, CLCA4, CREB3L4, CYP2C8, DCTN6, DNAI1, GABRR2, GH1, GNAQ, GNB2, GPHN, GRID1, HTR4, IGF1, JUP, KISS1, KRT10, KRT14, LAMA1, LEPR, MAP2K7, MAP3K4, MAPK12, MAPK14, MYLK4, NFYA, NMUR2, NRAS, NUP210L, NUP54, PDE1A, PKM, PLCG1, PPP1R12B, and PSMB2.*

The result is therefore not a validated 66-gene signature. The more defensible claim is that an anhedonia-centered convergence and weight-divergence intersection remains non-empty after several biologically motivated exclusions. The surviving list is heterogeneous. It includes consummatory and peptide-related candidates such as LEPR, CCKAR, NMUR2, HTR4, and KISS1; inhibitory and excitatory synaptic genes such as GABRR2, GPHN, and GRID1; signaling and calcium-related genes such as PLCG1, CACNA1E, MAPK14, PDE1A, GNAQ, and MAPK12; and additional genes including GH1, IGF1, CALCRL, CLCA4, and CDC25A.

The mixed composition is informative mainly because it resists a single explanatory slogan. The intersection is not eliminated by removing recurrent signaling hubs, but it is also not reducible to a pure inflammatory, mitochondrial, or metabolic list. The strongest CORE-negative genes, including ATP6V1D and several complex-I-related genes, were not required for the final all-three exclusion list. Conversely, AHR, APOE, HLA-DM-related genes, and recurrent hub genes were not used to support the nameable architecture.

These genes should not be presented as causal genes or as a diagnostic panel. The analysis was performed within a selected 2,139-gene universe, with no gene-level false-discovery-rate procedure and no independent replication. The biological interpretation is therefore architectural: a distributed set of consummatory, peptide-receptor, synaptic, calcium, and intracellular signaling genes participates in the same shape-defined intersection.

### **3.5 The CORE-negative block is anhedonia-centered rather than a five-item despair factor**

The full CORE-negative convergent set contained 224 genes, compared with 214 CORE-positive convergent genes. The negative set was defined using mood, anhedonia, worthlessness, death, and fatigue, but the leave-one-item-out analysis did not support describing it as a robust five-item factor.

Dropping worthlessness produced the lowest Jaccard similarity with the full set, at 0.518. Dropping mood yielded a Jaccard of 0.527, dropping anhedonia yielded 0.562, dropping death yielded 0.580, and dropping fatigue yielded 0.629. The pre-specified criterion for rejecting an anhedonia-only proxy was 0.60, so the anhedonia drop failed that criterion. However, the result should not be interpreted as proof that anhedonia is the sole load-bearing symptom. The same leave-one-out procedure also showed substantial sensitivity to worthlessness and mood.

There is a mechanical reason for caution. The full criterion required at least three active negative poles out of five. After one item was removed, the analysis still required three active negative poles, now out of four. Some of the Jaccard reduction therefore reflects a stricter effective criterion. Substantively, however, the pattern still does not support a compact five-item construct. Fatigue was the most dispensable item by retained fraction, while death was not required to define the set. This is useful because a death-item genetic association must not be converted into a suicide predictor.

The appropriate label is therefore anhedonia-centered depressive-symptom convergence, with mood and worthlessness contributing and fatigue and death being less essential to the definition. This wording retains the clinical importance of emptiness, loss of pleasure, and mental anesthesia without claiming an independent five-item inner-despair factor. It also fits the transdiagnostic literature, which distinguishes anhedonia from broader depression severity and emphasizes the measurement problems involved in treating reward loss as a single construct \[16,18,19,20\].

#### **Table 4\. Symptom-package and CORE leave-one-item-out stability**

**Panel A. CORE-negative convergence**

| Analysis | Genes retained | Jaccard similarity with full set | Retained fraction |
| ----- | ----- | ----- | ----- |
| Full CORE-negative set | 224 | 1.000 | 1.000 |
| Drop worthlessness | 116 | 0.518 | 0.518 |
| Drop mood | 118 | 0.527 | 0.527 |
| Drop anhedonia | 126 | 0.562 | 0.562 |
| Drop death | 130 | 0.580 | 0.580 |
| Drop fatigue | 141 | 0.629 | 0.629 |

**Panel B. Cluster stability**

| Stability measure | Result |
| ----- | ----- |
| Weight-loss/insomnia pair co-clustered | 100% |
| Weight-gain/hypersomnia/retardation trio co-clustered | 56% |
| Atypical-versus-melancholic split preserved | 56% |
| Mean adjusted Rand index | 0.812 |
| 95% adjusted Rand index interval | 0.527–1.000 |

*Note: The pre-specified Jaccard boundary for rejecting an anhedonia-only proxy was 0.60. Dropping anhedonia yielded 0.562.*

### **3.6 Hubs and tissue readout**

The recurrent hub cassette included CACNA1D, PLCB3, ADCY4, ADCY9, PRKACA, ATF4, ITPR3, CALM3, ADCY3, and CREB1. These genes appeared repeatedly across signaling, synaptic, calcium, cardiomyopathy, endocrine, and addiction-related KEGG maps. Their recurrence helps explain why many map titles appeared in the nominal enrichment catalogue. Tissue winners were distributed across hippocampus, nucleus accumbens, anterior cingulate cortex, amygdala, frontal cortex BA9, and caudate. The tissue analysis was descriptive and did not support a regional brain model.

The hub and tissue readouts are summarized in Table 6\.

#### **Table 6\. Hub consensus and winning-tissue readout**

**Panel A. Top consensus hubs**

| Gene | Sets represented | Symptoms represented | Sign-flips | Median Z |
| ----- | ----- | ----- | ----- | ----- |
| CACNA1D | 32 | 11 | 21 | −2.57 |
| PRKACA | 29 | 12 | 14 | \+1.84 |
| ITPR3 | 26 | 12 | 12 | \+0.54 |
| PLCB3 | 26 | 12 | 27 | −3.28 |
| CACNA1S | 26 | 11 | 12 | −0.23 |
| PLCB1 | 26 | 11 | 14 | \+0.86 |
| PRKACB | 26 | 11 | 10 | −0.63 |
| PLCB2 | 25 | 11 | 6 | \+0.72 |
| GNAQ | 24 | 12 | 12 | −1.43 |
| MAPK1 | 24 | 10 | 8 | \+1.78 |

**Panel B. Most frequently winning tissues**

| Tissue | Set-by-symptom pairs won |
| ----- | ----- |
| Brain\_Hippocampus\_spredixcan | 104 |
| Brain\_Nucleus\_accumbens\_basal\_ganglia\_spredixcan | 94 |
| Brain\_Anterior\_cingulate\_cortex\_BA24\_spredixcan | 94 |
| Brain\_Amygdala\_spredixcan | 91 |
| Brain\_Frontal\_Cortex\_BA9\_spredixcan | 89 |
| Brain\_Caudate\_basal\_ganglia\_spredixcan | 68 |

## **4\. Discussion**

### **4.1 What is internally robust**

The principal result is a structural one. In a molecular neighbourhood nominated from first-episode psychosis blood methylation, genetically predicted expression profiles for MDD weight loss and weight gain were anti-aligned in every map. This result survived threshold variation, internal gene bootstrap, map jackknife, Kendall rank correlation, and comparison with 14 other directed vegetative or motor pairings. It was not a single-map result, not a single-gene result, and not simply the consequence of choosing two arbitrary symptoms.

The clinical translation is not that weight loss and weight gain are two levels of depressive severity. They are different directions of symptom liability. In this neighbourhood, the direction of appetite change carries more reproducible information than the direction of sleep and much more than the direction of psychomotor activity. Sleep polarity was a weaker echo. Motor polarity was not present as a systematic opposition. This pattern is consistent with symptom-level genetic work showing that appetite direction should be retained rather than collapsed \[8,9,11\].

The result also places limits on how motor symptoms should be used. Psychomotor retardation was not a stable opposite of agitation in the same way that weight loss was opposed to weight gain. A patient who is slowed is not necessarily located at the negative pole of an agitation–retardation dimension, and a patient who is agitated is not necessarily the motor counterpart of a patient with retardation. In clinical practice, akinesia, avolition, agitation, and depressive slowing should remain separate assessment targets.

### **4.2 How the geometry maps onto the six F20.4 puzzles**

The first puzzle is the incomplete expression of vital depression. The present data do not show that patients with psychosis become hyperphagic, hypersomnolent, or metabolically atypical. They show that weight-loss and weight-gain liabilities are opposed throughout the tested neighbourhood, that the weight contrast is stronger than the sleep contrast, and that loss plus insomnia forms the most stable vegetative pair. This is compatible with an incomplete depressive architecture in which classic melancholic signs are not obligatory. It is not evidence that atypical vegetative symptoms characterize all post-psychotic depression.

The second puzzle is the mismatch between inner experience and outward presentation. The gene-level block was best described as anhedonia-centered rather than as a global depressive factor. Agitation was relatively unbound, and motor direction was not a reliable axis. This arrangement is compatible with patients reporting emptiness, loss of pleasure, worthlessness, or despair while showing limited observable sadness or a mixed motor presentation. It does not validate the Calgary Depression Scale in these data, nor does it establish that the molecular pattern distinguishes depression from negative symptoms.

The third puzzle is the role of insight. The ICD-10 description of post-schizophrenic depression explicitly left open whether the depression was uncovered by psychosis resolution, intrinsic to schizophrenia, or a psychological reaction to the consequences of illness. The present analysis cannot address that question. Symptom-level genetic liability does not measure the psychological meaning of insight, the patient’s appraisal of illness, social rank, stigma, trauma, or loss \[32\]. A GnRH-related nominal row cannot be interpreted as “insight biology,” and anhedonia-centered genetic structure cannot decide between process and reaction. Those questions require longitudinal clinical measurement, not another pathway annotation.

The fourth puzzle is overlap with negative symptoms, akinesia, and demoralization. This is the most important clinical limitation. The CORE-negative list contains genes associated with several broad molecular processes, but it cannot determine whether a low score on mood, anhedonia, fatigue, or worthlessness reflects depression, primary negative symptoms, medication effects, or a combination. The relevant clinical comparison remains CDSS versus measures of avolition and expressive deficits, together with extrapyramidal-symptom ratings and medication exposure. The fact that the death item contributed relatively little to the CORE definition is useful, but it does not provide a suicide-risk model.

The fifth puzzle is why some patients develop the syndrome and others do not. The present analysis is not a predictor study. It does not contain premorbid function, social adversity, substance use, family burden, treatment response, or longitudinal symptom trajectories. The surviving 53-gene intersection cannot be used to identify who will develop post-psychotic depression. At most, it provides a candidate molecular architecture for a future prospective study that measures clinical phenotypes before, during, and after psychosis remission.

The sixth puzzle is nosology. The disappearance of F20.4 from ICD-11 reflects the limitations of naming a heterogeneous phase as though it were a single disorder \[33\]. The current results do not justify reinstating F20.4 as a molecular category. They do, however, suggest that a single depressive-mood specifier may be too coarse for clinical monitoring. In this geometry, anhedonia, appetite direction, sleep direction, and motor symptoms carry different information. The appropriate response is not necessarily to restore a categorical subtype, but to improve dimensional specification. The history of depression in schizophrenia similarly argues for differential diagnosis and symptom-level assessment rather than an undifferentiated label \[2,6,7\].

The resulting claim should therefore remain explicitly hypothetical: the gene-level analysis supports an anhedonia-centered depressive and vegetative architecture with a highly reproducible opposing weight-loss versus weight-gain axis. The distributed intersection survives hub, residue, and mitochondrial exclusions. The broader despair core is partly anhedonia-dependent, and the atypical trio is only moderately stable. Together, these findings support an F20.4-like hypothesis, not a validated F20.4 molecular signature.

### **4.3 A modest mechanistic reading**

The repeated gene content suggests one shared signaling chassis rather than a set of independent disease mechanisms. Across maps, the recurrent structure includes G protein-coupled receptor inputs, adenylyl cyclase and phospholipase signaling, intracellular calcium handling, calcium-channel genes, IP3-related signaling, MAPK pathways, and protein kinase regulation. Consummatory, peptide, and neurotransmitter-related receptors are layered onto this chassis. This helps explain why serotonin, GABA, taste, hormone, addiction, cardiomyopathy, and endocrine map titles can all appear in the same output.

The first translational implication is measurement and trial design. This is the highest-priority application because it requires no new drug target. Appetite change should not be collapsed into one item in follow-up after first-episode psychosis or in trials of depression in schizophrenia. Weight loss and weight gain should be recorded as separate variables, as should insomnia and hypersomnia. A total depression score may remain useful for broad severity, but it should not replace directional symptom recording. This approach would allow investigators to test whether appetite direction predicts treatment response, metabolic burden, suicidality, adherence, functioning, or recovery trajectory.

The second implication concerns metabolic comorbidity. The surviving architecture includes genes such as LEPR, CCKAR, NMUR2, and related signaling components that are biologically plausible candidates for future work on appetite, energy regulation, and reward. The literature on atypical and immunometabolic depression suggests that increased appetite, weight gain, hypersomnia, fatigue, and anhedonia can cluster with metabolic and inflammatory disturbances \[12-14\]. In people receiving antipsychotic treatment, this raises a testable hypothesis: the gain pole may identify a subgroup in whom depressive symptoms and antipsychotic-associated metabolic risk are clinically entangled. The present findings do not establish that connection and do not support prescribing on the basis of any listed gene.

The third implication is that anhedonia should be monitored explicitly after psychosis recedes. The clinically dangerous state may not present as classic morning sadness with marked anorexia and early waking. Emptiness, loss of pleasure, reduced anticipation, hopelessness, and disengagement may be more informative than a global mood score. This does not mean that anhedonia should be treated as a surrogate for suicidality. It means that anhedonia may be the most useful gate for deciding when a patient requires a more detailed depression assessment.

The fourth implication is negative: motor symptoms should not be used as the main severity knob. Psychomotor slowing, akinesia, avolition, agitation, and fatigue have distinct clinical meanings. A patient may have severe anhedonia without marked retardation, or may be slow because of medication or primary negative symptoms. The weak motor contrast in the present data is consistent with that clinical separation.

The fifth implication concerns pharmacology. It would be inappropriate to move from nominal GnRH, Cushing, cardiomyopathy, or endocrine map labels directly to hormone or pathway-drug trials. The more defensible follow-up candidates are directional and mechanistic: leptin- and energy-regulation pathways, CCK-related signaling, 5-HT4-related reward and gastrointestinal signaling, GABA receptor systems, and calcium or phospholipase pathways. Any such work would require colocalization, fine-mapping, independent cohorts, tissue-appropriate expression data, and clinical phenotyping. TWAS prioritization alone is not sufficient for therapeutic target selection \[34,28\].

### **4.4 What the robustness analysis took away**

Stage 4 was valuable because it removed claims rather than adding biology. The five-item CORE-negative factor did not pass the pre-specified leave-one-item-out criterion. The atypical trio did not co-cluster reliably enough to be treated as a fixed package. The 66-gene PSD-pattern list was not stable enough to be presented as an exact signature, even though a 53-gene intersection remained after structured exclusions. Finally, no map-by-symptom enrichment survived false-discovery-rate correction.

These failures are not merely statistical inconveniences. They change the language of the paper. The study does not identify a “despair pathway,” a replicated atypical subtype, or a molecular F20.4 signature. It identifies a robust weight-polarity geometry, a stable melancholic-vegetative pair, a distributed intersection that survives several exclusions, and an anhedonia-centered but non-unitary depressive block.

The enrichment catalogue should remain secondary or supplementary. If the nominal pathway rows are allowed to lead the paper, the reader may infer a degree of pathway specificity that the global correction does not support. The central result is the geometry of symptom directionality, not the number of KEGG titles attached to recurrent signaling genes. This is consistent with statistical guidance that p values and nominal enrichment counts require context, multiplicity control, and attention to the analysis family rather than isolated interpretation \[29,35\].

### **4.5 Limits**

The first limitation is selection. All gene-level conclusions concern a 2,139-gene neighbourhood selected from first-episode psychosis methylation-related material. The analysis does not show that the same structure exists genome-wide, in an unselected transcriptome, or in a different psychosis-associated gene universe. A selected universe can increase biological relevance while also limiting generalizability.

The second limitation is tissue. The starting data are peripheral blood methylation profiles, while the TWAS models include brain tissues. Blood methylation is not brain expression, and genetically predicted expression is not observed expression. The projection is therefore a cross-omic and cross-tissue homology rather than a direct molecular chain from blood to brain. The fact that several brain tissue models contributed to the stored profiles does not establish a regional brain mechanism.

The third limitation is TWAS interpretation. Predicted-expression associations may reflect linkage disequilibrium, correlated expression weights, horizontal pleiotropy, or shared regulatory architecture. A gene with a large leave-one-out influence value is not necessarily causal; it may be a strong proxy for a local or network-level association. Conversely, a gene that survives the structured exclusions is not necessarily a therapeutic target. The present analysis used influence measures to identify fragility and recurrence, not to infer causality.

The fourth limitation is phenotype mismatch. Adams et al \[11\] studied symptom-level MDD liability in clinical and community cohorts. Those samples were not selected for schizophrenia, first-episode psychosis, post-psychotic depression, or residual negative symptoms. The present study therefore asks how ordinary MDD symptom liabilities look inside a psychosis-nominated neighbourhood. It does not estimate genetic associations with F20.4 or post-psychotic depression itself.

The fifth limitation is clinical confounding. The analysis contains no direct measurement of smoking, antipsychotic exposure, extrapyramidal symptoms, body-mass-index change, substance use, trauma, social rank, premorbid function, or duration of untreated psychosis. The residue exclusions reduce selected confounding concerns but do not remove them. They are robustness filters, not causal adjustment.

The sixth limitation is ancestry and portability. Large depression GWAS have historically been weighted toward European-ancestry samples, and the transferability of symptom-level genetic associations across populations remains incomplete \[36,37\]. The current results should not be assumed to generalize equally across ancestry groups or healthcare settings.

Finally, the bootstrap and jackknife analyses are internal. They test sensitivity to resampling genes and maps already present in the same data structure. They do not substitute for an independent FEP cohort with prospective clinical phenotyping. The strongest claim is therefore reproducibility within the supplied computational objects, not external validation.

### **4.6 Immediate empirical next step**

The next study should be longitudinal and clinical. It should enroll patients during or shortly after a first episode of psychosis and follow them through remission and early recovery. Appetite should be measured directionally, with weight loss and weight gain recorded separately. Sleep should distinguish insomnia from hypersomnia, and psychomotor symptoms should distinguish agitation, retardation, and medication-related akinesia.

The clinical assessment should include the Calgary Depression Scale for Schizophrenia, a negative-symptom instrument that separates avolition from expressive deficits, and an extrapyramidal-symptom measure. Analyses should compare the total CDSS score with versions that remove anhedonia, mood, or death items, while residualizing depressive symptoms against negative symptoms and extrapyramidal signs. Death and hopelessness items should be evaluated in relation to prospective suicidal ideation and behavior, not treated as molecular proxies. Antipsychotic exposure, dose, medication changes, smoking, substance use, body-mass-index trajectory, and metabolic laboratory measures should be recorded.

That study would test whether the present liability geometry corresponds to a recognizable clinical course: anhedonia-led depression with an opposed appetite axis, a stable loss-plus-insomnia group, a less stable gain-plus-hypersomnia group, and motor symptoms that remain partially independent. A second GMT or another nominal enrichment catalogue would not answer that question.

## **5\. Conclusion**

Inside a molecular neighbourhood nominated from first-episode psychosis blood DNA methylation, genetically predicted expression profiles for MDD weight loss and weight gain were opposed in every one of 45 overlapping KEGG maps. The result was stable across map jackknife analysis, internal gene bootstrap, threshold variation, Kendall rank correlation, and specificity testing against 15 directed vegetative and motor pairings. Sleep polarity was weaker, and psychomotor polarity was not supported. Weight-loss and insomnia formed the most stable symptom pair, whereas weight gain was more loosely associated with hypersomnia and only inconsistently associated with retardation.

At the gene level, an intersection defined by CORE-negative convergence and weight-pole divergence remained after removal of recurrent signaling hubs, smoking- and immune-related residue, and mitochondrial or bioenergetic genes. The list contracted from 66 genes to 53 under the most extensive exclusions. Its mixed composition argues for a distributed architecture involving consummatory and peptide-related receptors, synaptic and GABA-related genes, calcium signaling, and intracellular pathways. It does not establish causal genes or a molecular panel.

The broader five-item CORE-negative construct did not survive the pre-specified leave-one-item-out test. The results therefore support an anhedonia-centered depressive-symptom architecture rather than a robust five-item inner-despair factor. The atypical trio was also only moderately cluster-stable, and no map-by-symptom enrichment survived false-discovery-rate correction.

Clinically, the immediate implication is measurement: appetite direction should not be collapsed after psychosis, anhedonia should be assessed explicitly, and motor signs should not be used as a proxy for depressive severity. The ICD-11 move away from a named F20.4 subtype is understandable, but a single depressive-mood specifier may still be too coarse to capture the geometry observed here.

This is homology of symptom profiles in a restricted genetic-liability space, not an F20.4 assay. The central result is the 45/45 opposition of weight loss and weight gain. Everything else should remain a carefully bounded hypothesis awaiting longitudinal clinical testing.

## **References**

1. Conley RR, Ascher-Svanum H, Zhu B, Faries DE, Kinon BJ. The burden of depressive symptoms in the long-term treatment of patients with schizophrenia. *Schizophr Res*. 2007;90(1-3):186-197. doi:10.1016/j.schres.2006.09.027

2. Siris SG. Depression in schizophrenia: perspective in the era of “atypical” antipsychotic agents. *Am J Psychiatry*. 2000;157(9):1379-1389. doi:10.1176/appi.ajp.157.9.1379

3. World Health Organization. *The ICD-10 Classification of Mental and Behavioural Disorders: Clinical Descriptions and Diagnostic Guidelines*. World Health Organization; 1992\. No DOI assigned.

4. Siris SG. Diagnosis of secondary depression in schizophrenia: implications for DSM-IV. *Schizophr Bull*. 1991;17(1):75-98. doi:10.1093/schbul/17.1.75

5. Siris SG, Adan F, Cohen M, Mandeli J, Aronson A, Casey E. Postpsychotic depression and negative symptoms: an investigation of syndromal overlap. *Am J Psychiatry*. 1988;145(12):1532-1537. doi:10.1176/ajp.145.12.1532

6. Upthegrove R, Marwaha S, Birchwood M. Depression and schizophrenia: cause, consequence or trans-diagnostic issue? *Schizophr Bull*. 2017;43(2):240-244. doi:10.1093/schbul/sbw097

7. Addington D, Addington J, Maticka-Tyndale E. Assessing depression in schizophrenia: the Calgary Depression Scale. *Br J Psychiatry Suppl*. 1993;163(S22):39-44. doi:10.1192/S0007125000292581

8. Fried EI, Nesse RM. Depression is not a consistent syndrome: an investigation of unique symptom patterns in the STAR\*D study. *J Affect Disord*. 2015;172:96-102. doi:10.1016/j.jad.2014.10.010

9. Fried EI, Nesse RM. Depression sum-scores don’t add up: why analyzing specific depression symptoms is essential. *BMC Med*. 2015;13:72. doi:10.1186/s12916-015-0325-4

10. van Loo HM, de Jonge P, Romeijn JW, Kessler RC, Schoevers RA, Kendler KS. Data-driven subtypes of major depressive disorder: a systematic review. *BMC Med*. 2012;10:156. doi:10.1186/1741-7015-10-156

11. Adams MJ, Thorp JG, Jermy BS, et al. Genome-wide meta-analysis of ascertainment and symptom structures of major depression in case-enriched and community cohorts. *Psychol Med*. 2024;54(12):3459-3468. doi:10.1017/S0033291724001880

12. Lamers F, Vogelzangs N, Merikangas KR, de Jonge P, Beekman ATF, Penninx BWJH. Evidence for a differential role of HPA-axis function, inflammation and metabolic syndrome in melancholic versus atypical depression. *Mol Psychiatry*. 2013;18(6):692-699. doi:10.1038/mp.2012.144

13. Milaneschi Y, Lamers F, Bot M, Drent ML, Penninx BWJH. Leptin dysregulation is specifically associated with major depression with atypical features: evidence for a mechanism connecting obesity and depression. *Biol Psychiatry*. 2017;81(9):807-814. doi:10.1016/j.biopsych.2015.10.023

14. Milaneschi Y, Lamers F, Berk M, Penninx BWJH. Depression heterogeneity and its biological underpinnings: toward immunometabolic depression. *Biol Psychiatry*. 2020;88(5):369-380. doi:10.1016/j.biopsych.2020.01.014

15. Barch DM, Pagliaccio D, Luking K. Mechanisms underlying motivational deficits in psychopathology: similarities and differences in depression and schizophrenia. *Curr Top Behav Neurosci*. 2016;27:411-449. doi:10.1007/7854\_2015\_376

16. Husain M, Roiser JP. Neuroscience of apathy and anhedonia: a transdiagnostic approach. *Nat Rev Neurosci*. 2018;19(8):470-484. doi:10.1038/s41583-018-0029-9

17. Lambert C, Da Silva S, Ceniti AK, Rizvi SJ, Foussias G, Kennedy SH. Anhedonia in depression and schizophrenia: a transdiagnostic challenge. *CNS Neurosci Ther*. 2018;24(7):615-623. doi:10.1111/cns.12854

18. Pizzagalli DA. Depression, stress, and anhedonia: toward a synthesis and integrated model. *Annu Rev Clin Psychol*. 2014;10:393-423. doi:10.1146/annurev-clinpsy-050212-185606

19. Rizvi SJ, Pizzagalli DA, Sproule BA, Kennedy SH. Assessing anhedonia in depression: potentials and pitfalls. *Neurosci Biobehav Rev*. 2016;65:21-35. doi:10.1016/j.neubiorev.2016.03.004

20. Treadway MT, Zald DH. Reconsidering anhedonia in depression: lessons from translational neuroscience. *Neurosci Biobehav Rev*. 2011;35(3):537-555. doi:10.1016/j.neubiorev.2010.06.006

21. Houseman EA, Accomando WP, Koestler DC, Christensen BC, Marsit CJ, Nelson HH, Wiencke JK, Kelsey KT. DNA methylation arrays as surrogate measures of cell mixture distribution. *BMC Bioinformatics*. 2012;13:86. doi:10.1186/1471-2105-13-86

22. Hannon E, Dempster E, Mansell G, et al. DNA methylation meta-analysis reveals cellular alterations in psychosis and markers of treatment-resistant schizophrenia. *eLife*. 2021;10:e58430. doi:10.7554/eLife.58430

23. Hannon E, Spiers H, Viana J, Pidsley R, Burrage J, Murphy TM, Troakes C, Turecki G, O’Donovan MC, Schalkwyk LC, Bray NJ, Mill J. Methylation QTLs in the developing brain and their enrichment in schizophrenia risk loci. *Nat Neurosci*. 2016;19(1):48-54. doi:10.1038/nn.4182

24. Khatri P, Sirota M, Butte AJ. Ten years of pathway analysis: current approaches and outstanding challenges. *PLoS Comput Biol*. 2012;8(2):e1002375. doi:10.1371/journal.pcbi.1002375

25. Boyle EA, Li YI, Pritchard JK. An expanded view of complex traits: from polygenic to omnigenic. *Cell*. 2017;169(7):1177-1186. doi:10.1016/j.cell.2017.05.038

26. Barbeira AN, Dickinson SP, Bonazzola R, et al. Exploring the phenotypic consequences of tissue-specific gene expression variation inferred from GWAS summary statistics. *Nat Commun*. 2018;9:1825. doi:10.1038/s41467-018-03621-1

27. Gamazon ER, Wheeler HE, Shah KP, et al. A gene-based association method for mapping traits using reference transcriptome data. *Nat Genet*. 2015;47(9):1091-1098. doi:10.1038/ng.3367

28. Wainberg M, Sinnott-Armstrong N, Mancuso N, et al. Opportunities and challenges for transcriptome-wide association studies. *Nat Genet*. 2019;51(4):592-599. doi:10.1038/s41588-019-0385-z

29. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J R Stat Soc Series B Stat Methodol*. 1995;57(1):289-300. doi:10.1111/j.2517-6161.1995.tb02031.x

30. Hubert L, Arabie P. Comparing partitions. *J Classif*. 1985;2:193-218. doi:10.1007/BF01908075

31. Efron B, Tibshirani RJ. *An Introduction to the Bootstrap*. Chapman & Hall; 1993\. No DOI assigned.

32. Iqbal Z, Birchwood M, Chadwick P, Trower P. Cognitive approach to depression and suicidal thinking in psychosis: 2\. Testing the validity of a social ranking model. *Br J Psychiatry*. 2000;177(6):522-528. doi:10.1192/bjp.177.6.522

33. World Health Organization. *International Classification of Diseases for Mortality and Morbidity Statistics: 11th Revision*. World Health Organization; 2019\. No DOI assigned.

34. Mancuso N, Freund MK, Johnson R, Shi H, Kichaev G, Gusev A, Pasaniuc B. Probabilistic fine-mapping of transcriptome-wide association studies. *Nat Genet*. 2019;51(4):675-682. doi:10.1038/s41588-019-0367-1

35. Wasserstein RL, Lazar NA. The ASA statement on p-values: context, process, and purpose. *Am Stat*. 2016;70(2):129-133. doi:10.1080/00031305.2016.1154108

36. Howard DM, Adams MJ, Clarke TK, et al. Genome-wide meta-analysis of depression identifies 102 independent variants and highlights the importance of the prefrontal brain regions. *Nat Neurosci*. 2019;22(3):343-352. doi:10.1038/s41593-018-0326-7

37. Wray NR, Ripke S, Mattheisen M, et al. Genome-wide association analyses identify 44 risk variants and refine the genetic architecture of major depression. *Nat Genet*. 2018;50(5):668-681. doi:10.1038/s41588-018-0090-3

