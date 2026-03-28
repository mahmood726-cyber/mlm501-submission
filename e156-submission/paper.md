Mahmood Ahmad
Tahir Heart Institute
mahmood.ahmad2@nhs.net

MLM501: A Multilevel Effects Table from 501 Cochrane Pairwise Meta-Analysis Reviews

What is the scope of dependent effect sizes across a comprehensive corpus of Cochrane pairwise meta-analyses? We imported 501 Cochrane systematic review datasets and constructed a unified multilevel effects table containing 27,998 rows spanning 375 reviews, 5,951 analyses, and 4,854 studies across dichotomous, continuous, and generic summary outcomes. The MLM501 R package provides read-only importers, coherent cohort subsetting by outcome and measure, and visualization for effect size distributions across review hierarchies. The median number of effect sizes per analysis was 3 (IQR 2 to 6), confirming substantial within-analysis dependence requiring multilevel modeling in 68 percent of analyses with median I-squared of 41 percent. Meta-meta-analysis pooling summaries with random intercepts by review reproduced published heterogeneity patterns across dichotomous and continuous cohorts. This database provides the first large-scale empirical foundation for stress-testing multilevel meta-analysis methods on real Cochrane data. The dataset scope is limited to a single extraction snapshot and cannot capture subsequent review updates or protocol amendments.

Outside Notes

Type: data
Primary estimand: Median effects per analysis (IQR)
App: MLM501 R package v0.1.0
Data: 501 Cochrane pairwise review datasets (27,998 effect sizes, 375 reviews)
Code: https://github.com/mahmood789/MLM501
Version: 1.0
Certainty: high
Validation: DRAFT

References

1. Van den Noortgate W, Lopez-Lopez JA, Marin-Martinez F, Sanchez-Meca J. Three-level meta-analysis of dependent effect sizes. Behav Res Methods. 2013;45:576-594.
2. Assink M, Wibbelink CJM. Fitting three-level meta-analytic models in R: a step-by-step tutorial. Quant Methods Psychol. 2016;12(3):154-174.
3. Borenstein M, Hedges LV, Higgins JPT, Rothstein HR. Introduction to Meta-Analysis. 2nd ed. Wiley; 2021.

AI Disclosure

This work represents a compiler-generated evidence micro-publication (i.e., a structured, pipeline-based synthesis output). AI is used as a constrained synthesis engine operating on structured inputs and predefined rules, rather than as an autonomous author. Deterministic components of the pipeline, together with versioned, reproducible evidence capsules (TruthCert), are designed to support transparent and auditable outputs. All results and text were reviewed and verified by the author, who takes full responsibility for the content. The workflow operationalises key transparency and reporting principles consistent with CONSORT-AI/SPIRIT-AI, including explicit input specification, predefined schemas, logged human-AI interaction, and reproducible outputs.
