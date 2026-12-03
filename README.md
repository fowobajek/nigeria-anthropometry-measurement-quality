# Measurer overlap, repeat anthropometry and stunting prediction in Nigeria

This repository reproduces the assignment-feasibility audit, paired anthropometric summaries and secondary temporal prediction analysis from the 2018 and 2024 Nigeria Demographic and Health Surveys. The question is whether ordinary cluster-held-out validation can be compared with validation that also excludes measurers appearing in the test set. In these data every five-fold and three-fold candidate failed both prespecified thresholds. Consequently there is no primary prediction-error contrast. The repeat-measurement analysis and the 2018-to-2024 prediction analysis use separate estimands.

## Inputs and software

Apply to [the DHS Program](https://dhsprogram.com/data/available-datasets.cfm) for access to the Nigeria 2018 and 2023–24 SPSS recodes. The analysis labels the latter survey 2024. Unpack one copy of each household member (PR), household (HR), child (KR) and women's (IR) recode for both rounds beneath one input directory. The exact filenames and source fields are in [input_fields.csv](input_fields.csv). Input files are located recursively, with case-insensitive filename matching. Licensed survey data, individual records, fitted models, and individual predictions are excluded from this repository.

The archived analysis used R 4.6.1. Install the required packages in R:

```r
install.packages(c("data.table", "haven", "tidyselect", "gbm", "ggplot2"))
```

From this checkout, run either command with your own input location and a new or empty output directory:

```sh
Rscript --vanilla run.R audit "/path/to/authorized/surveys" "./output/audit"
Rscript --vanilla run.R analyse "/path/to/authorized/surveys" "./output/full"
```

The audit constructs the cohort, checks the folds, summarises repeat measurements and draws the assignment and agreement figures. The full command also uses 1,000 rescaled survey bootstrap replicates and fits the temporal model. The output directories contain aggregate results and plots. Some figure panels display individual paired readings without identifiers; the public repository contains only the code. Draw files contain one aggregate estimate per target per replicate. Analytic records and participant-specific predictions stay in memory.

## Cohorts, calculations and interpretation

The study conditions on de facto household members younger than five years with valid height-for-age z-scores and positive household weights. The primary roster supplies sex, age, anthropometry, measurer, household, stratum and cluster. Household attributes and maternal/child interview features are left joined. Within a survey, ambiguous child-to-household-member links are excluded from the maternal linkage. Eligible children remain in the cohort in the absence of a linked maternal care history. Source code applies the survey-specific missing-value conventions and training-only encoding.

The feasibility audit splits 2024 primary sampling units within strata. For each held-out fold it removes ordinary training records associated with any test measurer. Every candidate fold must retain at least half the ordinary training records and 20 distinct measurers. The fallback uses three folds after the initial five-fold design proves infeasible. See the saved fold sizes, percentages and measurer counts in the output table.

Paired analyses subtract the repeat from the first measurement. Source measurements use integer tenths; threshold flags use strict comparisons at 1 cm or 0.2 kg and at half and double these cutoffs. The reason table stratifies each survey's paired observations by HC35: code 1 denotes random selection, code 2 a z-score flag, and code 3 both. This is a post hoc descriptive interpretation of the observed subset. The agreement table reports unweighted absolute quantiles; the interval table includes weighted quantiles and the uncertainty in each descriptive limit of agreement. Household weights apply within the observed paired subset.

For temporal prediction, the binary response is height-for-age z-score below −2. The model tunes Bernoulli gradient boosting on a stratum-balanced PSU split of 2018, refits using all eligible 2018 children, and evaluates the later 2024 test cohort. The grid crosses two learning rates, three interaction depths and three minimum leaf sizes with tree counts evaluated from 50 through 1,000 in steps of 50. Subgroup reporting requires at least 20 events, 20 nonevents and 10 contributing PSUs. The full design frame for bootstrap sampling includes interviewed women's clusters across the relevant survey rounds. Within each stratum the algorithm resamples one fewer cluster than the observed total with replacement and rescales selection counts. Temporal intervals condition on the trained model. Neither repeat readings nor the temporal model identify measurer-specific bias.

## Files

[R/cohort.R](R/cohort.R) reconstructs the eligible roster and linked features. [R/models.R](R/models.R) contains preprocessing, grouped folds, tree fitting and weighted performance calculations. [R/agreement.R](R/agreement.R) implements the feasibility audit, pair summaries and reason tabulations. [R/inference.R](R/inference.R) computes percentile intervals. [R/figures.R](R/figures.R) creates the figures for the assignment and paired-reading analyses. [run.R](run.R) executes these steps and records the local R session information.
