# Table identifiers match the article. Supplementary titles are kept off the data grids.
titles="""01|Study coverage by assay, epidemiological stage and analysis set
02|Distribution of oral and gut records by country, study and diagnosis
21|Records contributing to each figure by assay and stage
03|Alpha diversity before and after rarefaction to 5,000 reads
04|Within-stage dispersion of oral and gut communities
11a|Within-study differences in alpha diversity between IBD and controls
11b|Tests for variation in the IBD–control contrast across stages
16|Alpha diversity under balanced sampling and equal country weighting
17|Genus-level diversity by country and diagnosis
18a|Pairwise comparisons of alpha diversity across diagnostic groups
18b|Pairwise comparisons of alpha diversity within each stage
18c|Single-factor PERMANOVA of oral and gut community composition
28|Ordination coordinates and within-stage dispersion in IBD
28b|Median alpha diversity in IBD by stage
28c|Median alpha diversity by country and sampling site
28d|Pairwise comparisons of principal coordinate scores
28e|Overall tests of alpha diversity across diagnostic groups
28f|Tests of alpha diversity across diagnostic groups within stages
29|Study-specific standardized differences in alpha diversity and 95% confidence intervals
05|Agreement of stage contrasts with the linear mixed model
14a|Genus-level stage contrasts under three definitions of the analysis set
14b|Concordance of genus-level estimates with the final analysis
15a|Gut genus contrasts after exclusion of selected studies
15b|Stability of gut genus associations after study exclusion
19a|Genus-level stage contrasts from four differential abundance methods
19b|Agreement in direction and significance across four methods
20a|Numbers of differentially abundant genera for each country pair
20b|Genus-level differences between countries in oral and gut profiles
06|Detection and abundance of oral reference species by source population
06b|Oral detection across the reference list and four analysis sets
07a|Oral–fecal overlap in participants with CD and controls in Singapore
07b|Observed and randomly reassigned oral–fecal pairs in Singapore
08|Differences in fecal oral enrichment scores overall and by stage
08b|Unadjusted median fecal oral enrichment scores by diagnosis and stage
08c|Detectable oral enrichment across reference species thresholds
08d|Fecal oral enrichment by cohort and IBD subtype
08e|Discrimination of IBD and controls across oral prevalence thresholds
08f|Cohort-specific and pooled differences in oral enrichment between IBD and controls
08g|Cohort-specific and pooled differences in oral enrichment by IBD subtype
08h|Fecal abundance contrasts for 11 oral reference species by stage and subtype
08i|Mean fecal relative abundance of candidate species by stage and diagnosis
08j|Cohort-weighted mean fecal abundance of the 11 species in Figure 5F
08k|Oral detection and fecal coverage of the 305 reference species
08l|Pooled differences in oral enrichment under three reference lists
08m|Within-cohort differences in oral enrichment under three reference lists
09|Epidemiological stage as a moderator of the IBD–control difference in oral enrichment
09b|Tests of stage moderation after omission of each cohort
23|First-visit and participant-median estimates in longitudinal studies
24|Fecal microbial features in reference populations
25|Reference species detected before and after inclusion of the Italian cohort
25b|Species newly meeting each oral detection criterion
26|Within-person and reassigned oral–fecal comparisons in Italy
27|Oral species detection under alternative maternal age criteria
33|Overlap of oral reference species across Figures 5–8
10|Tests for variation in fecal species associations across stages
22|Fecal species associations with IBD overall and by stage
30|Stage-specific effects for oral species with estimable moderator tests
12|Total pathway abundance and contributions of eight oral-associated species
31a|Sensitivity of pathway contributions to exclusion of individual studies
31b|Contributions of 485 shared species–pathway pairs
31c|Monte Carlo precision of pathway abundance and share tests
31d|Numbers of eligible and significant pathways by species set and metric
31e|Selection of pathways for Figure 7C and 7D
31f|Pathway contributions by cohort, stage and diagnosis
31g|Community pathway profiles by functional category and IBD subtype
31h|Community pathway profiles by functional category in IBD and controls
31i|Differences in community pathway abundance shown in Figure 7B
31j|Community pathway contrasts in participants with species-stratified profiles
31k|Species-specific contributions to the pathways in Figure S19
31l|Availability of shared pathway annotations for the 11 species in Figure 5F
31m|Contributions of Fusobacterium nucleatum to 35 shared pathways
31n|Pathway contributions across species sets and sensitivity analyses
31o|Eligibility of each pathway for tests of abundance and share
31p|Species–pathway pairs included in each analysis set
31q|Concordance of fecal species detection and pathway attribution
31r|Sensitivity analyses under the earlier definitions of the species set
13a|External discrimination by cohort and model
13b|Paired differences in external AUROC by stage
32a|Discrimination in each held-out development cohort
32b|Mean performance across held-out development cohorts
32c|Oral model coefficients and apparent discrimination in the development set
32d|External AUROC and 95% confidence intervals by stage
32e|Difference in mean AUROC between the joint and gut-only models
32f|Predictor counts in each random forest training fold
34a|Genus-level stage contrasts in restricted analysis sets
34b|Stability of genus associations under sample restrictions
34c|Study and diagnostic composition of the restricted analysis sets
34d|16S profiles by amplicon region, stage and diagnosis
34e|Prevalence and relative abundance of genera by stage
35a|Country pairs within and across epidemiological stages
35b|Distribution of counts of differentially abundant genera across country pairs
35c|Relative abundance of Veillonella in China and the United States"""
titles=dict(x.split('|',1) for x in titles.splitlines())
notes="""01|Records count assays. Specimens combine confirmed cross-assay matches. Participant IDs are unique within study. Unlinked specimens do not contribute to the participant count. Totals overlap.
02|Each record represents one assay. IBD without a subtype is listed separately from CD and UC. Controls include reference groups.
21|A record may contribute to several figures. Counts include all applicable sets within each figure.
03|Full sequencing depth and one draw of 5,000 genus-assigned reads refer to the same profiles. Quartiles describe the distribution across profiles.
04|Distances are measured from the stage-specific spatial median in the first three ordination coordinates.
11a|Hedges’ g is the standardized difference between IBD and controls, in that order. See T29 for 95% confidence intervals.
11b|The six tests cover two sites and three metrics. Counts by stage refer to studies. KH, Knapp–Hartung.
16|The limits describe the distribution of stage means over 1,000 draws. The equal-country mean assigns each country the same weight.
17|Counts refer to profiles. Richness is the number of genera observed at 5,000 reads. T28c combines diagnostic groups.
18a|All stages are pooled. Wilcoxon rank-sum tests compare each pair of diagnostic groups, with Benjamini–Hochberg adjustment within site and metric.
18b|Wilcoxon rank-sum tests use Benjamini–Hochberg adjustment within each combination of site, metric and stage.
18c|Each model includes one factor. R2 is a fraction; factors can explain overlapping variation. Oral sampling site does not apply to gut profiles.
28|The ordination is fixed. Stage-specific spatial medians were re-estimated among participants with IBD.
28b|CD and UC profiles are pooled. Richness counts observed genera at 5,000 genus-assigned reads.
28c|Medians pool diagnostic groups within each country and sampling site.
28d|Each rank-sum test compares scores on one axis. The two medians follow the order of the groups.
28e|Kruskal–Wallis tests compare controls, UC and CD within each sampling site and metric.
28f|Kruskal–Wallis tests compare controls, UC and CD separately within each stage.
29|Negative Hedges’ g indicates lower diversity in IBD. Confidence intervals apply to individual study estimates.
05|Direction is relative to the linear mixed model (LMM). Directional agreement alone does not require statistical significance.
14a|Each analysis set has its own tested genera and multiple-testing correction. Contrasts subtract the second stage from the first.
14b|Estimates are compared for genera tested in both sets. The underlying samples overlap.
15a|The set of genera and the scaling of centered log-ratio values are held fixed.
15b|Retained genera have matching effect directions and adjusted P < 0.05 in both fits.
19a|The effect compares the first stage with the second. The four methods use different coefficient scales.
19b|Consensus requires adjusted P < 0.05 and the same direction in all four methods.
20a|Significance is assessed across genera separately for each site and country pair.
20b|The effect is the first country minus the second. Country codes match those in T20a. Tests are adjusted across genera within each site and pair.
06|Relative abundance is expressed as a percentage of the full profile. Prevalence is a fraction of profiles. Species are matched by reported name.
06b|Detection requires at least one oral profile meeting the criterion. See T33 for membership of each species set.
07a|CD minus control. P values were adjusted across the three measures of oral–fecal overlap.
07b|Means are percentages of fecal abundance attributable to shared species. The null distribution uses 9,999 within-group reassignments.
08|The effect is case minus control on the log10(OES in percent + 0.0001) scale. The primary and extended populations overlap. I2 is a percentage.
08b|Medians are unadjusted. OES is expressed as a percentage of fecal relative abundance.
08c|The threshold is oral prevalence in percent. Positive profiles have a fecal OES above zero.
08d|AUROC describes discrimination. P values and symbols refer to the case–control rank test of OES.
08e|P values refer to study-blocked rank tests adjusted across thresholds. The same 1,147 profiles contribute to each threshold.
08f|All rows compare IBD with controls on the log10(OES in percent + 0.0001) scale. The last row pools the nine cohorts. HC3 denotes robust standard errors.
08g|CD and UC comparisons can share controls. Pooled rows combine the corresponding cohort estimates. Effects are on the log10 OES scale.
08h|Effects are standardized differences. P values were adjusted across 11 species per contrast. Stage 1 UC was not estimable. Singular fits are flagged.
08i|The heatmap shows the log10 transformation of cohort-averaged relative abundance in percent.
08j|Diagnostic groups are averaged within cohort, then cohorts are weighted equally. T08k instead weights individual profiles equally.
08k|Oral counts refer to 447 profiles. Study columns indicate name coverage (1, present; 0, absent). Fecal means include zeros across 1,147 profiles.
08l|Models use 1,132 adults; detection counts use 1,147 profiles. Adjustments cover three primary comparisons and two post hoc checks separately.
08m|Each cohort uses the same participants and covariates for all three reference lists. Differences compare IBD with controls on the log10 OES scale.
09|Counts by stage refer to studies. Reassignments preserve the number of countries in each stage. HC3 denotes the robust variance estimate.
09b|Each test excludes the indicated cohort. Stage counts describe the remaining studies.
23|First-visit and within-participant median analyses use overlapping participants. The two summaries are reported separately for each feature.
24|Reference populations are described separately from case–control comparisons. Abundances are percentages.
25|Counts refer to species. The combined population includes the Italian profiles; counts across sources are not additive.
25b|Each flag indicates a newly met criterion after adding Italy. A species detected previously can newly exceed 0.1%.
26|Pairing definitions overlap. P values were adjusted across three measures within each definition.
27|Detection counts refer to species. Thresholds are percentages. Newly detected species are relative to the prior reference profiles.
33|The four columns indicate distinct selections for the abundance heatmap, species meta-analysis, pathway analysis and oral classifier. Oral counts use 447 profiles.
10|Study counts are given by stage. Test status distinguishes sparse coverage from estimable contrasts. KH, Knapp–Hartung.
22|The primary overall analysis tests 233 species. Means are percentages; model effects use transformed proportions. I2 is a percentage. HC3 denotes robust estimates.
30|Four reference species have overall and stage-specific estimates. The moderator P values are species-level results repeated across rows.
12|Group means are fractions. Differences (IBD minus control) and interval limits are percentage points. The denominator for the share excludes undefined values.
31a|The 29 pathways are evaluated with all studies and after each omission. Ineligible tests retain their exclusion reason in the eligibility column. Effects are percentage points.
31b|Means and differences are percentage points. Adjusted P values describe the combined eight-species contribution, not individual species.
31c|The same tests are evaluated using 10,000 and 100,000 draws. Group means are fractions; differences are percentage points.
31d|The primary set includes eight species with shared annotations. The seven orally detected species differ from the earlier seven-species set.
31e|Pooled contribution ranks pathways eligible for both tests. The selection column identifies the 14 pathways shown. Differences are percentage points.
31f|One cohort represents each stage. Counts exclude undefined shares. Means are percentages.
31g|Mean abundance is the fraction of total community pathway abundance assigned to each category.
31h|Mean abundance is the fraction of total community pathway abundance assigned to each category.
31i|Group means and case-minus-control differences are fractions. Multiplication by 100 yields percentage points.
31j|The 397 pathways were assessed in 282 adults. Group means are fractions. Differences and confidence limits are percentage points.
31k|Unavailable annotations are distinct from zero abundance. Pooled mean contribution is a percentage. Counts refer to adults.
31l|The current set requires the same species and pathway annotation in all three cohorts. Annotation counts differ from counts of positive profiles.
31m|For F. nucleatum, none of 35 abundance tests met the 5% prevalence threshold. One share test was eligible. The eight-species results refer to separate tests.
31n|Each metric and analysis set has its own test family. Means are fractions and effects are percentage points. Group counts include eligible observations.
31o|The denominator counts finite values in studies with cases and controls. The eligibility column gives the reason for each excluded test.
31p|Each species set is defined by its eligible species–pathway pairs. Shared annotations and nonzero observations are distinct criteria.
31q|The same fecal profiles are assessed for species detection and pathway attribution. The adjusted P value comes from the separate species analysis in Figure 6.
31r|Earlier definitions are retained for sensitivity analyses only. Group means are fractions and effects are percentage points.
13a|The four models use identical evaluation profiles within each cohort. Sample counts repeat across models.
13b|AUROC differences subtract the second model from the first. Confidence intervals apply to individual contrasts.
32a|Each development cohort is held out once. Counts repeat across the four models.
32b|Each of the five held-out cohorts receives equal weight. The confidence limits refer to AUROC.
32c|Individual species and the fitted model are evaluated in the development set. The standardized coefficient uses the training standard deviation.
32d|All models use the same 81, 37 and 157 external profiles in stages 1, 2 and 3, respectively.
32e|The difference is the joint model minus the gut-only model, averaged across held-out cohorts.
32f|Each row describes one training fold. The parameter mtry is the number of candidate predictors at each split.
34a|Effects are first minus second stage in standardized CLR units. Adjustment is within site, stage pair and refit. Suppressed tests are unavailable.
34b|Profile counts span all three stages. Retained genera show the same direction and adjusted P < 0.05 in the full and restricted analyses.
34c|Restrictions overlap. The Chinese and Israeli exclusions remove the named studies. Stage is a country-level classification.
34d|Counts describe profiles, grouped separately by sampling site, stage and amplicon region.
34e|Prevalence is a fraction. The mean, median and quartiles are percentages of genus-assigned counts, including zeros.
35a|Counts use the country contrasts in T20a and T20b and stage assignments in T21. Each country pair is counted once per site.
35b|The grouping levels overlap. The summaries describe counts per country pair without treating pairs as independent observations.
35c|The China-minus-United States estimate is repeated for both country rows within site. Relative abundance is reported as a fraction and a percentage."""
notes=dict(x.split('|',1) for x in notes.splitlines())
