# Project memory

## Results audit — December 7, 2026

The user supplied a four-page Results section in chat and requested verification against the project. **Do not edit analysis or processing scripts to address these findings yet.** Review discrepancies with the user one at a time and obtain approval before changing scripts or analysis decisions. This audit changes only this memory file. Pre-existing working-tree changes were `.DS_Store`, `.gitignore`, and `analyses/FigS4_patch_transitions.R`; leave them untouched.

Audit method: inspected the relevant scripts, saved state lookup, saved transition table, survey data, SOFA workbook, spatial layers, and saved Table S2 image. Reproduced selected calculation expressions in isolated child environments, skipping `rm()`, plots, and exports. Existing script seeds were retained for reproduction and the live RNG state restored. Re-running the Fig2 classifier reproduced every saved lookup state. Numerical reproduction confirms the current implementation, not necessarily its inferential validity. Audit environments remain under the single `audit` object in the R session, if the session persists. An optional RDS write to the supplied scratch directory was denied by session permissions; no retry or alternate write was made.

### User clarification — Figure 3 classification workflow

On December 7, 2026, the user confirmed that using predicted annual patch states where available and falling back to the diver-called state when no prediction matches is **the intended workflow**. Figure 3 uses `pred_patch` from `zone_level_data.rda`, not `site_type` directly. Step9 constructs this field from annual transition-table assignments and explicitly fills missing assignments with `site_type` at line 412. Do not characterize this fallback, or resulting label differences alone, as a bug or force Figure 3 to use the Fig2 lookup. Earlier assistant statements that the figures must be harmonized were too strong. The fallback should be described when documenting classification; differences in analysis units remain descriptive context, not automatic evidence of an error.

Follow-up inspection: the current saved transition table has no matching `(site, site_type, zone)` prediction for the INCIP observations at polygon13/REC_05/Deep and polygon14/REC_05/Shallow, or the BAR observation at polygon17/REC_05/Shallow. Their stored 2025 `pred_patch` equals the diver call, consistent with the intended fallback. No per-record provenance flag exists to prove the historical fallback operation. No script or data changes were approved or made.

### Review queue: discrepancies and qualifications

| ID | Finding | Evidence / proposed review |
|---|---|---|
| R01 | Classification fallback accepted as intentional; retain analysis-unit differences as context, not a confirmed bug. | User confirmed the Figure3 predicted-state/diver-fallback workflow; see clarification above. Fig1/Fig2 use 94 patch × site × zone × year observations (BAR29, INCIP28, FOR37 pooled). Fig3 uses all 98 survey rows and `pred_patch` (BAR30, INCIP31, FOR37). Fig4 takes the modal `pred_patch` per polygon/year and has 44 matched polygons. IDs16/17 each contain REC_04 and REC_05 observations in both years. IDs13/14 contain FOR and INCIP survey observations within the same site/zone/year; Fig1/Fig2 average those and use modal/classifier states, while Fig3 retains them separately. There are no exact duplicate full survey rows. Do not harmonize labels, drop rows, or change aggregation without explicit approval. |
| R02 | Otter-occupancy Hedges' g is reported as 0.56 but reproduces as **0.53**. | Exact INCIP−BAR g=0.5309291, bootstrap95%CI[0.02216115,1.03480293]. Saved `tables/TabS2.png` also says0.53[0.02,1.03]. Source: `analyses/Fig1D_TabS2_effect_size_plot.R:201–256,299–325`. This is the only mismatching reported Hedges' g point estimate. |
| R03 | Foraging summaries reproduce the live figure's simulated normal approximations, not the workbook's original posterior quantiles. | `analyses/Fig3_sofa_output.R:50–71` simulates5000 `rnorm(mean,sd)` draws per state without a seed. Therefore plotted medians/intervals vary between runs and discard posterior skew. The workbook already supplies q5/q50/q95. Compare the table below. No raw posterior draws were found locally. Review whether to use the original marginal quantiles and obtain actual draws for plotting; do not silently relabel approximations as posterior samples. |
| R04 | “Biomass density ... did not decline monotonically across recovery states” conflicts with the current summaries. | Both means and medians decline BAR→INCIP→FOR. Means510.6639→317.4440→234.0483g/m²; medians461.6656→187.9723→163.6355g/m². Incipient being intermediate is consistent with monotonic decline, not evidence against it. Source: Fig3:440–455. This is a descriptive inconsistency, not proof of a significant ordered trend. |
| R05 | Exposure percentages are medians of survey-row proportions, not pooled percentages of all urchins. | Fig3:457–465 explicitly computes100×median(exposed_prop): BAR98.1%, INCIP22.4%, FOR8.8%. Wording “98% of sea urchins were exposed” does not specify this estimand. Mean survey-row percentages instead are approximately89.4%,38.6%,20.4%. Do not substitute means or pooled ratios without user agreement. |
| R06 | Patch-transition description omits two transition types. | In44 matched polygons, the three reported counts are correct (3INCIP→FOR,3BAR→INCIP,3INCIP→BAR), but there are also **3BAR→FOR and2FOR→INCIP**. This reconciles6/14 barren-start recoveries with only3BAR→INCIP. The complete transition matrix appears below. Remove the duplicated FigureS4 reference when prose is revised. |
| R07 | The occupancy-change comparison uses only10 of14 barren-start polygons. | MeanΔ2.719172 (n=4 recovering) vs−1.424539 (n=6 persisted), Wilcoxonp=0.03809524. Although6recover/8persist in the transition/model data, two per group lack a scan-derived mean in one year and are excluded from `df_delta`. Missing IDs:28,41(recovering),39,48(persisted). State the analysis-specific n; do not imply all14 entered this test or impute missing observations without approval. |
| R08 | “Occupancy” is not consistently the same metric, and zero/coverage handling needs review. | Fig1:235–239 and Fig4:292–297 compute mean total otters on dates with patch-assigned scan records (conditional mean count, not frequency of use across all survey dates). Fig1 replaces unmatched annual metrics with0. Fig4's logistic models instead use occupancy frequency and log(1+total count), filling absent patch-date records with0 across18distinct2024dates/13distinct2025dates. It is not established that every patch was actually surveyed on every date. Distinguish abundance/conditional mean count from occupancy frequency; confirm survey effort before changing zeros or tests. |
| R09 | Habitat baseline/clustering description does not match the documented date range and selection stages. | Manuscript says max canopy extent1990–2014. `output/Step1_define_landsat_clusters.R:51–74` selects positive-canopy locations in **2004–2013 inclusive**, clusters spatial distances, and cuts at500m. Step2 describes123original clusters; saved named layer has73retained cluster/site IDs after spatial trimming/manual mapping in Step3. Thus73is supported for the curated study set, not clearly the original clustering result. |
| R10 | “73clusters dissolved into44distinct patches” is not established by available spatial provenance. | 44matched surveyed polygons is verified; it is not automatically the total number of spatially delineated patches. `site_patch_polygons.shp` has50feature records and61single POLYGON components after the same cast used by Fig4. Step7:210–290 buffers/unions/smooths;343–363 describes manual QGIS shoreline/depth edits. The intermediate dissolution count of44was not independently established. Do not replace44with50or61without defining the intended geographic unit. |
| R11 | Barren-involving PERMANOVA contrasts have unequal dispersion. | Exact pairwise tests reproduce, but dispersion Holm-adjustedp=0.0003 for INCIP−BAR and FOR−BAR (F26.5866and29.8458). INCIP−FOR has dispersionp=0.5087, matching0.509. Reporting only the latter omits a qualification for the other contrasts. |
| R12 | Repeated observations and state assignment limit inferential interpretation. | Fig2:653–657 explicitly says pooled-year rows are treated as independent and predicted2025states use the habitat variables being tested. Permutations are unrestricted. Fig1 bootstrap independently resamples pooled state rows, including repeat polygons/years, rather than preserving patch dependence. These numbers reproduce, but do not constitute independent validation or account for the repeated design. “Persistent forests” is also not equivalent to yearly FOR observations; some forests are new, newly sampled, or subsequently decline. Review design/terminology before treating reproducedp-values/CIs as final. |
| R13 | The1D otter-use model is not independent corroboration of the2D model. | Fig4:353–378 constructs the index from the fitted2D model's own linear predictor using the same recovery outcomes, min–max scales it, and refits those outcomes. This is an in-sample re-expression of the fitted2D surface; its positive gradient is not independent directional evidence. Standard refit SEs treat the learned score as fixed. The index is not an empirical percentile, despite the panel's axis label. Reported26.9%/56.8% are at index0.1/0.9, not endpoints0/1 (23.9%/60.7%). |
| R14 | Claims of increasing otter use/recovery need the component signs and uncertainty. | In2D logistic model occupancy coefficient+1.0030(p0.5183), but log-total-otter coefficient−0.8927(p0.5648). It is not a gradient of both predictors increasing together. The1D p0.5157does not support a significant recovery-prediction claim. Opening language should not imply significance or demonstrated predator causation. |
| R15 | Barnacle-cover direction is unsupported and appears reversed in current summaries. | Manuscript says greater barnacle cover in incipient than forest. Under the pooled Fig2 annual final labels, mean cover is~1.20%INCIP vs2.31%FOR, medians0vs0.781%. Under diver labels, means~1.14%vs2.33%. Fig2B displays random-forest importance, which alone has no direction. Crustose coralline mean cover is higher INCIP(~33.2%)thanFOR(~27.8%), but do not generalize that to all coralline forms. Review intended data/state definition and whether this direction came from a different analysis. |
| R16 | Energetic-condition wording overstates an ordered gradient. | Gonad means are BAR4.15, INCIP7.70, FOR7.27: incipient and forest are similar, with incipient numerically higher, not strictly increasing BAR→INCIP→FOR. “Despite lower mean gonad index ... both barrens and incipient forests” is not accurate relative to forest for incipient. More generally cross-sectional effect-size contrasts do not alone identify longitudinal correlates of transitions or causal density-mediated predator effects. |

### Confirmed numerical claims

| Claim | Reproduced result | Notes |
|---|---|---|
|2024annual counts|16FOR,14BAR,14INCIP; total44|Verified in saved `output/lda_patch_transitions.rda`, object `transitions_tbl_constrained`.|
|2025annual counts|21FOR,12BAR,13INCIP; total46|Includes new REC_14Shallow(FOR), REC_13Deep(BAR).|
|Matched count|44|Matched2025counts:20FOR,11BAR,13INCIP.|
|Barren-start recovery|6/14=42.857%=42.9%;8persist|MatchesFig4.|
|Concealment means|BAR 0.1006424, INCIP 0.6034229, FOR 0.7740344|Reported 0.10, 0.60, 0.77 reproduce; state n = 29, 28, 37.|
|Concealment INCIP vs BAR test|W = 96, p = 7.7210233103e−7|Wilcoxon rank-sum, continuity correction; ties use asymptotic p.|
|Concealment INCIP vs FOR test|W457.5,p0.4263|Lower mean is descriptive; this Wilcoxon comparison is not significant, although independently bootstrapped gCIexcludes0. Do not conflate these estimands/tests.|
|Overall PERMANOVA|F(2,91)=4.4211,R²0.08856,p0.0001|MatchesF4.42,p<0.001;9999unrestricted permutations.|
|PCA|PC1 = 13.432439%, PC2 = 8.929989%, sum = 22.36243%|Reported 13.4%, 8.9%, 22.4% are mutually consistent after rounding unrounded values.|
|INCIP vs FOR PERMANOVA|n28/37,F(1,63)=1.691207,R²0.02614277,pHolm0.0126|DispersionpHolm0.5087.|
|INCIP vs BAR PERMANOVA|n28/29,F(1,55)=5.786215,R²0.09518959,praw0.0001,pHolm0.0003|ReportedF5.79,p<0.001reproduce; seeR11.|
|FOR vs BAR PERMANOVA|n37/29,F(1,64)=6.979552,R²0.09833187,praw0.0001,pHolm0.0003|ReportedF6.98,p<0.001reproduce; seeR11.|
|Gonad-index mean±SE|BAR4.15±0.49(n28);INCIP7.70±0.56(n29);FOR7.27±0.40(n33)|8of98Fig3rows lack finiteGI. Values are percent-scale index points; preprocessing usesmean_gi/100to compute mass.|
|Median exposure|BAR98.1%,INCIP22.4%,FOR8.8%|Reported98%,22.4%,8.8%reproduce; n30,31,37. No missing/invalid exposures. These are medians, seeR05.|
|Barren-startΔmean comparison|2.719172vs−1.424539,p0.03809524|Reproduces2.72vs−1.42,p0.038but n4vs6,seeR07.|
|2D modelp-values|occupancy0.5182639;log-total0.5647907|Both>0.5as reported.|
|1D coefficient|β1.594411,SE2.453194,p0.5157358|Matches1.59±2.45,p0.52; seeR13.|
|1D odds ratio|exp(β)=4.925426|Matches4.93across index0→1.|
|1D probabilities|0.2687158at0.1;0.5681681at0.9|Matches26.9%/56.8%; not full-gradient endpoints.|

### Hedges' g reproduction

Values below reproduce `analyses/Fig1D_TabS2_effect_size_plot.R` and the saved `tables/TabS2.png`. Positive means higher in incipient. All script confidence intervals are2000-resample percentile bootstrap95%CIs, with the existing script seed. The reported gvalues match exceptotter0.56shouldbe0.53under this implementation.

|Variable|INCIP−BARg[95%CI]|INCIP−FORg[95%CI]|
|---|---|---|
|Urchin concealment|1.61[1.05,2.48]|−0.53[−1.08,−0.03]|
|Urchin gonad mass|0.68[0.14,1.28]|−0.22[−0.80,0.29]|
|Kelp recruit density|0.64[0.49,1.17]|0.04[−0.36,0.59]|
|Sea otter metric|0.53[0.02,1.03]|−0.10[−0.47,0.47]|
|Urchin biomass density|−0.50[−0.98,−0.01]|0.36[−0.14,0.88]|
|Reef rugosity|−0.59[−1.17,−0.12]|−0.69[−1.15,−0.26]|
|Purple urchin density|−0.44[−1.02,0.07]|0.46[−0.06,0.97]|
|Reef relief|−0.47[−1.08,0.03]|−0.30[−0.76,0.17]|

All six INCIP−BAR effects claimed to exclude0do so under this bootstrap implementation. Only rugosity and concealment exclude0for INCIP−FOR. Gonad-mass finite n:BAR27,INCIP26,FOR33; other listed predictors:BAR29,INCIP28,FOR37. Marginal biomass/otter bootstrap significance needs the dependence/design caveat inR12; do not interpret as robust merely because it reproduces.

### SOFA original summaries versus manuscript

Source:`output/sofa/SOFA_Results_2025-10-31.xlsx`, sheet`propforagingeffort`; workbook posteriorq50and[q5,q95], multipliedby100. These are the existing model's marginal summaries, not newly simulated approximations.

|State|Manuscript median%[90%CrI]|Workbook median%[90%CrI]|
|---|---|---|
|FOR|21.0[16.3,25.9]|20.979500[16.386295,26.197420]→21.0[16.4,26.2]|
|INCIP|6.1[3.4,8.6]|5.915335[3.691040,8.766382]→5.9[3.7,8.8]|
|BAR|7.6[4.8,10.7]|7.580035[5.012151,10.613630]→7.6[5.0,10.6]|

The current live `eta_sum` rounded to the manuscript numbers, consistent with normal-approximation provenance. Normal draws in the figure are neither original posterior draws nor guaranteed within [0,1]. Marginal interval overlap alone is not a formal comparison of posterior state differences; joint draws were unavailable.

### Complete matched transition matrix

Rows are2024states; columns2025states. Reproduces the saved transition table and Fig4's modal-polygon transition lookup; total44.

|2024→2025|BAR|INCIP|FOR|Total|
|---|---:|---:|---:|---:|
|BAR|8|3|3|14|
|INCIP|3|8|3|14|
|FOR|0|2|14|16|
|Total|11|13|20|44|

### Source map

|Topic|Primary files|
|---|---|
|Figure1effects/concealment|`analyses/Fig1D_TabS2_effect_size_plot.R`;`tables/TabS2.png`;`output/scans/scans_data.csv`|
|Figure2classifier/PCA/PERMANOVA|`analyses/Fig2_incipient_correlates.R`;`output/patch_state_lookup_2024_2025.csv`|
|Figure3energetics/exposure/foraging|`analyses/Fig3_sofa_output.R`;`output/sofa/SOFA_Results_2025-10-31.xlsx`|
|Survey rows and biomass/GI processing|`output/survey_data/processed/zone_level_data.rda`;`output/Step9_FigS3_prep_benthic_data.R`|
|Figure4otter use|`analyses/Fig4_scans_occupancy.R`;`output/gis_data/processed/site_patch_polygons.shp`|
|Transitions|`analyses/FigS4_patch_transitions.R`;`output/lda_patch_transitions.rda`|
|Clustering/spatial provenance|`output/Step1_define_landsat_clusters.R`;`output/Step2_calculate_kelp_area_by_cluster.R`;`output/Step3_FigS1_name_clusters_create_KML.R`;`output/Step7_FigS2_create_landsat_convex_hulls.R`;`output/landsat/processed/named_clusters.geojson`|

The Fig2 transition-table and lookup export statements are commented out. Its join of2025predictions by`patch_id`alone generates a many-to-many warning before keeping the first row per polygon. The fresh classifier lookup itself matched the saved CSV, but this does not resolve the spatial-unit/aggregation ambiguities inR01. Some raw preprocessing inputs are on an external server; manual QGIS edits and raw SOFA posterior samples cannot be fully reconstructed from this repository.
