# PaperBot state
Core: v0.1 | Updated: 2026-12-23 | Repository/branch: river-corridors-sfa/metabolism_allometry/main

## Roadmap
Research question(s): Does river metabolism show consistent organization across stream sizes, and does that organization differ between gross primary production (GPP) and ecosystem respiration (ER)?

- H1 predicts superlinear continental scaling (exponent > 1) for each process.
- H2 predicts increasingly consistent exponents (narrower interquartile ranges) from HUC8 to HUC4 to HUC2.

### Writing workstream
- [done] Exploratory figures are substantially complete. Additional H2 fits and sensitivity checks are available below.
- [current] Manuscript drafting has begun. The working sequence is watershed examples → continental allometry → watershed-scale variability → stream-size contributions.
- [next] Map each hypothesis to panels for both processes and decide where H2 fits before numbering figures.

Last work: The H2 analysis extended the watershed comparison across three scales and examined precision and network structure.

Next step: Check the draft outline against the working sequence and flag panels needing revision. Figure numbers below identify existing exports and remain provisional.

### Code review and rewrite workstream
- [done] Initialized review on 2026-12-23. Scientific trust takes priority over computational efficiency.
- [current] B1 — Gate 4 predictive performance. Gate 3 passed and the replication branch is closed.
- [next] B2 — Check spatial keys and network routing, including cross-boundary paths.
- [next] B3 — Review cumulative metabolism and completeness criteria.
- [next] B4 — Challenge allometric fits, breakpoint robustness, statistical dependence and hypothesis tests.
- [next] B5 — Regenerate figures from verified inputs and review repository hygiene.

B1 sequence: scientific foundations → model comparison → network coverage → completeness sensitivity → final model selection.

Scientific gates: characterize training distributions (Gate 1 passed) → justify eligibility (Gate 2 conditionally passed, A/B/C advance) → justify model modifications (Gate 3 passed) → validate predictive performance on common, unmodified held-out observations (Gate 4 current) → establish prediction plausibility. Only scientifically defensible models advance to network coverage and analytical feasibility tests.

Each block follows understand → challenge → manually rewrite → verify. All results remain open to revision.

Last work: B1.4a benchmarked the original seven-predictor forests on the same five site folds as B1.4. Paired daily and monthly comparisons are complete. Gate 4 remains open and no candidate has been rejected.

Next step: Review limited GPP transfer and the tradeoff between area-dependent bias and direct circularity with Chat. Discuss ER separately before any Gate 5 work.

## Decisions
| Date | Decision | Rationale/evidence | Unresolved uncertainty |
|---|---|---|---|
| 2026-12-23 (status) | Give GPP and ER equal priority. Deprioritize ecoregion analyses for the main manuscript. | Both hypotheses concern stream size and watershed scale. | Final panels and numbering remain open. |
| 2026-10-29 (migration record) | Use six predictors without `uparea` for both processes. | Reduces direct circularity with drainage-area scaling. Retain area for routing checks and allometry. | Other predictors may still encode stream size. |
| Undated | Revised eligibility implemented separately in script 50. | Step 01a checks finiteness and negates ER without filtering by sign. Script 50 then keeps only positive responses before splitting, meaning raw ER < 0 and GPP > 0. | Step 01b reads the step 17 directory. Verify which runs supplied saved results before treating script 50 as primary. |
| Undated | Keep current completeness filters provisional. | Step 07 screens upstream area and metabolism separately. | Compare ER coverage gains against changes in retained watersheds, stream sizes and slopes for both processes before relaxing thresholds. |
| 2026-12-23 | Target the Python audit at our modifications. Manually rewrite R with Codex chunk by chunk. | Trust Maavara’s published framework unless specific concerns arise. Build confidence in our own methodological choices. | Trace changes and verify each chunk. |
| 2026-12-23 | Negative predictions are invalid for final analysis. | Prediction validity and training eligibility are separate questions. | Whether to retain negative training responses remains open. |
| 2026-12-23 | Treat 10% upstream missingness as a provisional ceiling for each metric. | Current H2 inputs require strictly less than 10% each. | Test coverage and selection sensitivity before adoption. |
| 2026-12-23 | Select models independently of support for H1 or H2. | Avoid choosing models for their hypothesis outcomes. | Define comparison criteria before selection. |

## Research assets
Paths are relative to the repository root. Local processed data may be absent from a fresh checkout.

| Dataset/script/figure | Verified path | Purpose/status |
|---|---|---|
| B1.1 training data | `data/raw/dryad_data/appling_data_06202024.csv`, adjacent `README.md` and Maavara notebooks | All 490,358 rows before splitting. GPP and −ER in g O₂ m⁻² d⁻¹. Negative counts 50,461 (10.29%) and 43,010 (8.77%) respectively, no exact zeros. |
| Migration record | [no_uparea_migration.md](paperbot/no_uparea_migration.md) | Dependencies, baseline provenance gaps and checks. Its implementation status is historical. |
| Refits and assembly | `scripts/01a_refit_maavara_with_without_uparea.py`, `data/processed/17_maavara_refits/run_manifest.json`, `scripts/01b_assemble_metabolism.R` | Trace monthly COMID predictions from `without_uparea` into assembly. |
| Training diagnostics | [00a](../scripts/00a_inspect_training_data.R) and [figure](../figures/00a_training_distributions.png), [00b](../scripts/00b_inspect_negative_training_rates.R) | B1.2 results below. No eligibility rule adopted. |
| Eligibility comparison | `scripts/50_positive_only_maavara.py`, `data/processed/50_positive_only_no_uparea/training_counts.csv` | Of 490,358 rows per process, retained 447,348 ER and 439,897 GPP. |
| Spatial and routing checks | `scripts/04c_build_huc08_index.R`, `scripts/05_build_routing_network.R`, `scripts/06_routing_network_checks.rmd` | Audit COMID–HUC alignment and upstream connectivity. |
| Cumulative observations | `scripts/07_calculate_huc8_allometric_scaling.Rmd`, `data/processed/07_no_uparea_huc08_allometry_input.rds` | Check exclusions against `data/processed/07_no_uparea_screen_attrition.csv`. |
| Fit diagnostics | `scripts/08_huc8_fit_stability.R`, `scripts/261217_score_breakpoints.R` | Starting points for B4. |

### B1.2 — Negative training rates

- [Uncertainty](../figures/00b_uncertainty.png) — Reported bounds include zero for 39,935/50,461 negative GPP estimates (79.1%) and 17,414/43,010 negative sign-adjusted ER estimates (40.5%). Median absolute estimate divided by distance to the upper endpoint, computed per row, is 0.37 and 1.29 respectively. See B1.3 for interval provenance.
- [Sites](../figures/00b_sites.png) — Across 355 sites, median within-site negative fractions are 6.93% and 2.17%. Positive-only selection removes no GPP sites and two ER sites. Total variation in site weights is 4.46% and 5.57% respectively.
- [Predictors](../figures/00b_predictors.png) — Largest absolute cumulative distribution shifts are 2.20 percentage points for GPP discharge and 2.72 for ER water temperature. Marginal shifts cannot establish causes, joint effects or predictive bias.

### B1.3 — Candidate models and Gate 3 approval

Read `data/raw/dryad_data/random_forest_CONUS_GPP.ipynb` and `random_forest_CONUS_ER.ipynb` in the same directory (response definitions and reduced-model cells 18–20, zero-based). Counts below use the original CSV order and scikit-learn 1.4.2. Each cell gives **full eligible / training after the proposed split**. All positives remain eligible. Neither response has exact zeros.

| Candidate and rationale | GPP | Sign-adjusted ER |
|---|---:|---:|
| A — Retain all responses as the eligibility baseline | 490,358 / 343,250 | 490,358 / 343,250 |
| B — Keep positives to test the cost of enforcing positive targets | 439,897 / 307,888 | 447,348 / 313,012 |
| C — Retain uncertain negatives at zero to test partial retention, exclude other negatives | 479,832 / 335,823 | 464,762 / 325,218 |

**C is experimental.** [Appling et al., Preparation of model outputs](https://www.nature.com/articles/sdata2018292) report posterior medians and central 95% credible intervals. The Dryad README and notebook comments support this interpretation, though individual rows have not been traced back to the release. For ER use `−ER` and bounds `[−ER.upper, −ER.lower]`. The notebook negates both endpoints without swapping labels and its commented ER alternatives assign to GPP. Neither affects the active point estimates. For negative training targets only, recode to zero if lower ≤ 0 ≤ upper (27,935 GPP and 12,206 ER), otherwise exclude (7,427 and 18,032). Interval overlap does not establish a true zero. Recoding adds a point mass and changes the target.

**Audit and comparison design**

- 01a reproduces the final forest settings directly, skipping exploratory tuning and optional scenarios. A preserves eligibility only. All candidates omit `uparea` to reduce circularity, keeping `doy`, `temp.water`, `discharge`, `shortwave`, `TCC_mean` and `uparea_prop_shrubs` (GPP) or `uparea_prop_wet` (ER). Five features per split now means five of six. The GPP notebook fits a lowercase target from an earlier identical split despite assigning an uppercase variable. Bind targets to row IDs explicitly.
- Script 50 reuses 01a but filters before splitting. Its scores cannot be compared directly. Split original row IDs once (30% test, seed 24), then apply A/B/C separately to copies of each process’s training targets and matching rows. Reuse 01a’s random forest (500 trees, depth 30, five features, bootstrap fraction 0.4, seed 24, OOB enabled). Absolute sample sizes vary by design.
- Gate 4 uses both the original random split (147,108 held out) and five-fold site-held-out validation. Freeze row IDs and site folds before applying training rules. Score A/B/C on identical, unmodified observations per split, including negatives, with no clipping. Compare MAE, RMSE, bias and predictive R² alongside notebook Pearson r². OOB populations differ.

### B1.3a — Original seven-predictor replication baseline

Run `.venv-maavara/bin/python scripts/01aa_check_maavara_replication.py` from the root. All 24 COMID-matched comparisons reproduced the saved audit (175,111 complete reaches/month). Pooled refit minus download, with equal reach-month weight and percent difference relative to the downloaded sum of rates, not routed flux:

| Process | Pearson r | RMSE (g O₂ m⁻² d⁻¹) | Bias (same units) | Sum change | Residual r with log10 area |
|---|---:|---:|---:|---:|---:|
| GPP | 0.99858 | 0.1739 | +0.01186 | +0.384% | −0.018 |
| ER | 0.99897 | 0.1956 | +0.00278 | +0.057% | −0.022 |

- GPP changed by −1.11% at 100,000–<1 million km² and −5.06% at ≥1 million km² (298 reaches, r 0.9887). ER changes stayed within ±0.4% by area band.

### B1.3b — Resolved, branch closed

All 4,202,784 published predictions (175,116 reaches × 12 months × 2 processes) matched within 1.5 × 10⁻¹³. On the original complete pairs, GPP/ER RMSE fell to 4.67/6.23 × 10⁻¹⁵. Largest-river GPP bias fell from −14.05% in July and −11.67% in August to effectively zero. No residual replication discrepancy warrants an allometric sensitivity test. Existing six-feature outputs have not been regenerated or verified under the corrected build.

Run `bash scripts/01ab_replay_macos.sh` from the root on Apple Silicon with the pinned environment. It builds isolated copies of scikit-learn 1.4.2 and runs `scripts/01ab_replication_probe.py` without saving models or predictions. The replay uses batches of 50 trees with one continuous seed stream (500 trees total).

- Training: identical tree criterion source and Apple Clang 17, varying only floating-point contraction. With `-ffp-contract=on`, GPP reproduced the old refit on a panel including all 298 large reaches (RMSE 3.95 × 10⁻¹⁵ against the refit). With `off`, held-out r matched the notebooks (GPP 0.9098517793, ER 0.8823234999). Fusing multiplication and addition changes rounding during split selection. No change to training order, seeds or hyperparameters was needed despite mixed notebook execution counts.
- Prediction: February day 45 reproduced the downloads (GPP RMSE 3.91 × 10⁻¹⁵ versus 0.02123 for 01a’s day 46). Native forest handling of missing predictors recovered all five reaches per month skipped by 01a. All 100 displayed June/December predictions agree with the downloads at printed precision.
- Summer: 148 reaches draining 1–<1.5 million km² accounted for 97% of the largest class’s net July GPP deficit and 77% in August. Only three source sites cover ≥1 million km². Sparse support may amplify sensitivity, but the compiler comparison isolates the cause of the prediction difference.
- Gate 3 passed. Use the verified non-contracted criterion build for all candidates. For future Maavara scaling use day 45 for February and native missing-value routing. Check the seven-feature reference before regenerating six-feature products separately. Preserve prior runs for provenance.

### B1.4 — Gate 4 performance (review pending)

- [Script](../scripts/01ac_gate4.py) · [Performance and differences from A](../figures/01ac_gate4_performance.csv) · [Fold and area diagnostic](../figures/01ac_gate4.png). On Apple Silicon run `bash scripts/01ab_replay_macos.sh --build-only`, then set `PYTHONPATH` to the printed off directory for `.venv-maavara/bin/python -B scripts/01ac_gate4.py`. Plotting uses matplotlib 3.8.3. Use `--report-only` with the local held-out checkpoints in `data/processed/01ac_gate4/`.
- Original random split and GroupKFold (71 sites per fold) frozen before eligibility. Each of 490,358 observations scored once in site validation. Pooled metrics weight rows equally. Site-balanced metrics weight each row by inverse site count within the evaluation set. Upstream area is diagnostic only for the six-feature candidates. As in B1.3b, tree batches omit unused OOB scoring.
- Predictive R² in A/B/C order: random pooled GPP 0.825/0.808/0.818 and ER 0.776/0.645/0.684. Site-held-out pooled GPP −0.044/0.011/−0.002 and ER 0.155/0.127/0.145. Equal-site GPP −0.082/−0.002/−0.025 and ER 0.149/0.103/0.131.
- Equal-site GPP RMSE improved over A in 4/5 folds for B and 5/5 for C. All three underpredict at 10⁴–<10⁶ km² despite C’s near-zero overall bias. ER A had the lowest overall RMSE and MAE. B and C raised signed ER bias in every fold, though both reduced underprediction at 10⁵–<10⁶ km². Only 10 and 3 sites support the two largest bands. No candidate accepted yet.

### B1.4a — Spatial transferability

- [Script](../scripts/01ad_spatial_transfer.py) · [Performance and area-band bias](../figures/01ad_spatial_transfer.csv) · [Equal-site comparison](../figures/01ad_spatial_transfer.png). Use the B1.4 environment and checkpoints. Ten new fits restored only `uparea` to A. All 30 A/B/C test row arrays matched. Use `--report-only` with `data/processed/01ad_spatial_transfer/` to reuse the benchmark.
- Average paired held-out daily rates within site, year and calendar month (490,358 days, 20,578 site-months, 355 sites). Retain partial months (1–31 days, median 27). This evaluates averaging daily predictions, not applying a forest to monthly inputs.
- Equal-site predictive R², daily → monthly, in Seven/A/B/C order: GPP 0.050 → 0.039, −0.082 → −0.107, −0.002 → −0.007, −0.025 → −0.040. ER 0.123 → 0.163, 0.149 → 0.192, 0.103 → 0.144, 0.131 → 0.175. RMSE and MAE fell for all models. Removing area raised GPP RMSE 6.7% daily and 7.3% monthly (worse in 4/5 and 3/5 folds), but lowered ER RMSE 1.5% and 1.7% with mixed fold results.
- Averaging left most size patterns intact. At 10⁴–<10⁵ km² (55 sites), restoring area reduced monthly GPP bias from −2.07 to −0.27 g O₂ m⁻² d⁻¹. At 10⁵–<10⁶ km² (10 sites), it reversed the sign (−3.86 to +0.52 equal-site, −2.37 to +2.48 pooled). Only three sites represent ≥10⁶ km². ER effects vary across bands. The seven-feature benchmark also transfers weakly, so area removal explains only part of the GPP limitation.

### Figure 3 — CONUS HUC8 maps and distributions

Run `Rscript scripts/261222_figure_3.R` from the repository root. The script writes [PNG](../figures/figure_3_huc8_maps_densities.png) and [PDF](../figures/figure_3_huc8_maps_densities.pdf) versions of one composite. Earlier exports remain separate.

The three rows show breakpoint area (km²), below-breakpoint slope and above-breakpoint slope. Each row places ER and GPP maps on a shared scale beside overlaid densities with process-specific medians. Dashed lines mark slope 1.

- Read saved pooled-month HUC8 fits from `figures/figure_3_no_uparea_huc8_breakpoint_fits.csv`. Use one successful fit per HUC8 and process. No model fitting occurs.
- Match to `data/processed/04c_huc08_boundaries.gpkg` in EPSG 5070 with a Natural Earth outline. Verify identical map and density IDs separately for ER (1,857) and GPP (1,865). Gray indicates no successful fit.
- Follow `261202_no_uparea_huc8_three_row_maps.R` for map scales. Breakpoint colors span the observed range on a log10 scale. Slope colors saturate at the pooled 5th and 95th percentiles within each row.
- Follow `261206_conus_huc8_fit_densities.R` for densities, including log10 breakpoint area and bandwidth adjustment 1.05. The slope panels zoom after density estimation. All successful fits contribute to densities and medians. The monthly ecoregion fits in `261202_no_uparea_six_panel.R` describe a different population.

### H2 — Variation in allometric exponents across watershed scales

Run `Rscript scripts/261222_h2.R` from the project root after step 07 with the six-predictor no-uparea inputs. Outputs are one composite ([PNG](../figures/h2.png), [PDF](../figures/h2.pdf)) and [fit diagnostics](../figures/h2_fits.csv). Read IDs as text.

Pool months for one OLS slope of log10 cumulative daily flux against log10 cumulative drainage area per process and HUC. Regroup focal reaches by code prefix and refit from observations at each level. Preserve step 07 upstream paths across boundaries, positive values and under 10% missing area and metabolism each. Require 20 distinct drainage areas spanning at least one decade. Use step 04c WBD areas and USGS WBD MapServer layers 2 and 1 for full parent areas. Legacy 0415 lacks a current HUC4 area and is omitted only at HUC4.

| Process | HUC8 IQR (n) | HUC4 IQR (n) | HUC2 IQR (n) | HUC8 minus HUC2 IQR (95% interval) |
|---|---|---|---|---|
| GPP | 0.184 (1871) | 0.113 (196) | 0.083 (18) | 0.101 (0.067–0.140) |
| ER | 0.188 (1861) | 0.114 (196) | 0.089 (18) | 0.099 (0.073–0.150) |

Resample 18 HUC2 blocks with descendants in 2,000 paired draws. Both endpoint differences remain positive after omitting any one region. Panel C fits descriptive linear quantiles against log10 WBD area with equal weight per fit.

Median reach counts rise from 74 to 8,470 for GPP and 71 to 8,292 for ER. Median reach-clustered slope SE falls from 0.047 and 0.051 to about 0.006. Shared upstream reaches can still induce dependence. Restricting SE to 0.05 or less reduces HUC8 IQR to 0.154 and 0.134. The decline also persists with at least 100 reaches, equal reach weighting, or at least 85% retained reach-month coverage and 75% area representation. Area representation is summed available local catchment area divided by WBD area, an approximate ratio that can exceed one. The two percentage columns summarize median upstream coverage among included observations.

Median represented routing components increase from 1 to 3 to 44. Allowing separate intercepts by connected component yields endpoint IQRs of 0.185 to 0.081 for GPP and 0.188 to 0.084 for ER. The comparison measures spatial aggregation across sampled networks. It cannot isolate hydrologic integration or remove differences in estimation precision.

## Candidate transferable lessons
| Date | Proposed paper-agnostic rule | Evidence | Status |
|---|---|---|---|
| 2026-12-23 | Separate project progress and decisions from figure reproduction notes. | The previous record reproduced two figures but omitted drafting status and the review entry point. | Candidate, not adopted |
| 2026-12-23 | Resume scientific work immediately after verification or synchronization succeeds. | The state check led directly into B1.1. | Candidate, not adopted |
| 2026-12-23 | Match review depth to methodological ownership and researcher confidence. | B1 pairs targeted Python review with manual R reconstruction. | Candidate, not adopted |
| 2026-12-23 | Use flowcharts to avoid repeating workflows in tables and prose. | One arrow sequence captures the five B1 stages. | Candidate, not adopted |

Merge meaningful milestones and decisions into this file. Keep routine interactions, unpublished prose, sensitive interpretations and confidential material out of this public record.
