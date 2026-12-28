# PaperBot state
Core: v0.1 | Updated: 2026-12-28 | Repository/branch: river-corridors-sfa/metabolism_allometry/main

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
- [done] B1 — Gates 8 and 9 passed. Annual Model D and the 10% screen are approved.
- [done] B2 — Chat approved B2.4. Peter’s manual script review is tracked separately and remains unconfirmed.
- [done] B3 — Chat approved the annual step 07 allometry input.
- [current] B4 — B4.1 passed. [B4.2b sensitivity](#b42b--breakpoint-sensitivity-and-watershed-representation) awaits Chat review.
- [next] B5 — Regenerate figures from verified inputs and review repository hygiene.

Last work: Compared all feasible, interior and boundary fits with no segment span minimum and three alternative floors.

Next step: Chat review of B4.2b before B4.3. Peter’s B2 manual review remains unconfirmed.

Revise existing files in place and use Git history for superseded work. Retain only diagnostics that inform a decision.

## Current Approved Methods

B1 is complete. Update this section whenever an approved method changes, record the rationale under Decisions and preserve prior versions in Git. Historical figure recipes below describe earlier monthly workflows.

| Gate | Approved method | Status |
|---|---|---|
| 1. Training population | Use 490,358 daily estimates from 355 sites in original CSV order. Use GPP and sign-reversed ER in g O₂ m⁻² d⁻¹. | Passed |
| 2. Eligibility | Keep all original training responses including negatives. No positive-only selection or uncertainty recoding. | Conditional pass |
| 3. Model specification | Omit upstream area. Use day of year, water temperature, discharge, shortwave, canopy cover and upstream shrub fraction (GPP) or wetland fraction (ER). Use 500 trees, depth 30, five features per split, bootstrap fraction 0.4 and seed 24. Preserve the verified non-contracted build, February day 45 and native missing-predictor routing. | Passed |
| 4. Evaluation and selection | Retain the original 70/30 split and unchanged test targets. Prefer D, retain A for sensitivity and retire B and C. Random-split skill does not establish spatial transfer. | Conditional pass |
| 5. Continental prediction | Set D to the maximum of zero and the final ensemble mean. Preserve genuine missing predictions. No upper cap. | Conditional pass |
| 6. Annualization | Weight by days in a 365-day year. Keep seasonal zeros. Twelve zeros or any missing prediction yield an annual NA independently for each process. | Passed |
| 7. Routing | Count the focal reach and each connected upstream reach once. Follow direct retained MERIT links across HUC boundaries. Stop at domain gaps. Preserve physical areas and connectivity through missing nodes. Accumulate represented land, stream surface and flux only where annual D is valid. | B1 conditional, B2.3 passed |
| 8. Completeness | After routing, require ≤10% missingness independently for hydrography, terrestrial metabolism and aquatic metabolism per focal reach and process. No additional HUC-wide filter. Preserve 5% and 15% sensitivity results. | Passed |
| 9. Downstream analysis | Use annual cumulative flux (g O₂/day) versus represented catchment area (km²). Keep full MERIT upstream area for sensitivity. Use the [B1 reader](#b19--final-methodology-and-b1-closure) and its full graph option for spatial audits. | Passed |
| B2.1b. Spatial attribution | Keep the step 03 domain. In 04c assign each intact flowline to the detailed WBD HUC8 with the greatest summed intersection length in CONUS Albers (EPSG:5070). Break exact ties by lowest HUC8. Retain and flag ties, no majority, outside destinations and disjoint pairs. Keep COMID joins and cross-boundary routing. | Passed |
| B2.2. Physical dimensions | Retain MERIT local area (km²) with 66 verified Dryad supplements and all 116 disjoint pairs. Compute surface (m²) as Dryad length (km) × 1,000 × width (m). Treat width as a discharge-related proxy with uncertain accuracy, especially on large rivers. | Passed |
| B2.3. Network integrity | Use direct MERIT NextDownID edges within the selected domain. Measure truncated upstream drainage against MERIT uparea. A missing downstream edge alone does not disqualify a reach. Apply all three screens after routing. | Passed |
| B2.4. Spatial workflow | Run [02 through 06](#b24--spatial-workflow-consolidation) in order to publish the annual reader input. | Chat approved. Peter’s manual review unconfirmed. |
| B3. Analytical input | Step 07 verifies the approved balances and screens and exports eligible annual reach–process rows with stream order, HUC hierarchy and physical areas. | Passed |
| B4.1. Primary fit | Fit unweighted OLS with intercept to log10 cumulative flux versus log10 represented watershed area by process, one row per eligible reach. Require ≥20 distinct areas and ≥1 decade. Check influence and regional sensitivity. Avoid independent-row inference. | Passed |
| B4.2. Curvature | Single slopes remain primary. B4.2b uses no segment span minimum as the comparison baseline. The final support rule awaits review. | Proposed |

## Material AI contributions

Maintain this record for publication disclosure when AI assistance materially affects an analysis, figure or interpretation. Researchers retain responsibility for scientific decisions and review.

- **B1, December 2026.** OpenAI ChatGPT/Codex assisted with reviewing and writing Python and R, investigating replication differences, running model and network checks, producing diagnostics, comparing completeness criteria and drafting methods notes. The researcher approved the model, annual rules and threshold. Verification and limitations are recorded in B1.1–B1.9.
- **B2.1, December 2026.** Codex reviewed steps 02–04c, performed COMID and geometry checks, compared attribution rules, generated the paired diagnostic and drafted the recommendation for review. No production changes.
- **B2.1b, December 2026.** Codex implemented the approved length rule, rebuilt the spatial key and annual input, checked the graph and observations against the saved baseline and updated the diagnostic.
- **B2.2, December 2026.** Codex compared source attributes and geometry, routed flagged contributions, audited extreme surface estimates and drafted the assessment. No production changes.
- **B2.3, December 2026.** Codex checked raw MERIT pointers and exit paths, verified the saved step 05 pairs, independently summed upstream contributions and compared the historical and current screens.
- **B2.4, December 2026.** Codex simplified the production R sequence, removed legacy reports and the single-HUC prototype, and compared rebuilt products with the approved snapshot.
- **B3, December 2026.** Codex replaced the monthly step 07 notebook, checked local flux, matched support and eligibility, and verified the annual export against the reader and raw MERIT stream order.
- **B4.1, December 2026.** Codex reviewed historical fits, calculated annual OLS and influence diagnostics from step 07 and drafted recommendations for researcher review. No production fit or threshold changes.
- **B4.2, December 2026.** Codex adapted the Gate 8 knot search, compared regional prediction errors, tested initialization and support, and produced two diagnostic figures. The support proposal awaits researcher review.
- **B4.2b, December 2026.** Codex extended step 09, compared matched HUC8 fits and geographic coverage, independently checked knot selection and produced the table and figure.
- **Quantitative workflow, December 2026.** Codex reconciled the predicted COMIDs with the spatial selections and saved eligibility and fit records, checked flow conservation, and drew the composite Sankey in R.

## Decisions
| Date | Decision | Rationale/evidence | Unresolved uncertainty |
|---|---|---|---|
| 2026-12-25 | B4.1 passed Chat review. Retain reach-weighted descriptive OLS and the 20-area, one-decade floor. | Regional omission and influence checks support a simple summary. | Size distribution, curvature and upstream dependence constrain inference. |
| 2026-12-24 | B3 passed Chat review. Use the annual step 07 table for both processes. | All 319,780 eligible rows reproduce the reader. Local NA can coexist with valid cumulative support. | Fitting and uncertainty methods remain under review. |
| 2026-12-24 | Chat approved B2.4. Use the consolidated spatial workflow. | The rebuild reproduced every annual observation and direct connection. | Peter’s manual review has not been confirmed. |
| 2026-12-24 | B2.3 passed Chat review. Retain direct routing and the existing completeness screens. | All edges and upstream pairs verified. No bridging or additional exclusions. | Missing surface and flux beyond a domain cut remain unknown. |
| 2026-12-24 | B2.2 passed Chat review. Retain physical inputs and existing flags without caps or exclusions. | COMID checks and geometry measurements support the source dimensions. | Width uncertainty propagates to stream surface, aquatic coverage and flux. |
| 2026-12-24 | B2.1b passed Chat review. Use greatest flowline length for focal HUC8 membership after domain selection. | Replaces point placement for analysis while preserving entire reaches and upstream support. | Six destinations have partial coverage. Geometry flags remain for review. |
| 2026-12-24 | Gates 8 and 9 passed. Use annual D with three inclusive 10% reach-level ceilings and no additional HUC-wide completeness screen. | The intermediate limit recovers 4,888 ER observations over 5%. Relaxing to 15% adds 1,857 with larger coverage deficits. Selection used coverage and spatial representation independently of the hypotheses. | Clustered losses can still affect watershed fits. Retain the 5% and 15% comparisons. |
| 2026-12-24 | Gate 7 conditionally passed. Keep the retained graph and document spatial exceptions for B2. | Independent upstream counts agree. Carry physical and process-specific coverage through missing nodes. | Dryad area supplementation and HUC assignment remain provisional. |
| 2026-12-24 | Gate 6 passed. Use day-weighted D with all-zero years missing. | Keep seasonal zeros in the denominator. Twelve imposed zeros provide no positive rate support. | Retain the node and flag missing support downstream. This decision cannot establish true biological inactivity. |
| 2026-12-24 | Gate 5 conditionally passed with uncapped D preferred. | Complete predictions and no established physiological ceiling. A daily quantile cannot justify censoring rates for monthly conditions. | Weak spatial transfer, elevated southwestern tails and persistent ER zeros remain limitations. |
| 2026-12-24 | Prediction completeness passed. D remains preferred. Retain A versus D allometric comparisons as internal robustness checks where practical. | All 175,116 modeled reaches have 12 months for both processes. | Disclose material sensitivities in the manuscript and avoid unnecessary supplementary analyses. |
| 2026-12-24 | Gate 4 conditionally passed. Prefer D and retain A for sensitivity where computationally practical. Retire B and C. | D preserves the training population and imposes nonnegative rates with less pooled bias than C. | Weak spatial transferability remains a manuscript limitation. ER bias increases relative to A. |
| 2026-12-23 | Reject B (positive-only training). | In commit `83f231e`, B raised RMSE vs A from 1.945 to 2.038 for GPP and 2.615 to 3.293 for ER. Bias was positive in all six area bands for both processes. | Retain as historical evidence only. |
| 2026-12-23 | Test D = max(0, A prediction). | Enforce nonnegative output while retaining the full training population. | The constraint shifts predictions upward. An imposed zero does not establish biological inactivity. |
| 2026-12-23 | Use Maavara’s original random split for Gate 4. | Compare changes to the published framework on the same daily observations. | All 355 sites occur in both partitions. This does not establish spatial transferability. |
| 2026-12-23 (status) | Give GPP and ER equal priority. Deprioritize ecoregion analyses for the main manuscript. | Both hypotheses concern stream size and watershed scale. | Final panels and numbering remain open. |
| 2026-10-29 (migration record) | Use six predictors without `uparea` for both processes. | Reduces direct circularity with drainage-area scaling. Retain area for routing checks and allometry. | Other predictors may still encode stream size. |
| 2026-12-23 | Target the Python audit at our modifications. Manually rewrite R with Codex chunk by chunk. | Trust Maavara’s published framework unless specific concerns arise. Build confidence in our own methodological choices. | Trace changes and verify each chunk. |
| 2026-12-23 | Negative predictions are invalid for final analysis. | Prediction validity and training eligibility are separate questions. | D retains negative training responses. |
| 2026-12-23 | Select models independently of support for H1 or H2. | Avoid choosing models for their hypothesis outcomes. | Define comparison criteria before selection. |

## Research assets
Paths are relative to the repository root. Local processed data may be absent from a fresh checkout.

| Dataset/script/figure | Verified path | Purpose/status |
|---|---|---|
| B1.1 training data | `data/raw/dryad_data/appling_data_06202024.csv`, adjacent `README.md` and Maavara notebooks | All 490,358 rows before splitting. GPP and −ER in g O₂ m⁻² d⁻¹. Negative counts 50,461 (10.29%) and 43,010 (8.77%) respectively, no exact zeros. |
| Migration record | [no_uparea_migration.md](paperbot/no_uparea_migration.md) | Dependencies, baseline provenance gaps and checks. Its implementation status is historical. |
| Refits and assembly | `scripts/B1_metabolism_prediction_and_validation/01a_refit_maavara_with_without_uparea.py`, `data/processed/17_maavara_refits/run_manifest.json`, `scripts/01b_assemble_metabolism.R` | Historical only. The old assembly reads legacy refits. |
| Training diagnostics | [00a](../scripts/B1_metabolism_prediction_and_validation/00a_inspect_training_data.R) and [figure](../figures/B1_metabolism_prediction_and_validation/00a_training_distributions.png), [00b](../scripts/B1_metabolism_prediction_and_validation/00b_inspect_negative_training_rates.R) | B1.2 describes the original population retained for D. |
| Eligibility comparison | `scripts/50_positive_only_maavara.py`, `data/processed/50_positive_only_no_uparea/training_counts.csv` | Of 490,358 rows per process, retained 447,348 ER and 439,897 GPP. |
| B2 spatial inputs | `data/raw/merit_data/`, Dryad CONUS polygons and `scaling_dataset_Qmonth_06082024.csv` in `data/raw/dryad_data/` | Source geometry, pointers and dimensions. See [B2.4](#b24--spatial-workflow-consolidation) for cached inputs and run order. |
| Spatial key and maps | `data/processed/04c_no_uparea_comid_huc08_key.rds`, `04c_huc08_boundaries.gpkg`, `04c_no_uparea_huc08_summary.csv` in the same directory | One row per COMID in the key. Simplified boundaries for display. Step 03 coverage is a domain diagnostic only. |
| Directed network | `data/processed/merit_data/05_edges_downstream.rds` | Direct edges. Use the full annual reader for the node universe, including isolated reaches. |
| B3 annual observations | [read_b1_metabolism.R](../scripts/B1_metabolism_prediction_and_validation/read_b1_metabolism.R) → `data/processed/01an_b1_metabolism.rds` | Authoritative annual COMID × process input. See [B1.9](#b19--final-methodology-and-b1-closure) for units and fields. |
| B3 allometry input | [07_build_allometry_input.R](../scripts/07_build_allometry_input.R) → `data/processed/07_annual_allometry_input.rds` | Sole analytical input for B4 and subsequent annual figures. Both processes, one row per eligible COMID and process. |
| Quantitative retention | [Sankey figure](../figures/workflow_sankey.png) and [R script](../scripts/quantitative_workflow.R) | [Count provenance](#quantitative-workflow--retention-accounting) across B1–B4. The last segmented scenario is provisional. |
| Fit diagnostics | `scripts/08_huc8_fit_stability.R`, `scripts/261217_score_breakpoints.R` | Historical references for B4. Adapt to annual step 07 before use. |

### B1.2 — Negative training rates

- [Uncertainty](../figures/B1_metabolism_prediction_and_validation/00b_uncertainty.png) — Reported bounds include zero for 39,935/50,461 negative GPP estimates (79.1%) and 17,414/43,010 negative sign-adjusted ER estimates (40.5%). Median absolute estimate divided by distance to the upper endpoint, computed per row, is 0.37 and 1.29 respectively. See B1.3 for interval provenance.
- [Sites](../figures/B1_metabolism_prediction_and_validation/00b_sites.png) — Across 355 sites, median within-site negative fractions are 6.93% and 2.17%. Positive-only selection removes no GPP sites and two ER sites. Total variation in site weights is 4.46% and 5.57% respectively.
- [Predictors](../figures/B1_metabolism_prediction_and_validation/00b_predictors.png) — Largest absolute cumulative distribution shifts are 2.20 percentage points for GPP discharge and 2.72 for ER water temperature. Marginal shifts cannot establish causes, joint effects or predictive bias.

### B1.3 — Candidate models and Gate 3 approval

Read `data/raw/dryad_data/random_forest_CONUS_GPP.ipynb` and `random_forest_CONUS_ER.ipynb` in the same directory (response definitions and reduced-model cells 18–20, zero-based). Counts below use the original CSV order and scikit-learn 1.4.2. Each cell gives **full eligible / training after the original split**. All positives remain eligible. Neither response has exact zeros.

| Candidate and rationale | GPP | Sign-adjusted ER |
|---|---:|---:|
| A — Retain all responses as the eligibility baseline | 490,358 / 343,250 | 490,358 / 343,250 |
| B — Keep positives to test the cost of enforcing positive targets | 439,897 / 307,888 | 447,348 / 313,012 |
| C — Retain uncertain negatives at zero to test partial retention, exclude other negatives | 479,832 / 335,823 | 464,762 / 325,218 |

**C was experimental and is now retired.** [Appling et al., Preparation of model outputs](https://www.nature.com/articles/sdata2018292) report posterior medians and central 95% credible intervals. The Dryad README and notebook comments support this interpretation, though individual rows have not been traced back to the release. For ER use `−ER` and bounds `[−ER.upper, −ER.lower]`. The notebook negates both endpoints without swapping labels and its commented ER alternatives assign to GPP. Neither affects the active point estimates. For negative training targets only, recode to zero if lower ≤ 0 ≤ upper (27,935 GPP and 12,206 ER), otherwise exclude (7,427 and 18,032). Interval overlap does not establish a true zero. Recoding adds a point mass and changes the target.

**Audit and comparison design**

- 01a reproduces the final forest settings directly, skipping exploratory tuning and optional scenarios. A preserves eligibility only. All candidates omit `uparea` to reduce circularity, keeping `doy`, `temp.water`, `discharge`, `shortwave`, `TCC_mean` and `uparea_prop_shrubs` (GPP) or `uparea_prop_wet` (ER). Five features per split now means five of six. The GPP notebook fits a lowercase target from an earlier identical split despite assigning an uppercase variable. Bind targets to row IDs explicitly.
- Script 50 reuses 01a but filters before splitting. Its scores cannot be compared directly. Split original row IDs once (30% test, seed 24), then apply each training rule separately to copies of each process’s training targets and matching rows. Reuse 01a’s random forest (500 trees, depth 30, five features, bootstrap fraction 0.4, seed 24, OOB enabled). Absolute sample sizes vary by design.

### B1.3a — Original seven-predictor replication baseline

Run `.venv-maavara/bin/python scripts/B1_metabolism_prediction_and_validation/01aa_check_maavara_replication.py` from the root. All 24 COMID-matched comparisons reproduced the saved audit (175,111 complete reaches/month). Pooled refit minus download, with equal reach-month weight and percent difference relative to the downloaded sum of rates, not routed flux:

| Process | Pearson r | RMSE (g O₂ m⁻² d⁻¹) | Bias (same units) | Sum change | Residual r with log10 area |
|---|---:|---:|---:|---:|---:|
| GPP | 0.99858 | 0.1739 | +0.01186 | +0.384% | −0.018 |
| ER | 0.99897 | 0.1956 | +0.00278 | +0.057% | −0.022 |

- GPP changed by −1.11% at 100,000–<1 million km² and −5.06% at ≥1 million km² (298 reaches, r 0.9887). ER changes stayed within ±0.4% by area band.

### B1.3b — Resolved, branch closed

All 4,202,784 published predictions (175,116 reaches × 12 months × 2 processes) matched within 1.5 × 10⁻¹³. On the original complete pairs, GPP/ER RMSE fell to 4.67/6.23 × 10⁻¹⁵. Largest-river GPP bias fell from −14.05% in July and −11.67% in August to effectively zero. No residual replication discrepancy warrants an allometric sensitivity test. Legacy step 17 six-feature outputs predate this correction. Use B1.5 for current predictions.

Run `bash scripts/B1_metabolism_prediction_and_validation/01ab_replay_macos.sh` from the root on Apple Silicon with the pinned environment. It builds isolated copies of scikit-learn 1.4.2 and runs `scripts/B1_metabolism_prediction_and_validation/01ab_replication_probe.py` without saving models or predictions. The replay uses batches of 50 trees with one continuous seed stream (500 trees total).

- Training: identical tree criterion source and Apple Clang 17, varying only floating-point contraction. With `-ffp-contract=on`, GPP reproduced the old refit on a panel including all 298 large reaches (RMSE 3.95 × 10⁻¹⁵ against the refit). With `off`, held-out r matched the notebooks (GPP 0.9098517793, ER 0.8823234999). Fusing multiplication and addition changes rounding during split selection. No change to training order, seeds or hyperparameters was needed despite mixed notebook execution counts.
- Prediction: February day 45 reproduced the downloads (GPP RMSE 3.91 × 10⁻¹⁵ versus 0.02123 for 01a’s day 46). Native forest handling of missing predictors recovered all five reaches per month skipped by 01a. All 100 displayed June/December predictions agree with the downloads at printed precision.
- Summer: 148 reaches draining 1–<1.5 million km² accounted for 97% of the largest class’s net July GPP deficit and 77% in August. Only three source sites cover ≥1 million km². Sparse support may amplify sensitivity, but the compiler comparison isolates the cause of the prediction difference.
- Gate 3 passed. Use the verified non-contracted criterion build for all candidates. For future Maavara scaling use day 45 for February and native missing-value routing. Check the seven-feature reference before regenerating six-feature products separately. Preserve prior runs for provenance.

### B1.4 — Maavara-aligned Gate 4 (conditionally passed)

- [Script](../scripts/B1_metabolism_prediction_and_validation/01ac_gate4.py) · [Test metrics and area-band bias](../figures/B1_metabolism_prediction_and_validation/01ac_gate4_performance.csv) · [Comparison](../figures/B1_metabolism_prediction_and_validation/01ac_gate4.png). On Apple Silicon run `bash scripts/B1_metabolism_prediction_and_validation/01ab_replay_macos.sh --build-only`, then set `PYTHONPATH` to the printed off directory for `.venv-maavara/bin/python -B scripts/B1_metabolism_prediction_and_validation/01ac_gate4.py`. Plotting uses matplotlib 3.8.3.
- Preserve CSV order and split once (seed 24, 343,250 training rows). Score all four treatments on the same 147,108 unchanged test observations per process, including negatives. OG includes upstream area. A and C omit it. D uses A’s fitted forest without retraining. As in B1.3b, batches preserve 500 tree seeds and omit unused OOB scoring.
- The first eight rows summarize the full test set. Remaining rows use upstream-area bands in km². For D, percentages and mean increase across all predictions use the full row or band denominator. Other correction magnitudes use changed predictions only. Blank magnitudes indicate no changes or an inapplicable treatment.
- D changed 4,929 GPP predictions (3.35%) and 8,825 ER predictions (6.00%). Mean increases among changed predictions were 0.404 and 2.981 g O₂ m⁻² d⁻¹. ER changes peaked in frequency at 10⁴–<10⁵ km² (7.96%, mean increase 4.49 among changed rows, 55 sites). The highest GPP frequency (5.95%) occurred in the largest band (three sites).
- Pooled bias in A/D/C order was +0.029/+0.042/+0.122 for GPP and +0.010/+0.188/+0.434 for ER. D had smaller absolute bias than C across all bands and both processes, with a larger penalty relative to A for ER than GPP. This comparison concerns recorded estimates, including negative values.

#### Archived manuscript limitation — spatial transfer

Commit `6f7c734` preserves the previous 01ac and 01ad code, tables and figures. Five folds held out 71 sites each. OG pooled daily Pearson r² fell to 0.199 GPP and 0.182 ER. Pooled predictive R² in OG/A/B/C order was 0.058/−0.044/0.011/−0.002 for GPP and 0.111/0.155/0.127/0.145 for ER.

| Equal-site predictive R² | OG | A | B | C |
|---|---:|---:|---:|---:|
| GPP daily | 0.050 | −0.082 | −0.002 | −0.025 |
| GPP monthly | 0.039 | −0.107 | −0.007 | −0.040 |
| ER daily | 0.123 | 0.149 | 0.103 | 0.131 |
| ER monthly | 0.163 | 0.192 | 0.144 | 0.175 |

Paired monthly means (20,578 site-year-months) reduced absolute errors but left weak GPP transfer. Removing area raised equal-site GPP RMSE 6.7% daily and 7.3% monthly, and lowered ER RMSE 1.5% and 1.7%. Monthly GPP bias at 10⁴–<10⁵ km² was −0.27 for OG and −2.07 for A. At 10⁵–<10⁶ km² it was +0.52 and −3.86 (10 sites). Only three sites represented ≥10⁶ km².

### B1.5 — Gate 5 continental prediction plausibility (conditionally passed)

[Prediction script](../scripts/B1_metabolism_prediction_and_validation/01ad_gate5.py) · [Diagnostics](../scripts/B1_metabolism_prediction_and_validation/01ae_gate5.R) · [Summary](../figures/B1_metabolism_prediction_and_validation/01ae_gate5.csv) · [Spatial patterns](../figures/B1_metabolism_prediction_and_validation/01ae_gate5_map.png) · [Month and upstream area](../figures/B1_metabolism_prediction_and_validation/01ae_gate5_season.png)

Run 01ad with the B1.4 environment and off build, then `Rscript scripts/B1_metabolism_prediction_and_validation/01ae_gate5.R`. The run recompiled the cached criterion with contraction off and recovered both Gate 4 A test Pearson r² values to eight decimals. Same split, six features and forest batches as Gate 4, February day 45 and native routing as verified in B1.3b. Local `data/processed/01ad_gate5/{GPP,ER}.csv` files store COMID, month, missing_input, A and D. Existing files are reused. Move them aside before changing inputs or settings.

- Each process has 175,116 distinct reaches in each of 12 mean-flow months, 2,101,392 unique reach-months. Five reaches have incomplete predictors every month. Native routing yielded predictions for all five. Neither process has missing outputs in any month. D preserves missing values and equals max(0, A) throughout. A had no exact zeros. Rates are GPP and sign-reversed ER in g O₂ m⁻² d⁻¹. Comparisons weight reach-months equally.
- GPP changed in 8,720 cases (0.415%, 5,014 reaches). Mean increase was 0.286 among changes and 0.00119 overall. Frequency ranged from 0.119% in October to 1.16% in January. It rose from 0.148% at 10–<100 km² to 5.43% at ≥1 million km² (298 reaches, January 13.1%).
- ER changed in 151,548 cases (7.21%, 30,434 reaches), including all 12 months for 3,083 reaches. Mean increase was 1.839 among changes and 0.133 overall (+2.31% relative to A). Frequency ranged from 3.83% in September to 11.0% in February. It peaked at 10,000–<100,000 km² (8.86%, February 16.2%) and fell to 1.73% at ≥1 million km².
- Among 100 km grid cells with ≥100 reaches, the highest GPP frequency was 4.10% in western Colorado. ER reached 38.2% in northern Kansas (242 reaches, mean increase 1.33 across all reach-months). Elevated ER corrections also occur in the southern Appalachians and Southwest.
- D lifts the minima from −3.67 and −18.95 to zero. GPP/ER medians (2.50/3.75), 99th percentiles (27.07/26.70) and maxima (63.37/77.16) are unchanged. GPP exceeds 30 in 13,405 cases (0.64%). No optional upper cap was applied.

**Gate 5 interpretation.** GPP changes are small overall but size-dependent. ER corrections are locally substantial and persistent. Interpret D as constrained predictions. A zero cannot establish inactivity, and complete predictions cannot establish spatial skill. Retain A sensitivity for size and regional effects, especially ER. Review the upper tails separately from the floor. No annual rates, network sums or allometric fits were generated.

### B1.5a — Upper-tail plausibility (conditionally passed)

Run [01af](../scripts/B1_metabolism_prediction_and_validation/01af_gate5_upper_tail.R) after B1.5 for the [summary](../figures/B1_metabolism_prediction_and_validation/01af_gate5_upper_tail.csv) and [figure](../figures/B1_metabolism_prediction_and_validation/01af_gate5_upper_tail.png). The script uses saved D and published mean-flow OG, matched one-to-one on all 2,101,392 COMID-months per process. It prints paired crossings by month and area and regional extremes. No retraining or upper cap.

Use all 490,358 daily source estimates before splitting, with ER sign reversed. Their 99th percentiles are 23.075 GPP and 23.301 ER in g O₂ m⁻² d⁻¹. Monthly predictions describe rates under monthly conditions. The daily thresholds are descriptive benchmarks, not physiological limits. D and A coincide above zero, so the OG–D upper-tail contrast isolates omission of uparea under the verified replication.

- GPP exceedance increased from 0.184% to 2.048% (41,424 newly above, 2,246 no longer above). ER rose from 0.375% to 1.798% (31,146 newly above, 1,253 no longer above). The 99.9th percentile rose from 27.65 to 42.58 for GPP and 29.73 to 40.35 for ER. Daily equivalents were 49.40 and 38.95.
- The largest net count increases occurred at 100–<1,000 km² (+21,808 GPP and +14,094 ER). The largest frequency increases occurred at 1,000–<10,000 km² (+3.97 and +3.59 percentage points). At 100,000–<1 million km² frequencies fell by 3.74 and 1.66 points.
- Net increases peaked in June for GPP (+5.09 points) and July for ER (+3.33). Among 100 km cells with ≥100 reaches, the largest increases for both occurred near 115.34°W, 34.50°N in southeastern California (+28.1 and +26.4 points). Nearby Arizona cells also showed large increases.

**Recommendation:** Keep D uncapped pending targeted review of low-flow conditions and predictor support in southwestern hotspots. The shift extends beyond isolated maxima and merits investigation given weak spatial transfer. Neither the daily percentiles nor the lower OG extremes establish a defensible ceiling. Gate 5 passed conditionally without a cap.

### B1.6 — Annual aggregation and zero-rate sensitivity (passed)

Run [01ag](../scripts/B1_metabolism_prediction_and_validation/01ag_gate6.R) from the repository root using saved Gate 5 predictions and locations. [Summary](../figures/B1_metabolism_prediction_and_validation/01ag_gate6.csv) · [Area and persistence](../figures/B1_metabolism_prediction_and_validation/01ag_gate6_area.png) · [Spatial comparison](../figures/B1_metabolism_prediction_and_validation/01ag_gate6_map.png).

Local `data/processed/01ag_gate6_annual.rds` has 350,232 unique COMID–process rows with upstream area (km²), missing and zero month counts, positive days and annual mean daily rates (g O₂ m⁻² d⁻¹). Weight each month by non-leap calendar days. A includes negatives and D includes zeros, both divided by 365. D* (`D_star`) divides D's weighted sum by days in positive months only. All-zero years yield NA under D*. A genuinely missing month propagates to all three rates. No monthly predictions were missing. National and cell summaries weight reaches equally.

- A and D each cover 175,116 reaches per process. A has 49 negative GPP and 8,347 negative ER annual means. GPP averages 4.6933 under A, 4.6945 under D and 4.6997 under D*. Of 5,014 reaches with zero GPP in at least one month, 69 have six or more zero months and none have twelve.
- ER averages 5.7399 under A and 5.8724 under D. Of 30,434 reaches with at least one zero, 11,476 have six or more and 3,083 have twelve. D* retains 172,033 reaches. Their paired D mean is 5.9777 and D* is 6.1290 (+0.1513). The remaining 0.1052 difference from the full D mean comes from dropping all-zero reaches.
- GPP zero occurrence rises from 1.09% at 10–<100 km² to 33.9% at ≥1 million km², but mean D minus A reaches only 0.0149 in the largest band. ER zero occurrence and D minus A peak at 10,000–<100,000 km² (22.1%, +0.222). Paired D* minus D peaks one band higher for both processes (+0.0534 GPP and +0.244 ER).
- The central Plains stand out for ER. Among 100 km cells with at least 100 reaches, a northern Kansas cell (242 reaches) has the largest ER increases under both comparisons (+1.34 and +1.25). In that cell 55% have six or more zero months and 14% have twelve. Maps include sparsely sampled cells, where individual reaches can dominate.

**Final rule:** Use `D_final` in `data/processed/01ah_annual_final.rds`. This preserves every 01ag column and row. Keep zeros in the 365-day mean when any month is positive. Set the annual rate to NA for twelve zero months or any missing prediction, independently by process. A remains a sensitivity reference and D* is diagnostic only. All 175,116 GPP rates and 172,033 ER rates remain available. The original D column retains the all-zero years.

### B1.7 — Network completeness (conditionally passed)

Run [01ah](../scripts/B1_metabolism_prediction_and_validation/01ah_gate7.R) from the root. [Summary by network, area and HUC2](../figures/B1_metabolism_prediction_and_validation/01ah_gate7.csv) · [HUC8 maps](../figures/B1_metabolism_prediction_and_validation/01ah_gate7_huc8.png) · [Area bands](../figures/B1_metabolism_prediction_and_validation/01ah_gate7_size.png). Local reach and watershed results are `data/processed/01ah_network_coverage.rds` and `data/processed/01ah_huc8_coverage.rds`.

**Scope and verification.** The existing step 03 domain already reflects spatial matching, 75% HUC coverage and minimum 10-flowline filters. It contains 163,956 of 175,116 modeled reaches across 1,894 HUC8s. Keep all 162,677 step 05 edges, including 2,737 crossing HUC8s. The graph is acyclic. Upstream counts include the focal reach and continue across boundaries. Total and missing ER counts matched the saved 29,292,992 step 05 pairs for every focal reach. DBF upstream IDs differed from integers by at most 3 × 10⁻⁸ and were rounded after checking precision. No edges were added to bridge gaps.

**Two denominators.** Steps 06–07 estimate missing drainage as the positive shortfall of summed retained local catchment area relative to MERIT uparea. We also retain signed residuals and identify routing breaks independently from absent upstream IDs. For each process, missing metabolism support is the share of retained catchment area belonging to reaches without a final rate. Width and length are positive and available throughout this network. Catchment area measures spatial support, not missing flux or stream surface area. Do not add these percentages. Group by focal flowline HUC and weight reaches equally. Overlapping upstream basins make these averages distinct from unique land-area fractions.

**Audit flags for review.** Filtered polygon and flowline HUCs disagree for 742 IDs. Another 66 flowlines lack a filtered catchment. The legacy sum drops their areas, affecting 943 upstream sets and leaving 50 with zero denominator. The reported comparison uses Dryad unitarea only for these 66, with agreement within 10⁻⁷ km² on overlaps. This supplies an area attribute without restoring a polygon. Legacy mean hydrographic shortfall is 0.272% versus 0.231% with supplementation. ER missing shares can differ locally by 29.6 percentage points. Both calculations are saved. The topology has 132 missing incoming links and 663 nonzero downstream pointers leaving the graph. Effects beyond exits are unknown.

- Hydrographic gaps reach 1,881 focal reaches in 112 HUC8s. Median missing drainage among these reaches is 7.77%. Elsewhere signed residuals are within 4 × 10⁻⁸ percentage points of zero.
- GPP has no missing rates on retained reaches. Of 3,083 all-zero ER reaches, 77 lie outside this network. The other 3,006 affect themselves and 19,460 additional downstream reaches with valid local ER. Of 22,466 affected reaches (13.70%), 1,382 lack ER throughout their retained upstream set. Mean missing ER area is 1.746% over all focal reaches and 12.74% among affected reaches. Both hydrographic and ER gaps occur at 1,391 reaches.
- Of 1,018 affected HUC8s, 173 have only inherited ER gaps. Mean missing ER area peaks regionally in Upper Mississippi (3.71%) and Missouri (3.64%). HUC8 07020008 has the highest reach mean (28.14%).
- ER gap incidence rises from 1.76% at 10–<100 km² to all 295 reaches at ≥1 million km². In that largest band mean missing ER area is 3.70% of retained area and mean hydrographic shortfall is 3.49% of full area. Hydrographic shortfall peaks one band lower (7.87%). No new coverage screen, flux accumulation or allometric fit was applied.

### B1.8 — Completeness sensitivity (passed)

Run [01ak routing](../scripts/B1_metabolism_prediction_and_validation/01ak_gate8_route.R), [01al sensitivity](../scripts/B1_metabolism_prediction_and_validation/01al_gate8_sensitivity.R) and [01am figures](../scripts/B1_metabolism_prediction_and_validation/01am_gate8_figures.R) in order. [Summary](../figures/B1_metabolism_prediction_and_validation/01al_gate8.csv) · [HUC8 exclusions](../figures/B1_metabolism_prediction_and_validation/01am_gate8_huc8.png) · [Area bands](../figures/B1_metabolism_prediction_and_validation/01am_gate8_size.png) · [Preliminary fits](../figures/B1_metabolism_prediction_and_validation/01am_gate8_fits.png). Local caches in `data/processed` are `01ak_gate8_routed.rds` and `01al_gate8_sensitivity.rds` (including HUC8, HUC2 and size counts).

**Support and screening.** For each process independently, route local catchment area (km²), stream surface proxy (length in km × 1,000 × MERIT width in m), their equivalents with valid annual D, and valid D times surface area (g O₂/day). A missing rate contributes zero represented areas and flux and retains both physical areas and connectivity. Route before screening, including each focal reach. A missing local rate can therefore coexist with a usable cumulative value. No extrapolation to missing areas.

- Hydrographic missingness is the positive shortfall of routed physical catchment area relative to MERIT uparea. Terrestrial and aquatic missingness are one minus the represented fraction of routed physical catchment and stream area respectively. These are separate tests with potentially overlapping failures. Aquatic coverage beyond the retained graph is unknown. All three must independently be ≤5%, ≤10% or ≤15% at the focal reach. These are alternative screens, never HUC-wide cutoffs.
- Retain Gate 7 Dryad unitarea for the 66 unmatched flowlines. Their areas affect 943 upstream sets before screening. Retain focal flowline HUCs, including the 742 polygon disagreements. B2 should compare representative-point, majority-length and catchment membership without clipping the graph. For example, about 7.1 of 17.1 km of COMID 74049775 lie outside 11030015 using aggregated HUC12 boundaries. Treat geographic results as provisional.
- Verified conservation of all five totals at retained outlets and agreement with Gate 7 drainage and terrestrial missingness. Independent sums from the step 05 lookup matched at 53 focal reaches per process, including area exceptions, missing ER and the largest upstream set.

**Coverage tradeoffs** (5%, 10%, 15% in order). All 1,894 HUC8s and 18 HUC2s retain observations. HUC8 eligibility counts use ≥20 distinct represented areas spanning ≥1 decade, separately from continental fits.

- GPP retains 162,726 / 163,131 / 163,381 reaches and 1,871 eligible HUC8s throughout. Only hydrography limits coverage. ER retains 151,761 / 156,649 / 158,506 reaches and 1,851 / 1,861 / 1,865 eligible HUC8s. Aquatic missingness alone excludes 2,489 / 1,273 / 908 otherwise eligible ER reaches.
- Missouri (HUC2 10) has the lowest ER retention at 85.7 / 91.0 / 93.5%. At 100,000–<1 million km² GPP retention is 70.6 / 83.3 / 89.6% and ER is 57.9 / 83.3 / 89.6%. All 295 larger reaches pass throughout. Area bands use fixed MERIT uparea.
- Relaxing 5% to 10% adds 4,888 ER reaches averaging 4.88% terrestrial and 5.34% aquatic missingness. Moving to 15% adds 1,857 averaging 8.31% and 8.99%. Consider the tradeoff between geographic and size representation and incomplete support independently of exponent direction.

**Descriptive continental fits.** Equal weight per retained reach. Regress log10 cumulative daily flux on log10 represented catchment area, then repeat on full MERIT uparea with identical rows and flux. Fit one straight line and one continuous hinge, profiling observed knots over the middle 80% of log area and refining near the best knot. The independent median-start segmented fit agreed within 0.21 km² for all 12 breaks. Shared upstream reaches preclude treating rows as independent replicates.

- Primary GPP exponents are 1.409 / 1.406 / 1.404 and breaks are 61.30 / 61.49 / 61.54 km². ER exponents are 1.436 / 1.415 / 1.411 and breaks are 62.43 / 63.75 / 63.92 km². Switching to full area reduces overall slopes by at most 0.0061 and shifts breaks by at most 1.34 km². See the summary for both segment slopes. These estimates are preliminary. Threshold selection followed the coverage comparison. Hypothesis evaluation remains open.

### B1.9 — Final methodology and B1 closure

**Authoritative input.** From the repository root, source [read_b1_metabolism.R](../scripts/B1_metabolism_prediction_and_validation/read_b1_metabolism.R) and call `read_b1_metabolism()`. The authoritative metabolism source for step 07 is `data/processed/01an_b1_metabolism.rds`. The default reader returns 319,780 eligible annual observations (163,131 GPP and 156,649 ER), with 1,898 HUC8s represented for each after B2.1b. The historical 1,871 and 1,861 HUC8s in the Gate 8 fit diagnostic reflect separate sample size and range requirements. They do not filter this input.

For spatial work use `read_b1_metabolism(all_nodes = TRUE)`. It returns 327,912 rows keyed by COMID and process, including 163,956 distinct nodes, 162,677 retained edges and 2,691 cross-HUC8 edges under length assignment (2,737 under point assignment). Use one row per COMID for topology. A missing downstream_COMID denotes an exit from the retained graph, potentially a truncated path. HUC codes are text. The eligible flag applies to the focal observation only. Never remove nodes before routing.

See [Current Approved Methods](#current-approved-methods) for the nine decisions. The primary columns are `represented_area_km2` and `cumulative_flux_g_o2_d`. The matching aquatic support is `represented_surface_m2`. Local rates are `annual_rate_g_o2_m2_d`.

**Build and checks.** Run `Rscript scripts/B1_metabolism_prediction_and_validation/01an_finalize_b1.R` with saved 01ad monthly A/D, 01ah annual and network data, 01ak routed totals and the 01al report. Rebuild upstream products in order 01ad → 01ag → 01ah → 01ak → 01al when sources change. The finalizer checks monthly clipping and annual weights for every COMID, local dimensions against Dryad, spatial keys against 04c, all five balances at every node, the three percentages and Gate 8 retention. The file stores input checksums in `source_md5`. These identify the verified snapshot. The original model build and training provenance are documented in B1.3b–B1.5.

**Retired paths.** Standalone step 17 refits, positive-only script 50 and monthly 01b → 03 → 07 products are historical. Keep 01a helpers imported by 01ad. The retained 03 spatial layers, 04c spatial key and 05 edges remain dependencies. Steps 03 and 04c no longer read or publish legacy monthly fields. Use Git history for the corresponding monthly builds. Preserve existing monthly readers and outputs for reproduction, including step 12 and 261222_h2. Migrate their month-specific counts, labels and strict two-metric screens before producing annual manuscript results. The Figure 3 and H2 sections below document historical analyses.

**Limitations and B2 handoff.** Preserve A, full-area and 5%/15% comparisons for robustness, with D* diagnostic only. Report material sensitivity, weak spatial transfer, elevated southwestern tails, persistent ER zeros, geographic selection and upstream dependence. Continental robustness cannot establish within-HUC robustness. Start B2 by joining the 03 catchment and flowline records to the full input by COMID. Audit the 742 conflicting HUC assignments, 66 Dryad supplements flagged by `supplemented` and 943 affected upstream sets. Reconcile MERIT–WBD crossings using unsimplified boundaries and compare point, majority-length and catchment assignments, starting with COMID 74049775. Check missing links and exits against source MERIT. Preserve the original graph and distinguish assignment changes from routing changes.

### B2.1 — Spatial matching and watershed attribution

**Historical point-assignment audit, superseded by B2.1b.** COMID identifies a reach. Its HUC8 groups the focal observation geographically, while the upstream graph determines contributing area and flux. No reclassification, new exclusion, routing edit or fit was made.

**Trace.** Step 02 retains MERIT v07 catchments by an interior point and whole flowlines by intersection with the CONUS mask. Step 03 compares same-COMID Dryad and MERIT catchment centroids (1 km limit), restricts flowlines to retained catchment IDs and applies the inherited 75% HUC coverage and ten-flowline criteria. Coverage uses projected catchment points and clipped unions. Final membership uses separate geographic-coordinate point-on-surface joins for lines and polygons. Step 04a is a single-HUC prototype. Step 04b assigns ecoregions from mean catchment point coordinates. Step 04c takes HUC8 from the flowline and joins local area by COMID. Its 500 m simplified layer is for display. B1 joins D by COMID and process independently of historical monthly coverage fields.

**Identity and geometry.** All 163,956 retained flowlines have unique matches to the step 02 catchments, Dryad catchments, scaling rows and 04c key. HUC8s agree with the B1 input for both processes. Local area and length agree with the scaling table within 0.00000005 km² and km respectively. The 164,073 filtered polygons include 183 without a retained flowline. All 66 flowlines missing a filtered polygon have a step 02 polygon whose point lies outside the retained HUC set. Sixty-five fall in HUCs below 75% coverage. The remaining point falls in 18070204 (77.07% coverage). Dryad area supplementation remains flagged.

**Attribution check.** Used the cached step 03 nhdplusTools WBD08 layer (wbd08_20201006, 2,120 polygons, cache cedeb290077af782). Recreated geographic representative points and measured intersections in EPSG 5070. All saved flowline labels and all 742 disputed polygon labels reproduced. For the 742, compared portions of each line and its catchment by HUC after geometry repair on audit copies. Every disputed polygon spans multiple HUCs. Dryad and MERIT centroid separations for these IDs were at most 152 m.

- Of 163,890 pairs, 742 (0.45%) differ across 711 HUC8s. Of these, 276 lines lie wholly in the assigned HUC and 466 cross boundaries. The assigned HUC contains a majority of line length in 682 cases. Of the other 60, 57 have a majority elsewhere and three have no majority. In 51 cases a different HUC contains a strict majority of both length and polygon area. These are review candidates, not proven ID errors.
- Across all flowlines, 3,442 cross HUC8s. Selecting the largest share of length instead of a point would change 115 assignments (0.070%), including 55 outside the 742. Nine lines have no strict majority. Eight proposed destinations are outside the retained set. Holding the graph and approved observations fixed, 111 GPP and 108 ER labels would change. Within the original 1,894 HUCs the existing 20-area, one-decade fit eligibility diagnostic changes by one HUC per process (1,871 to 1,872 GPP and 1,861 to 1,862 ER). No new eligibility rule was applied.
- **Separate geometry flag.** Of 163,956 lines, 116 miss their same-COMID step 02 polygon (median separation 61 m, five over 1 km, maximum 3.05 km at 77025887). Dryad polygons confirm all 116 gaps and match MERIT centroids. Only 74037104 also belongs to the 742. Check source geometry before interpreting these as mismatches. No IDs were removed.

[Paired diagnostic](../figures/B2_1_watershed_attribution.png). South Fork Ninnescah 74049775 belongs to 11030015 by both points, 58.5% of length and 77.1% of area. Its 7.10 km in 11030014 illustrates a crossing with a defensible assignment. Conversely 77013975 has just 4.3% of length and 10.9% of area in its formerly assigned 18020161. Both majorities favor 18020111.

**Original recommendation, superseded.** Keep single-HUC grouping for focal reaches and preserve the complete lines. Geographic point placement can select a minor portion of a reach. Review the 51 concordant alternatives and the separate disjoint cases before adopting any replacement. A change in grouping alone leaves continental observations intact. Individual watershed estimates may be sensitive. No new method is approved here.

### B2.1b — Automated spatial attribution

**Rebuild.** Step 03 saves the detailed national WBD layer before screening. This run used the same cached wbd08_20201006 polygons for `03_wbd_huc8.rds` without rerunning selection. Run 04c → 01ah with `--data-only` → 01ak → 01an. The 04c key and B1 reader supply current labels. The 03 point fields and archived Gate 7–8 summaries and figures retain historical grouping. Simplified polygons are for display only.

**Checks.** All 163,956 assignments matched the independent B2.1 length calculation. Summed lengths matched whole lines within one part per million. Of 3,442 multi-HUC lines, 115 changed HUC8 (0.070% of all reaches). Membership changed in 188 HUC8s, with net changes from −3 to +2 reaches. All 1,894 original HUC8s remain. Eight reaches add six partially represented HUC8s without 04b ecoregions. Four of those reaches qualify per process. Across all eligible observations 111 GPP and 108 ER labels changed. The original Gate 8 size and range check now gives 1,872 GPP and 1,862 ER watersheds, up one each. No fits were rerun.

**Connectivity.** Compared with the saved B1 file, every existing column except HUC8 and HUC2 was identical, including COMIDs, downstream IDs, rates, routed totals and eligibility. All 162,677 edges remain. The change in cross-HUC counts reflects relabeling alone. The key retained local areas and headwater status.

**Flags and limits.** In the 04c key, `ambiguous` marks nine winners with ≤50% of length, including zero exact ties. `outside_retained` identifies partial destinations. Avoid interpreting these as fully sampled watersheds. The 734 disagreements with available catchment point labels are distinct from the 116 `disjoint` same-COMID pairs checked against step 02 (five gaps over 1 km). Length attribution does not resolve these gaps or the 66 supplemented areas. No flags trigger exclusion. The [paired diagnostic](../figures/B2_1_watershed_attribution.png) shows 74049775 staying in 11030015 and 77013975 moving to 18020111. Passed Chat review.

### B2.2 — Physical area and stream dimensions

**Verified inputs.** Steps 01ah → 01ak → 01an retain 163,956 unique COMIDs. Local land uses MERIT v07 catchment `unitarea` (km²) with Dryad Qmonth values for 66 filtered polygon gaps. Upstream reference area uses MERIT river `uparea` (km²). Dryad `scaling_dataset_Qmonth_06082024.csv` supplies `lengthkm` (km) and `merit_width` (m). Surface (m²) = length × 1,000 × width. Multiplying by annual rate gives g O₂/day. All dimensions were finite and positive. No local land exceeded upstream area. Matching raw MERIT and Dryad catchment records by COMID confirmed local area and length within 5 × 10⁻⁸ km² and km. Both Dryad scaling tables agreed exactly on widths. Width closely follows 7.2 × √merit_qmean (median absolute difference 0.00011 m). Treat it as a discharge-related proxy with no independent field validation here.

**Geometry.** The 66 supplements match raw MERIT and are separate from the 116 disjoint pairs. Raw geometry reproduced every disjoint flag. For the 356 distinct flagged, surface-exceedance or upper-tail reaches, raw EPSG:5070 polygon areas and spherical line lengths agreed with tabulated dimensions within 0.001%. The gaps originate in source geometry. No attribute swaps were detected.

**Contributions.** Percent of represented network totals, counting each valid local contribution once. Routed the same contributions through the full graph, verified outlet balances and counted eligible downstream observations where the indicated group contributes >10% of flux, excluding focal members of that group. These shares measure exposure, not estimated error.

| Group | Reaches | Land % GPP / ER | Surface % GPP / ER | Flux % GPP / ER | Downstream >10% flux GPP / ER |
|---|---:|---:|---:|---:|---:|
| Supplemented | 66 | 0.0432 / 0.0441 | 0.0401 / 0.0405 | 0.0350 / 0.0491 | 29 / 25 |
| Disjoint | 116 | 0.0040 / 0.0041 | 0.0040 / 0.0040 | 0.0103 / 0.0057 | 9 / 10 |
| Either flag | 182 | 0.0472 / 0.0481 | 0.0441 / 0.0446 | 0.0453 / 0.0548 | 38 / 35 |
| Largest 0.1% of surfaces | 164 | 0.200 / 0.204 | 9.25 / 9.36 | 4.11 / 12.55 | 0 / 41 |

The combined flags exceed 10% of represented land at 52 GPP and 51 ER eligible downstream reaches outside the group. Peak downstream contributions reach 98.2% of land and 84.9% GPP or 70.1% ER flux. All 182 have valid GPP and 181 have valid ER.

**Extremes and recommendation for Chat.** Local land spans 0.00568–769 km², length 0.061–168.06 km and width 0.126–998.66 m. Median surface is 0.0318 km² and p99.9 is 5.90 km². COMID 74072169 combines 168.06 km and 998.66 m for 167.83 km², consistent with the source dimensions. None of the largest 164 carry either flag. Width assumptions matter particularly for ER. Sixteen surface proxies exceed incremental land area (maximum 3.80×, six disjoint). A rectangular water estimate need not fit the local polygon. Together these 16 contribute at most 0.13% of flux at any eligible focal reach. Keep the verified supplements, flags and dimensions. Retain automatic ID and positive-finite checks, flag surface above local land for QA only and avoid caps or exclusions. B2.2 passed Chat review with existing inputs unchanged.

### B2.3 — Network routing integrity

**Connections.** All 162,677 step 05 edges on 163,956 reaches match raw MERIT v07 `NextDownID` and reciprocal `up1`–`up4` pointers. Both process tables reproduce the edges. No cycles, self-links, duplicates, branching downstream or unintended connections were found. The 1,279 connected components end at 616 MERIT terminals and 663 exits to omitted reaches. Of 472 isolated nodes, 468 pass for GPP and 464 for ER. Four have an upstream cut. An absent downstream link alone does not reduce a focal reach’s upstream coverage.

**Accumulation.** For each contributing COMID, ordered its saved step 05 destinations by upstream count and checked the full sequence against raw downstream pointers through the last retained node. All 29,292,992 pairs matched, including exactly one self-pair per reach. Direct sums over those pairs reproduced physical land and surface, represented land and surface, and flux for each process (maximum error scaled by max(1, absolute total) below 2 × 10⁻¹⁵). All three missingness metrics and every eligibility decision agreed. The check includes 2,691 cross-HUC8 edges. Of 3,006 missing local ER rates, 1,624 receive positive upstream ER flux and 1,617 of those forward it. GPP has no local gaps.

**Truncation.** Raw MERIT identifies 132 omitted incoming links at 101 receiving reaches. Propagated cuts coincide with all 1,881 hydrographic deficits above rounding noise (10⁻⁶ percentage points). Of these, 825 exceed 10% hydrographic loss. The full screen retains 1,056 GPP and 1,052 ER observations among the affected reaches. Following omitted paths from the 663 exits revealed 259 that re-enter at 25 retained reaches. All 25 fail hydrographic coverage (13.86–99.999% missing). Including these receivers, 1,294 reaches inherit the interruption and 799 pass per process as the missing share declines. No contributions jump omitted links. Hydrography measures missing drainage relative to MERIT. Terrestrial and aquatic coverage assess only the routed domain, so unknown surface and flux outside it remain unquantified.

**Passed following Chat review.** Keep direct links and the approved screen. No routing correction or new exclusion is warranted. The former step 06 notebook is historical. Its filtered polygon sum skips the 66 supplements and reproduces `legacy_hydro`, affecting 943 upstream sets and placing 98 additional reaches above the hydrographic ceiling. Use the corrected 01ah → 01ak → 01an fields for current analyses.

### B2.4 — Spatial workflow consolidation

Chat approved the workflow. Peter’s independent manual review is unconfirmed.

From the repository root run each script with `Rscript` in this order. The numbering preserves references to the original steps.

1. [02](../scripts/02_crop_merit_to_conus.R) selects whole MERIT features using the Natural Earth mask.
2. [03](../scripts/03_filter_HUC8s.R) reproduces the 1 km centroid comparison and original 75% coverage and ten-flowline domain. Geographic point labels are retained for selection and audit. These screens are never reapplied to the new HUC assignments.
3. [04b](../scripts/04b_assign_ecoregions.R) checks the original domain’s Level I ecoregions. The six partial destinations remain unclassified.
4. [04c](../scripts/04c_build_huc08_index.R) assigns the greatest length in detailed WBD polygons, checks same-ID geometry and writes the key, map layer and geographic summary.
5. [05](../scripts/05_build_routing_network.R) verifies direct pointers against raw MERIT and writes the graph edges. Only legacy pair-based work requires `--lookup`.
6. [06](../scripts/06_routing_network_checks.R) runs B1 01ah in data-only mode, 01ak and 01an. This uses the saved 01ag annual estimates, 01ad monthly files for verification and 01al Gate 8 CSV for the retention check. It leaves historical reports intact. No refitting.

**Snapshot dependencies.** Preserve `03_wbd_huc8.rds`, `03_no_uparea_huc_spatial_coverage.rds` and `04b_huc08_l1_ecoregion_lookup.csv` in `data/processed/`. Missing files trigger source retrieval or calculation. Use 03 `--rebuild-coverage` for changed spatial inputs and 04b `--refresh` for a changed domain. Fresh external data may differ from the approved snapshot. The retired 04a prototype, old notebooks and HTML outputs remain in Git history.

**Reproduction check.** Ran all six scripts in a separate build directory using the reviewed WBD, coverage and ecoregion snapshots. Steps 02 and 03 reproduced the four geometry files byte for byte and all attribute columns exactly. All retained key and summary columns and the simplified map layer matched. Removed four monthly key counts and two monthly summary counts. The 162,677 edges and routed totals were byte-identical. All columns of the 327,912 annual rows matched, including 163,131 eligible GPP and 156,649 eligible ER observations. Published the reduced key, summary and annual file with refreshed provenance. All nine source checksums verified. External refreshes, optional coverage recomputation and the historical pair export were outside this run.

**B3 handoff.** Use `read_b1_metabolism(all_nodes = TRUE)` for network checks and `read_b1_metabolism()` for eligible observations. Never sum already cumulative observations across nested watersheds. The old `06_upstream_drainage_missing.rds` is superseded.

### B3 — Cumulative metabolism and analytical inputs

**Build.** After step 06 run `Rscript scripts/07_build_allometry_input.R` from the repository root. For B4 and annual figures use `readRDS("data/processed/07_annual_allometry_input.rds")`. Use the full B1 reader for network audits. The old step 07 notebook and HTML are in Git history. The monthly `07_no_uparea_*` artifacts and scripts that consume them are historical only.

**Checks.** On all 327,912 reach–process rows, local flux (g O₂/day) equals annual rate (g O₂/m²/day) times local surface (m²). For each process, each saved cumulative total matched the sum of immediate upstream totals plus the focal contribution. The same valid-rate indicator controls contributions to flux, catchment area and stream surface. Missing rates retain NA local flux and contribute zero to all three balances. Physical totals remain intact. Step 07 independently reconstructed the hydrographic deficit against MERIT upstream area and the terrestrial and aquatic deficits against routed land and surface. Applying ≤10% to each reproduced every eligibility flag. No rerouting, sensitivity runs or fits.

**Verified export.** All original columns matched the default annual reader exactly after saving and reloading. The 319,780 observations comprise 163,131 GPP and 156,649 ER, each spanning 1,898 HUC8s. Keep the 564 eligible ER rows with missing focal flux because upstream support meets the approved criteria. Stream order matched raw MERIT by COMID. HUC2, HUC4, HUC6 and HUC8 are text. The primary x and y are `represented_area_km2` and `cumulative_flux_g_o2_d`. Retain `represented_surface_m2`, local and routed physical areas, and `merit_uparea_km2` for figures and sensitivity. B3 passed Chat review.

### B4.1 — Allometric fitting methodology

**Passed following Chat review.** For each process separately use one equally weighted annual observation per eligible focal COMID. Fit `lm(log10(cumulative_flux_g_o2_d) ~ log10(represented_area_km2))` with an intercept. Refit from individual rows within each HUC grouping. The exponent is the slope of mean log flux against log represented land area across sampled reaches. This directional model treats area as given and minimizes squared log residuals. It describes a single power law only where the log relationship is approximately straight. With curvature, report an overall slope specific to the observed size distribution. Shared support and modeled inputs limit causal interpretation. Do not normalize the response by surface area or substitute full MERIT area in the primary fit.

**Script review.** [08](../scripts/08_huc8_fit_stability.R) uses centered OLS and section deletion. Its monthly screens, R² cutoff and slope classes are historical. [H2](../scripts/261222_h2.R) pools months with reach-clustered errors, which cannot address shared upstream contributions. Both use physical drainage area. [12](../scripts/12_er_gpp_area_segmented_hex.R) starts a continuous segmented fit at the median. The [HUC8 map script](../scripts/261202_no_uparea_huc8_breakpoint_maps.R) optimizes one knot over the central 80% with different minimum counts. [Gate 8](../scripts/B1_metabolism_prediction_and_validation/01al_gate8_sensitivity.R) profiles a hinge on represented area. A forced hinge can approximate smooth curvature and the best in-sample knot alone does not establish a transition. Defer breakpoint selection and side-specific support to separate review.

**Annual diagnostics.** Used only `07_annual_allometry_input.rds`. All log inputs were finite. The continental OLS estimates reproduce the approved 10% Gate 8 results. For the weighting comparisons, assign each row inverse group size within process, grouping by HUC8 or by floor(log10 represented km²). These are different target populations. Equal decades heavily upweight rare large rivers.

| Diagnostic | GPP | ER |
|---|---:|---:|
| Reach-weighted CONUS slope | 1.4057 | 1.4150 |
| Equal total weight per HUC8 | 1.4067 | 1.4155 |
| Equal total weight per occupied area decade | 1.2430 | 1.2440 |
| Range omitting one HUC2 at a time | 1.400–1.412 | 1.406–1.422 |
| HUC8s meeting both minima out of 1,898 | 1,872 | 1,862 |
| Median eligible HUC8 sample size / log10 span | 74 / 2.25 | 71 / 2.23 |
| HUC8s losing eligibility after some single deletion | 4 | 12 |
| HUC8s with maximum absolute single-deletion slope change >0.10 | 33 | 56 |

**Minimum support.** Retain ≥20 distinct represented areas and ≥1 decade of total span as a minimum for descriptive single slopes. The count rule excludes 25 GPP and 32 ER HUC8s. The span rule excludes one and four additional groups. Among passing groups, the central 80% spans less than one decade in 14 GPP and 37 ER HUC8s. Report count, distinct areas, span and largest absolute slope DFBETA (unstandardized) per fit. Deletion influence was evaluated on all baseline fits even if a deletion lost eligibility. The 0.10 summary is descriptive. Avoid automatic trimming, R² selection and slope-based exclusions.

**Manuscript implications.** About 81–82% of rows have represented area below 1,000 km². Within the lowest occupied decade slopes are 2.57 GPP and 2.51 ER, versus 1.33 and 1.36 in the next. The continental slopes exceed one under all tested weightings, but a universal exponent across sizes is unsupported. No single reach shifts a continental slope by 0.00004. For HUC8s with 20–39 versus ≥100 rows, median maximum deletion shifts are 0.048 versus 0.012 GPP and 0.055 versus 0.013 ER. Slope IQRs decline from 0.183 to 0.075 GPP and 0.174 to 0.086 ER across HUC8 to HUC2. Larger groups also span more sizes and have thousands more rows. Narrower dispersion alone cannot distinguish ecological convergence from greater precision and different size composition. Compare similar size support and sample counts before making that attribution.

**Dependence.** For 98.8% of GPP and 95.3% of ER observations the immediate downstream reach also appears in the same process table. For those pairs the median upstream share of downstream represented area is about 41%. Conventional independent-row standard errors, p-values and row bootstraps would ignore this overlap. Use regional deletion as a simple stability check, keeping descendants together for scale comparisons. With only 18 HUC2s and cross-boundary routing, these ranges are not confidence intervals. Treat HUC slopes as descriptive and reserve formal uncertainty for a separate dependence review.

### B4.2 — Breakpoint robustness

Run [09_breakpoint_robustness.R](../scripts/09_breakpoint_robustness.R) on annual step 07. See [shape comparison](../figures/B4_2_shape.png) and [HUC8 support](../figures/B4_2_support.png).

**Proposed diagnostic.** Keep B4.1 OLS primary. For both scales minimize residual sum of squares over every supported observed log10 area knot k in the central 10th–90th percentile range. Add max(0, x − k) to the straight line. The upper slope is the sum of the two slope coefficients. Keep the overall 20-area and one-decade floor. Require ≥10 distinct areas on each side (x ≤ k and x > k), splitting the existing minimum evenly. Require each observed span to cover ≥0.25 decade (1.78-fold) to limit narrow clusters while allowing unequal ranges. Treat this as a pragmatic descriptive minimum. Flag first or last feasible optima as unresolved. No selection by slope, direction, R² or fit improvement.

| Annual diagnostic | GPP | ER |
|---|---:|---:|
| Overall slope | 1.406 | 1.415 |
| Lower / upper slope | 3.186 / 1.251 | 3.020 / 1.264 |
| Knot in km² | 61.49 | 63.75 |
| Omit one HUC2, knot range in km² | 60.67–62.05 | 62.92–65.39 |
| Mean held-out log10 RMSE, line / hinge / smooth | 0.413 / 0.362 / 0.356 | 0.476 / 0.437 / 0.432 |
| HUC8s with feasible / interior optima out of 1,898 | 1,871 / 1,221 | 1,858 / 1,151 |
| Interior with 15 / 20 distinct areas per side | 1,126 / 973 | 1,043 / 874 |
| Interior with 10 areas and half a decade per side | 533 | 565 |

**Shape.** Refit all three models after omitting each HUC2. Average the 18 held-out regional RMSEs equally. A natural cubic spline (5 df, training-data knots) beat the hinge and the hinge beat OLS in every region for both processes. The smooth advantage is small but consistent. Cross-boundary contributions persist, so these comparisons are descriptive. A stable continental bend is defensible. An abrupt ecological transition is unproven. A half-decade span per side forces both continental knots onto the lower search limit because the observed minimum is about 24.5 km². Increasing counts alone left both knots unchanged.

**Local reliability.** Local uphill searches starting at 10%, 50% and 90% of candidate ranks came within 0.06 km² of each continental optimum. All three recovered the exact global grid knot in only 481 GPP and 395 ER interior HUC8 fits. Use the full profile to avoid local optima. Under the proposed floor, 920 HUC8s had interior knots for both processes. With 15 areas per side, 1,087 GPP and 1,003 ER retained the same interior knot as baseline. Support counts describe estimable summaries, not confirmed transitions. Avoid interpreting a continental threshold as universal or mapping boundary fits as resolved. Stop for Chat review before B4.3.

### B4.2b — Breakpoint sensitivity and watershed representation

Run `Rscript scripts/09_breakpoint_robustness.R --ranges-only` for the [table](../figures/B4_2b_sensitivity.csv) and [distribution figure](../figures/B4_2b_boundary.png). The local `data/processed/09_huc8_breakpoint_sensitivity.rds` records every feasible process × HUC8 × rule with separate distinct counts, spans and position flags. The earlier quarter-decade proposal remains a sensitivity case.

**Baseline.** Require 20 distinct areas spanning one decade overall and 10 distinct areas on either side (≤ knot and > knot). Search observed knots within the 10th–90th percentiles. No segment span minimum. Flag either endpoint and single-candidate solutions. All selected knots across the four rules agreed with exhaustive direct least-squares refits. The 0.25 results reproduce B4.2.

**Representation.** In GPP / ER order, 1,872 / 1,862 feasible fits include 1,566 / 1,492 interior and 306 / 370 boundary solutions. Of the latter, 284 / 342 hit the lower limit, 20 / 26 the upper, and two each had one candidate. Lower-limit median knots were 39 / 37 km² versus 195 / 156 for upper-limit fits. Boundary groups have fewer reaches (median 48 / 49 versus 80 / 78) and smaller maximum represented areas (median 2,719 / 2,771 versus 5,037 / 4,831 km²). Typical within-HUC median areas are more similar. Boundary fractions range from 9.4% in HUC2 09 for both to 25% in 01 for GPP and 32.4% in 08 for ER. All rules retain all 18 regions.

**Distribution shifts.** Including boundaries moves median knots from 57.86 / 55.99 to 54.85 / 51.36 km². Median lower slopes rise from 3.41 / 3.37 to 3.57 / 3.65 and their IQRs widen from 2.05 / 2.32 to 2.48 / 2.97. Upper medians shift only from 1.272 / 1.280 to 1.285 / 1.295. Both processes retain steeper typical scaling at smaller sizes. Boundary inclusion matters most for estimates of variability and extreme local slopes.

**Matched refits.** At 0.10, 0.25 and 0.50 decades respectively, 1 / 2, 1 / 4 and 11 / 20 watersheds lose feasibility. On the shared IDs, 66 / 115, 642 / 732 and 1,445 / 1,439 knots change. Restricting baseline fits to each shared set shifts median knots by <0.04 km² and lower slopes by <0.003. Refitting at 0.50 moves medians to 87 / 88 km² and lower slopes to 2.51 / 2.41. Constraints drive these shifts.

**Recommendation for Chat.** Retain all baseline fits and flag boundary and narrow segments separately. For interpretation of individual slopes favor a 0.10-decade minimum as a pragmatic safeguard, with the unrestricted results preserved. Fixed outer fences (three baseline IQRs beyond either quartile by process and segment) identify 36 / 35 extreme lower slopes, including 22 / 24 boundary cases. At 0.10 only 7 / 4 remain. The most extreme upper slopes (−59.65 / −28.15 in 08070100) span under 0.0003 decades. The 0.10 rule removes that case and reduces maximum absolute upper slopes to 3.23 / 4.26. It cannot guarantee precision. Use medians and IQRs, show interior-only sensitivity and distinguish unresolved locations on maps. No classification by slope, evidence of an abrupt threshold or automatic boundary exclusion. Stop for Chat before B4.3.

### Quantitative workflow — retention accounting

From the repository root, run `Rscript scripts/quantitative_workflow.R` after steps 07 and 09. It regenerates [one composite figure](../figures/workflow_sankey.png) from saved files without training, routing, coverage unions or regression. Set `limit` to a saved segment-span rule to change the pending scenario. The script draws proportional ribbons in R with thin leaders for subpixel losses. Each row uses its initial count as the percentage denominator. Displayed percentages are rounded. Parallel processes share COMIDs and must not be added as unique reaches.

- **A · Study domain.** All 24 published Dryad mean-flow files have the same 175,116 COMIDs as annual 01ah. The cohort starts with predictions, excluding training site-days from the accounting. Intersect first with step 02 CONUS flowline IDs (172,810), then catchments (172,254). Reconstruct step 03 for the omitted pairs only using the original centroid comparison in EPSG:5070, geographic flowline points and saved WBD and coverage layers. The filtered key supplies retained point labels. Keep noncandidate MERIT features in the domain calculation but outside the prediction denominator. After 343 centroid failures, 7,909 coverage failures and 46 small-HUC losses, the exact 163,956 IDs match 04c and the full B1 reader. Length attribution and geometry flags preserve the graph.
- **B · Annual support.** Compare 01ah final rates with 01an and check eligible IDs against 07. Of 3,083 all-zero ER years, 77 are outside the domain. Of 3,006 within it, 564 qualify on represented upstream support and 2,442 fail a completeness screen. All GPP local rates are available. Count each failure once in hydrographic → terrestrial → aquatic order (GPP 825 / 0 / 0, ER 825 / 5,209 / 1,273). All three limits apply independently and inclusively. Changing reporting order can redistribute overlapping losses without changing eligibility.
- **C · HUC8s.** Of 1,900 length-assigned HUC8s, 1,898 have eligible step 07 observations in each process. Fewer than 20 distinct represented areas removes 25 GPP and 32 ER HUC8s. The one-decade rule removes another 1 and 4. All 1,872 and 1,862 approved single-slope groups have feasible unconstrained-span step 09 fits. The pending 0.10-decade rule loses 1 and 2 respectively. Keep all 337 and 413 flagged boundary fits in those scenario totals. HUC8 fitting losses never alter the reach network.

**Accounting limits.** No unexplained numerical residuals. Step 03 did not save intermediate COMID rejection lists, so early losses are reconstructed against the approved snapshot. Assignment, supplementation and missing-rate flags may overlap and are not additional exclusions. Breakpoint reliability beyond the recorded boundary indicator remains a scientific interpretation issue. B4.2b has not been approved by this figure.

### Historical Figure 3 — CONUS HUC8 maps and distributions

Run `Rscript scripts/261222_figure_3.R` from the repository root. The script writes [PNG](../figures/figure_3_huc8_maps_densities.png) and [PDF](../figures/figure_3_huc8_maps_densities.pdf) versions of one composite. Earlier exports remain separate.

The three rows show breakpoint area (km²), below-breakpoint slope and above-breakpoint slope. Each row places ER and GPP maps on a shared scale beside overlaid densities with process-specific medians. Dashed lines mark slope 1.

- Read saved pooled-month HUC8 fits from `figures/figure_3_no_uparea_huc8_breakpoint_fits.csv`. Use one successful fit per HUC8 and process. No model fitting occurs.
- Match to `data/processed/04c_huc08_boundaries.gpkg` in EPSG 5070 with a Natural Earth outline. Verify identical map and density IDs separately for ER (1,857) and GPP (1,865). Gray indicates no successful fit.
- Follow `261202_no_uparea_huc8_three_row_maps.R` for map scales. Breakpoint colors span the observed range on a log10 scale. Slope colors saturate at the pooled 5th and 95th percentiles within each row.
- Follow `261206_conus_huc8_fit_densities.R` for densities, including log10 breakpoint area and bandwidth adjustment 1.05. The slope panels zoom after density estimation. All successful fits contribute to densities and medians. The monthly ecoregion fits in `261202_no_uparea_six_panel.R` describe a different population.

### Historical H2 — Variation in allometric exponents across watershed scales

Run `Rscript scripts/261222_h2.R` from the project root after the archived monthly step 07 with the six-predictor no-uparea inputs. Outputs are one composite ([PNG](../figures/h2.png), [PDF](../figures/h2.pdf)) and [fit diagnostics](../figures/h2_fits.csv). Read IDs as text.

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
| 2026-12-24 | When a sensitivity treatment changes coverage, separate within-unit changes from changes in sample composition. | Excluding zero months raised paired ER by 0.1513 and dropping all-zero reaches added 0.1052 to the apparent difference. | Candidate, not adopted |
| 2026-12-23 | Separate project progress and decisions from figure reproduction notes. | The previous record reproduced two figures but omitted drafting status and the review entry point. | Candidate, not adopted |
| 2026-12-23 | Resume scientific work immediately after verification or synchronization succeeds. | The state check led directly into B1.1. | Candidate, not adopted |
| 2026-12-23 | Match review depth to methodological ownership and researcher confidence. | B1 pairs targeted Python review with manual R reconstruction. | Candidate, not adopted |
| 2026-12-23 | Use flowcharts to avoid repeating workflows in tables and prose. | One arrow sequence captures the five B1 stages. | Candidate, not adopted |
| 2026-12-23 | Preserve superseded investigations in Git history and prune obsolete scripts from the active workflow. | Commit `6f7c734` retains Gate 4 spatial diagnostics. | Candidate, not adopted |

Merge meaningful milestones and decisions into this file. Keep routine interactions, unpublished prose, sensitive interpretations and confidential material out of this public record.
