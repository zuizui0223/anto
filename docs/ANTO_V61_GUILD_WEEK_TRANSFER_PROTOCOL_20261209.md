# ANTO v61 — Can recorded bumblebee/non-bumblebee encounters rescue whole-week seed-proxy prediction?

**2026-12-09: retrospective after v59 seasonal prediction failure.** The original single 2016 Gallagher & Campbell Mertensia experiment (Frontiers 2021, doi:10.3389/fevo.2021.641693) and raw ecological outcomes are not new. This test is **not** a prospective independent species study, randomized insect intervention, or evidence of mechanism. The v61 hypotheses, source cohort, model family, positive/negative criteria and permutation reference are frozen BEFORE any v61 guild→seed prediction is computed. v59's negative whole-week result must not be recast as successful, even if a secondary v61 condition improves.

## Source and source-only gate

Original author Excel from Dryad 10.7280/D16D7Z v4, SHA256 152e09ab8bd0f49c2c5052e284fbaeb3f7362fd0f82998ed1a27001bd0e7250d, independently verified against Zenodo 4731053 MD5 db86f8286007b6176bf957334eba9ca4. Same **115 source plant IDs / 105 identical complete eligible plants**, **four phenology weeks**, 20 nominal week×array clusters. Author v59 original result `results/anto_v59_mertensia_season_water_transfer_20261126.json` fixed Git blob SHA1 d33e19aa719f354ce09e9f6a575474e91e088564, including whole-week baseline MSE and visiting model MSE (both to be re-verified at <= 1e-10). The source-only Phase A (v60) is frozen as `results/anto_v60_phasea_original_guild_source_20261209.json` Git blob SHA1 **ff9a9f870db905c7a3bdc29c39e16a2576fb4feb**.

Phase A original-author observation: 105/105 source rows with original nonnegative integer counts `sBombVis`, `sNonBombVis` and `sVis`; 29/105 had **no recorded visits**, 76/105 had >=1; `sBombVis+sNonBombVis=sVis` holds in **104/105**, one discrepancy remains source-authenticated. Original source count totals: Bombus 223, non-Bombus 111; author study earlier established season×water pollinator composition variation, not a new ANTO finding. Source metadata defines `sNonBombVis` as summed non-Bombus visits, `mVisRate` as mean plant visitor rate; original `sBombVis` field name and publication's Bombus categorization are consistent but the bounded DOCX scan did not retrieve a separate direct definition snippet. Do not infer that raw counts are equal to hourly visitation rates; do not force the single inconsistent total to add or delete that row.

## Fixed operational group representation

For each of the **same 105 complete plants**, join only by original `(week,array,treat,plantID)` key, verified unique, with no source raw ID or numerical seed rows exported. For each source plant define `any_recorded_visit = 1[sBombVis+sNonBombVis>0]`; `nonbomb_share_masked = sNonBombVis/(sBombVis+sNonBombVis)` when >0 and **0 for otherwise**, *but a separate any-recorded-visit indicator appears in BOTH compared models*. Therefore the value for zero-visit plants is merely an encoded inactive term and MUST NOT be interpreted as a biological 0% share. Preserve and count all 29 no-visit plants; no missing composition samples selectively deleted, no outcome-dependent imputation. Also define source `log1p(sNonBombVis)` as a secondary non-Bombus encounter-count feature, not an independent rate or species-specific pollen effectiveness.

Before fit require original exact 105 source keys, 20 groups, no duplicate ID, all original group counts valid and nonnegative integers, **104/105** source additivity and **exactly one discrepancy**, 29 no-visit plants, 76 with guild share defined. Explicitly do not use sVis to overwrite either group count. The base source mean plant visit `log1p(mVisRate)` remains as in v59.

## Frozen models and comparisons

Response log1p(original mseed) with **unknown precise units**, unchanged. Baseline covariates same as v59: original water-code A/C/D dummies except whole-water-code holdouts, original flower log count and corolla width/length, a **numeric linear week predictor** standardised using training only (not unseen categorical week dummies); optional independently recorded source mean volumetric water content mVWC for predefined sensitivity. All slopes ridge alpha=5; intercept unpenalized, seed proxy squared-error MSE, no clipping.

- **R0** = exact original v59 baseline model without mean plant visitation (must reproduce original source v59 B loss).
- **R1** = R0 + original mean plant visit-rate (must reproduce original source v59 V loss).
- **R2** = R1 + *any_recorded_visit* flag. This ensures that absence of a source count is comparable in BOTH guild model and its immediate baseline.
- **R3 PRIMARY** = R2 + `nonbomb_share_masked` (one coefficient). R2→R3 tests *source coded guild composition incremental information beyond mean visits and source no-visit status*. R0→R3 tests whether guild augmentation **actually rescues** the original negative whole-week total predictor, not merely its own weaker baseline.
- **R4 SECONDARY** = R2 + `log1p(sNonBombVis)` (original summed encounters, not normalized percent); descriptive alternative measurement sensitivity only, never postselect over R3.

If training SD of a feature is zero on a given fold, fail rather than selecting subsets or tuning. Exact original v59 R0/R1 4 week-fold MSE and group counts must replay with max abs error <= 1e-10 before registering R2–R4.

For linear-week model run all 4 intact whole-week folds PRIMARY; also original 20 nominal week×array folds, conservative **15 first-three-week arrays plus all week4 plants grouped** (16 folds), and three whole-water-code folds (omit water dummies there). All 105 source plants predicted exactly once *within each policy*. Repeat whole-week and whole-water-code with original mVWC included as a SECONDARY fixed context: same 105 plants, without source water names inferred from codes. Report each original fold and source week/guild breakdown, original 4-week equal and plant weighted MSE of R0–R4, gain signs and counts; retain all 4 negative or mixed folds. Raw group records not exported.

## Frozen placebo and decisive negative rule

Exactly 200 fixed RNG seed **20261209** label shuffles of `nonbomb_share_masked` **only among original positive-visit plants within each original (week,source water-code) stratum**; all zero-visit plants remain at inactive share=0 and encounter_flag=0. Preserve each original seed outcome, original mVisRate, water, corolla, visit presence, and all whole-week holdout memberships; refit R3 only. This is an observational plant identity placebo, NOT a causal randomized p value.

A **full seasonal rescue** is admitted ONLY when:
1. R2−R3 equal-week AND plant-weighted MSE are strictly positive;
2. R0−R3 equal-week AND plant-weighted MSE are strictly positive (real improvement over original flower baseline);
3. R3 beats R2 in >=3 of 4 withheld original weeks;
4. observed equal-week R2−R3 improvement exceeds the 97.5 percentile of the 200 source plant identity shuffles.

If **any** gate fails, label `GUILD_COMPOSITION_DOES_NOT_RESCUE_WHOLE_WEEK_TRANSFER`; report any partial or countervailing conditions as secondary, but do not generalize an early-week effect as a universal seasonal mechanism.

## Scientific scope

The original paper's author finding of water×week variation in bumble/non-bumble visitor representation is prior ecological knowledge. Source-group presence, plant visit exposure and original seed proxy are observational, and pollinators were not experimentally randomized. Differential visitation composition is not measured pollen receipt, compatible pollen, cross-paternity, seed parent genetics or causal adaptation. These four weeks arise from ONE original experiment. Rescue/non-rescue of a predictive model is an identifiability result, not a formal test that visitor-guild efficacy changed. Retain v59's negative original result and the earlier v58 nominal-array positive result. No pooling of MSE changes with Sinapis/Ulex/Phlox/Mota; their outcomes and source grain differ.

Commit read-only original-author double SHA/MD5 code, exact parent result, full signed 105-plant/4-week outcomes, guild correction decomposition, 200 placebos, strict adversarial tests and Draft PR stacked on v60 source PR #70, main unchanged.