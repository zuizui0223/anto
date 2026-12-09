# ANTO v61 — Source-observed pollinator guild composition does NOT rescue entire-week prediction in Mertensia

**9 December 2026. Explicitly retrospective after ANTO v59 failure, one original biological study, NOT a fourth independently sampled experiment or causal mechanism test.** The v61 model, source cohort and categorical rescue gate were committed BEFORE the v61 guild→seed prediction run. Original Gallagher & Campbell (2021) DOI 10.3389/fevo.2021.641693, original Dryad DOI 10.7280/D16D7Z (source version 4), official original Zenodo record 4731053. Full Excel author bytes independently authenticated by Dryad SHA256 **152e09ab8bd0f49c2c5052e284fbaeb3f7362fd0f82998ed1a27001bd0e7250d** and Zenodo MD5 **db86f8286007b6176bf957334eba9ca4**.

## Why we tested and why an intuitive mechanism hypothesis was not adopted uncritically

Original authors already reported phenology × water changes in Bombus versus other floral visitor composition; this is an existing empirical ecological finding. In the same historical Mertensia cohort, ANTO v59 showed a much harder **whole-week** heldout failure with total observed visitation despite positive water-code-heldout/within-season comparisons. v60 Phase A therefore authenticated the **same original 105 previously eligible plants** and separate source fields:
- `sBombVis` summed recorded Bombus encounters 223 (across 105 eligible plants)
- `sNonBombVis` other floral encounters 111
- `sVis` originally reported summed encounters 335 versus group sum 334; identity matched **104/105 plants, one unaltered discrepancy**.
- **29/105 plants had zero registered encounters**; **76/105** have a defined visitor-group fraction.
- By original week, original summed Bombus/non-Bombus: **week1 116/95; week2 57/8; week3 26/4; week4 24/4**. Other fraction of the sum of two recorded groups is ~45.0%, 12.3%, 13.3%, 14.3% respectively. This is a **visit-count-weighted descriptive fraction**, not the mean across individuals/arrays originally analyzed by the authors.

These are descriptive original observations; they do not establish effective pollen delivery or an independent source cohort.

## Full-fidelity v59 source parity and unchanged original experimental grain

The same original 105 plant records, all 20 original nominal week×array clusters and source 4 phenology weeks, original coded seed output log1p(mseed), flower count/corolla dimensions, original water codes and source mVisRate are unchanged. All **eight** v59 pre-existing contexts (nominal20, conservative16, entire four weeks and entire three water codes, each with/without measured soil VWC) exactly reproduced their parent B and total-visitor V fold scores (**maximum source MSE difference 0**).

Prespecified model hierarchy, ridge alpha5, training-only normalization:
- R0 = original v59 flower/water/linear-week baseline.
- R1 = original R0 + mean source individual-plant normalized total visit rate (exact v59).
- R2 = R1 + source **has-any-recorded-encounter** indicator.
- R3 PRIMARY = R2 + **non-Bombus share conditional on any encounter**; inactive=0 for the 29 no-encounter rows, with the indicator shared by R2 and R3, **NOT** meaning zero biological share.
- R4 SECONDARY = R2 + log1p(original summed non-Bombus encounter count), a distinct source measurement intensity representation, not per-hour exposure or pollinator biological effect.

No source row, including the one guild arithmetic discrepancy, was deleted, imputed, relabeled or selected using seed response. Source mVisRate normalized exposure is retained independently from source raw visit counts.

## Primary result — four whole original phenology weeks each entirely withheld

| Exact original source model | MSE, equally weighted over four fully withheld weeks | MSE, weighted across same 105 original plants |
| --- | ---: | ---: |
| **R0, flower morphology/water/linear week alone** | **0.190023019** | **0.185193958** |
| R1, add total mean plant visit rate | 0.282946987 | 0.282788069 |
| R2, also distinguish visit/no visit | 0.243789244 | 0.242281223 |
| **R3, also add non-Bombus encounter share** | **0.249510815** | **0.248591764** |
| R4, count-based non-Bombus intensity secondary | 0.257228735 | 0.257325615 |

- R2 improves on R1 by **+0.039157743** MSE in week-equal weighting, suggesting **the extensive margin (whether a flower receives any observed insect encounter) matters for prediction** in the original study. This is predictive separation, not biological assurance.
- R3 versus its prespecified R2 base **WORSENS** week-equal MSE by **−0.005721571** (plant-weighted **−0.006310540**). Despite three positive weeks, the original week1 strongly negative correction dominates. R3 remains **0.059487796 worse than R0** under week-equal MSE.
- The independently fixed R4 source non-Bombus-count alternative also worsens overall weekly prediction relative to R2. It does not rescue the original source whole-week result.
- With measured mean VWC included, R3 week-equal MSE 0.250378775 vs R2 0.238431070 and R0 0.185177560: **again worsens** (R2→R3 **−0.011947704**, R0→R3 **−0.065201215**). A sole measured water covariate cannot explain/solve this failure.

### All four original whole-week signs retained

| Entire withheld source week | Original eligible plants | R2→R3 MSE improvement (R2−R3) | Interpretation |
| --- | ---: | ---: | --- |
| Week1 | 28 | **−0.029017431** | Dominant deterioration, higher original non-Bombus representation |
| Week2 | 27 | +0.001831654 | Modest positive prediction increment |
| Week3 | 27 | +0.000384573 | Very weak positive increment |
| Week4 | 23 | +0.003914920 | Modest positive increment |

The source week1 total-visit-rate is outside training range for **16/28** target plants, but the encoded non-Bombus-share feature itself is **inside the training numeric range for all 28**. Thus the week1 composition failure is NOT simply caused by an outside-range fraction; source conditional relationships and training support can differ even within an observed numeric range. In week1, source error-alignment decomposition for added share (2E[e\,d]=-0.027276356) and squared prediction adjustment (E[d^2]=0.001741075) gives R2−R3 **−0.029017431**. This algebra localizes predictive misalignment and does **not** identify an ecological causal pathway.

## Fixed source stratified observational placebo / no causal p value

Prespecified exactly **200 seed=20261209** source plant-level label shuffles of `nonbomb_share_masked` **among the 76 plants with positive recorded encounters, within original week × water-source-code strata only**. Retain 29 no-visit plants with zero inactive share, and original seed outcomes/total visit rate/water/flower variables/whole-week folds unchanged. Each shuffle refits R3 and scores original whole-week-equal R2−R3 benefit against the same original R2 baseline.

- Observed conditional guild gain: **−0.005721571**.
- Source label-shuffle reference median **−0.001420495**, 97.5th percentile **+0.031983242**, maximum **+0.045180171**.
- **120/200** shuffled assignments scored as well or better than the observed conditional gain.
- The prereadout **full seasonal rescue gate FAILS**, despite R3 improving over R2 in 3/4 week folds: equal-week/plant-weighted conditional gain is negative, R3 does not beat R0, and no placebo separation. Frozen verdict: **`GUILD_COMPOSITION_DOES_NOT_RESCUE_WHOLE_WEEK_TRANSFER`**. Retain the original v59 **`WHOLE_WEEK_VISITOR_TRANSFER_NOT_ESTABLISHED`** verdict.

None of these label shuffles are randomized assignment of real visitors; **NO valid ecological causal p value, evolutionary effect, fitness lineage or test of pollinator efficiency** is inferred.

## Sensitivity over other source domains (not substituted for the failed primary)

| Source heldout domain (linear-week context) | R2→R3, plant-weighted MSE gain | Original group comparisons with R3 better |
| --- | ---: | ---: |
| 20 nominal source arrays | **−0.002267584** | 10/20 |
| Conservative 16 groups, week4 together | **−0.001228557** | 8/16 |
| 3 entire original water codes | **−0.008537676** | **0/3** |
| 4 entire original phenology weeks | **−0.006310540** | 3/4 |

The source original no-visit indicator can improve the original weak R1 predictor without supporting the additional composition predictor. Source mVWC sensitivity likewise gives negative R2→R3 effects in every tested holdout class. This is a **bounded conditional predictive nontransfer** result: pollinator community composition truly varied in the original experimental phenology/water environment, but recording its one-number ratio is insufficient to generalize a seed outcome model to entirely unseen phenological periods. It does NOT imply that species-specific pollen deposition or pollination effectiveness never matters.

## Biological and interpretive ceiling

All 105 records and all models come from one original experimental botanical publication, conducted in 2016 and reported in 2021. Original plant mean visitation is observational (not experimentally randomized) and the source-coded mseed units were not clarified by the limited original metadata excerpt; the outcome is a proxy, not descendant genetic fitness. The 29 no-visitor rows do not have biological pollinator compositions; masked coding with a shared indicator prevents deleting them or pretending their share is 0%. There is no guild-specific same-flower pollen receipt, compatible pollen, seed paternity, offspring survival, heritable floral phenotype restoration or cross-study independent mechanism test.

ANO v58 original nominal-array visitor improvement and ANTO v59 negative whole-week transfer remain valid **under their different holdout definitions**. This new result argues against a naive "observed guild switch automatically rescues seasonal portability" explanation. A **new independent original system with guild-specific visit efficiency or pollen receipt** is needed to identify mechanism; repeated fits to this same Mertensia cohort cannot provide it.

## Evidence and review gate

- BEFORE v61 outcome: `docs/ANTO_V61_GUILD_WEEK_TRANSFER_PROTOCOL_20261209.md`
- BEFORE v61 outcome source counts: `results/anto_v60_phasea_original_guild_source_20261209.json`
- Immutable source, prior original v59 failed result, 105 plant cohort, 104/105 sum identity: `data/external/anto_v61_guild_week_source_registry_20261209.json`
- Exact v59 R0/R1 source model oracle and eight domain new R2/R3/R4 models and 200 label-shuffles: `scripts/analyze_original_Mertensia_week_guild_transfer_v61.py`
- Strict source quality, pair ratio, zero-visit and noncausal guards: `tests/test_original_Mertensia_guild_week_v61.py`
- All 105 source-plant group-aggregate fold risks, eight prespecified contexts, all negatives, 200 source placebo values summary without original raw plant records: `results/anto_v61_mertensia_guild_week_transfer_20261209.json`
- Original author dual-SHA/MD5 read-only CI: `.github/workflows/anto-v61-mertensia-guild-week.yml`

**Initial original source rerun [#48308412899](https://github.com/zuizui0223/anto/actions/runs/48308412899) succeeded**. Initial unit test had an overstrict minimum train-size assertion of 75 for a prespecified three-water-code holdout with 67–73 legal training plants; fixed to 60 before source result, without any change to source, response, predictor specification or outcome. Exact final current-HEAD stored receipt equality and general CI must pass before review. Keep Draft stacked on PR #70, main unchanged.
