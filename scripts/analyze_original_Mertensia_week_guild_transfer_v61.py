#!/usr/bin/env python3
"""ANTO v61: authenticated original Mertensia guild composition and transfer.

Same 105 original plants, four phenology weeks; NO new original study.
Prespecified post-v59 comparison R2 (visitation + visit-present) versus
R3 (+ source non-Bombus proportion conditional on any encounter).
104/105 source guild sums match recorded total; no deletion/imputation.
Visit quality and original negative transfer are fail-closed source locks.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import random
import re
import statistics
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter,defaultdict
from pathlib import Path

import analyze_original_Mertensia_20array_visitation_v58 as v58
import analyze_original_Mertensia_season_water_transfer_v59 as v59
import audit_original_Mertensia_guild_counts_v60 as v60
import audit_original_Mertensia_exp3_sameplant_grain_v57 as grain

ROOT=Path(__file__).resolve().parents[1]
REGISTRY=ROOT/"data/external/anto_v61_guild_week_source_registry_20261209.json"
PHASEA=ROOT/"results/anto_v60_phasea_original_guild_source_20261209.json"
PRIOR=ROOT/"results/anto_v59_mertensia_season_water_transfer_20261126.json"
RECEIPT=ROOT/"results/anto_v61_mertensia_guild_week_transfer_20261209.json"
MODELS=("R0","R1","R2","R3","R4")
CONTEXTS=("linear_week","linear_week_vwc")
POLICIES=("array20","safe16","week4","water3")
REQUIRED=("week","array","treat","plantID","flrCnt","mcorW","mcorL",
          "mVisRate","mseed","sBombVis","sNonBombVis","sVis")
NS=v58.NS
ALPHA=5.

class V61Error(ValueError):pass
def require(ok,reason):
    if not ok:raise V61Error(reason)

def blob_sha(b):
    return hashlib.sha1(("blob %d\0"%len(b)).encode()+b).hexdigest()

def registry():
    r=json.loads(REGISTRY.read_text())
    require(
      r["analysis_type"]=="V61_ORIGINAL_MERTENSIA_WITHHELD_WEEK_GUILD_SHARE_RESCUE"
      and r["source_dryad_doi"]=="10.7280/D16D7Z"
      and r["source_author_excel_sha256"]==
        "152e09ab8bd0f49c2c5052e284fbaeb3f7362fd0f82998ed1a27001bd0e7250d"
      and r["v59_result_blob_sha1"]=="d33e19aa719f354ce09e9f6a575474e91e088564"
      and r["v60_source_only_blob_sha1"]=="ff9a9f870db905c7a3bdc29c39e16a2576fb4feb"
      and r["source_original_complete_plant_records"]==105
      and r["source_original_groups"]==20
      and r["source_original_weeks"]==list(v58.WEEKS)
      and r["source_original_water_codes"]==list(v58.TREAT)
      and r["source_no_visit_plant_count"]==29
      and r["source_positive_visit_plant_count"]==76
      and r["source_group_counts_equal_sVis_n"]==104
      and r["source_group_counts_disagree_sVis_n"]==1
      and r["source_group_counts_sum_Bombus"]==223
      and r["source_group_counts_sum_nonBombus"]==111
      and r["source_registered_guild_fields"]==["sBombVis","sNonBombVis","sVis"]
      and r["models"]==list(MODELS)
      and r["ridge_alpha"]==ALPHA
      and r["primary_holdout"]=="four original whole phenology-week groups"
      and r["permutations"]==200
      and r["permutation_seed"]==20261209
      and r["model_R0_R1_source_mse_replay_tolerance"]==1e-10
      and r["no_independent_original_study_added"] is True
      and r["not_causal_pollinator_effect"] is True
      and r["prior_v59_season_failure_remains"] is True,
      "V61_SOURCE_DATA_MODEL_OR_NONCLAIM_REGISTRY_CHANGED")
    require(blob_sha(PHASEA.read_bytes())==r["v60_source_only_blob_sha1"]
            and blob_sha(PRIOR.read_bytes())==r["v59_result_blob_sha1"],
            "V61_ORIGINAL_PARENT_GUILD_OR_WEEK_RESULT_CHANGED")
    phasea=json.loads(PHASEA.read_text())
    prior=json.loads(PRIOR.read_text())
    require(
      phasea["source_same_105_complete_candidate_cohort"]==105
      and phasea["guild_count_additivity"]["sBomb_plus_sNonBomb_equals_sVis"]==104
      and phasea["guild_count_additivity"]["sBomb_plus_sNonBomb_differs_from_sVis"]==1
      and phasea["source_count_descriptives"]["sBombVis"]["sum"]==223
      and phasea["source_count_descriptives"]["sNonBombVis"]["sum"]==111
      and prior["primary_verdict"]=="WHOLE_WEEK_VISITOR_TRANSFER_NOT_ESTABLISHED"
      and prior["v58_replay_and_week_decomposition"][
          "all_original_v58_80_fold_model_losses_reproduced"] is True,
      "V61_PREVIOUS_AUTHOR_SOURCE_COUNTS_OR_FAILURE_REINTERPRETED")
    return r,phasea,prior

def source_group_keys(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as book:
        require(book.testzip() is None
                and "xl/worksheets/sheet11.xml" in book.namelist(),
                "V61_AUTHOR_EXCEL_SHEET_OR_INTEGRITY_CHANGED")
        shared=[]
        if "xl/sharedStrings.xml" in book.namelist():
            a=ET.fromstring(book.read("xl/sharedStrings.xml"))
            for si in a.findall("m:si",NS):
                shared.append("".join(t.text or "" for t in si.findall(".//m:t",NS)))
        xml=ET.fromstring(book.read("xl/worksheets/sheet11.xml"))
        rows=xml.findall(".//m:sheetData/m:row",NS)
        def relevant(row,keep=None):
            out={}
            for c in row.findall("m:c",NS):
                ma=re.match(r"^([A-Z]+)\d+$",c.attrib.get("r",""))
                if not ma:continue
                ix=grain.colnumber(ma.group(1))
                if keep is None or ix in keep:
                    out[ix]=v58.interpret_cell(c,shared).strip()
            return out
        hdr={val:i for i,val in relevant(rows[0]).items() if val}
        require(set(REQUIRED).issubset(hdr),
                "V61_MISSING_SOURCE_ORIGINAL_GUILD_HEADERS")
        keep={hdr[x] for x in REQUIRED}
        byid={}
        source105=[]
        source_n=0
        for row in rows[1:]:
            z=relevant(row,keep)
            key=tuple(z.get(hdr[k],"").strip() for k in v58.ID_FIELDS)
            if not any(key):continue
            source_n+=1
            require(all(key) and key not in byid,
                    "V61_SOURCE_DUPLICATE_COMPOSITE_PLANT_ID")
            # Maintain only complete original v58 candidate keys.
            orig={k:z.get(hdr[k],"").strip() for k in v58.NUMERIC}
            iscomplete=all(val and val.lower() not in ("na","nan","n/a",".","#n/a","#value!")
                           for val in orig.values())
            if not iscomplete:continue
            numbers={}
            for col in ("sBombVis","sNonBombVis","sVis"):
                text=z.get(hdr[col],"").strip()
                try:val=float(text)
                except ValueError as exc:
                    raise V61Error("V61_ORIGINAL_SOURCE_GUILD_COUNT_NOT_NUMERIC_"+col) from exc
                require(math.isfinite(val) and val>=0 and val.is_integer(),
                        "V61_SOURCE_GUILD_COUNT_NONINTEGER_OR_NEGATIVE_"+col)
                numbers[col]=int(val)
            byid[key]=numbers
            source105.append({"week":key[0],"array":key[1],"treat":key[2],
                              "guild":{**numbers,
                                       "sbbVis":None,
                                       "sflyVisits":None,
                                       "mVisRate":float(orig["mVisRate"])}})
    require(source_n==115 and len(byid)==105,
            "V61_ORIGINAL_V58_115_105_COHORT_CHANGED")
    return byid

def attach_guild(data,byid,phasea):
    require(len(data)==105
            and set(z["id"] for z in data)==set(byid),
            "V61_V58_COHORT_OR_PLANT_KEY_JOIN_CHANGED")
    out=[]
    audit=Counter()
    byweek=defaultdict(Counter)
    for row in data:
        z=dict(row)
        source=byid[z["id"]]
        bomb=source["sBombVis"]
        other=source["sNonBombVis"]
        declared=source["sVis"]
        count=bomb+other
        z["has_visit"]=float(count>0)
        z["masked_nonbomb_share"]=(other/count if count>0 else 0.)
        z["log_nonbomb_count"]=math.log1p(other)
        out.append(z)
        audit["n_original_plants"]+=1
        audit["sum_bomb"]+=bomb
        audit["sum_nonbomb"]+=other
        audit["zero_encounter_plants"]+=int(count==0)
        audit["positive_encounter_plants"]+=int(count>0)
        audit["sum_matches_sVis"]+=int(count==declared)
        audit["sum_disagrees_sVis"]+=int(count!=declared)
        byweek[z["week"]]["n"]+=1
        byweek[z["week"]]["count_bomb"]+=bomb
        byweek[z["week"]]["count_nonbomb"]+=other
        byweek[z["week"]]["n_visit_positive"]+=int(count>0)
        byweek[z["week"]]["n_nonbomb_positive"]+=int(other>0)
    require(audit["n_original_plants"]==105 and audit["sum_bomb"]==223
            and audit["sum_nonbomb"]==111
            and audit["zero_encounter_plants"]==29
            and audit["positive_encounter_plants"]==76
            and audit["sum_matches_sVis"]==104
            and audit["sum_disagrees_sVis"]==1,
            "V61_SOURCE_ONLY_GUILD_COUNT_OR_ZERO_SUPPORT_CHANGED")
    for week,b in byweek.items():
        old=phasea["by_original_week"][week]
        require(b["n"]==old["n"]
                and b["count_bomb"]==old["bee_sum"]
                and b["count_nonbomb"]==old["nonbee_sum"]
                and b["n_nonbomb_positive"]==old["n_nonbee_positive"],
                "V61_WEEK_GUILD_SOURCE_ONLY_RESULT_CHANGED")
    return out,{"source_phasea_count_replay":dict(audit),
                "original_source_week_guild_counts":{k:dict(v) for k,v in sorted(byweek.items())},
                "zero_encounters_do_not_imply_zero_percent_nonbomb":True,
                "raw_original_ids_and_seed_outcomes_exported":False}

def feat(model,context):
    require(model in MODELS and context in CONTEXTS,
            "V61_UNREGISTERED_MODEL_OR_CONTEXT")
    base=["log_flower","mcorW","mcorL","week_num"]
    if context=="linear_week_vwc":base.append("mVWC")
    if model!="R0":base.append("log_visit")
    if model in ("R2","R3","R4"):base.append("has_visit")
    if model=="R3":base.append("masked_nonbomb_share")
    if model=="R4":base.append("log_nonbomb_count")
    return base

def design(row,model,context,policy,stats):
    x=[1.]
    if policy!="water3":
        x.extend([float(row["treat"]=="C"),float(row["treat"]=="D")])
    for f in feat(model,context):
        mean,sd=stats[f]
        x.append((row[f]-mean)/sd)
    return x

def fit(train,model,context,policy):
    require(len(train)>=75,"V61_ORIGINAL_TRAIN_COHORT_TOO_SMALL")
    if model in ("R0","R1"):
        old=v59.fit(train,context,model=="R1",policy)
        return {"oracle_v59":True,"fit":old,"model":model}
    stats={}
    for f in feat(model,context):
        vals=[z[f] for z in train]
        mu=sum(vals)/len(vals)
        sd=math.sqrt(sum((z-mu)**2 for z in vals)/len(vals))
        require(math.isfinite(sd) and sd>1e-12,
                "V61_SOURCE_TRAIN_FEATURE_UNIDENTIFIABLE_"+f)
        stats[f]=(mu,sd)
    X=[design(z,model,context,policy,stats) for z in train]
    n=len(X[0]);M=[[0.]*n for _ in range(n)];rhs=[0.]*n
    for z,x in zip(train,X):
        for i in range(n):
            rhs[i]+=x[i]*z["y"]
            for j in range(n):M[i][j]+=x[i]*x[j]
    for i in range(1,n):M[i][i]+=ALPHA
    beta=v58.solve(M,rhs)
    return {"oracle_v59":False,"model":model,
            "stats":stats,"beta":beta,"context":context,"policy":policy}

def predict(model,row):
    if model["oracle_v59"]:
        return v59.predict(model["fit"],row)
    x=design(row,model["model"],model["context"],model["policy"],model["stats"])
    return sum(a*b for a,b in zip(x,model["beta"]))

def risk(y,p):
    return (y-p)**2

def error_alignment(rows):
    n=len(rows)
    require(n>=3,"V61_TOO_FEW_TEST_PLANTS_FOR_ERROR_DECOMPOSITION")
    b=sum(z["R2_mse"] for z in rows)/n
    v=sum(z["R3_mse"] for z in rows)/n
    alignment=sum(2*z["R2_residual"]*z["R3_correction"] for z in rows)/n
    corr=sum(z["R3_correction"]**2 for z in rows)/n
    require(abs((b-v)-(alignment-corr))<1e-10,
            "V61_GUILD_CORRECTION_ERROR_IDENTITY_FAILED")
    return {"base_R2_mse":b,"with_share_R3_mse":v,"gain_R2_R3":b-v,
            "alignment_2ed":alignment,"squared_correction_d2":corr}

def score(data,policy,context):
    folds=[]
    allbyweek=defaultdict(list)
    allbywater=defaultdict(list)
    grouped=v59.splits(data,policy)
    for label,tri,tei in grouped:
        train=[data[i] for i in tri];test=[data[i] for i in tei]
        learned={m:fit(train,m,context,policy) for m in MODELS}
        predictions={m:[predict(learned[m],r) for r in test] for m in MODELS}
        losses={m:sum(risk(r["y"],p) for r,p in zip(test,predictions[m]))/len(test)
                for m in MODELS}
        delta=[]
        for i,r in enumerate(test):
            rec={m:risk(r["y"],predictions[m][i]) for m in MODELS}
            rec["R2_mse"]=rec["R2"]
            rec["R3_mse"]=rec["R3"]
            rec["R2_residual"]=r["y"]-predictions["R2"][i]
            rec["R3_correction"]=predictions["R3"][i]-predictions["R2"][i]
            delta.append(rec)
            allbyweek[r["week"]].append(rec)
            allbywater[r["treat"]].append(rec)
        decomp=error_alignment(delta)
        positive=sum(r["has_visit"]==1 for r in test)
        nonbomb=sum(r["masked_nonbomb_share"]>0 for r in test)
        folds.append({"fold":label,"n":len(test),"n_train":len(train),
                      "original_heldout_week_counts":dict(sorted(Counter(r["week"] for r in test).items())),
                      "original_heldout_water_codes":dict(sorted(Counter(r["treat"] for r in test).items())),
                      "n_plant_with_any_observed_visit":positive,
                      "n_plant_with_nonbombus_visit":nonbomb,
                      "n_plant_with_visits_outside_train_rate_range":sum(
                          r["log_visit"]<min(t["log_visit"] for t in train)
                          or r["log_visit"]>max(t["log_visit"] for t in train)
                          for r in test),
                      "n_plant_guild_share_outside_train_range":sum(
                          r["masked_nonbomb_share"]<min(t["masked_nonbomb_share"] for t in train)
                          or r["masked_nonbomb_share"]>max(t["masked_nonbomb_share"] for t in train)
                          for r in test),
                      "mse":losses,"R2_R3_correction_decomposition":decomp})
    summaries={}
    for name,rows in (("week",allbyweek),("water",allbywater)):
        summaries[name]={}
        for group,records in rows.items():
            num=len(records)
            mse={m:sum(x[m] for x in records)/num for m in MODELS}
            summaries[name][group]={"n":num,"mse":mse,
              "gain_R0_R1":mse["R0"]-mse["R1"],
              "gain_R2_R3":mse["R2"]-mse["R3"],
              "gain_R0_R3":mse["R0"]-mse["R3"],
              "R2_R3_correction_decomposition":error_alignment(records)}
    totaln=sum(f["n"] for f in folds)
    require(totaln==105,"V61_NOT_105_ORIGINAL_PLANTS_SCORED_ONCE")
    eq={m:sum(f["mse"][m] for f in folds)/len(folds) for m in MODELS}
    plant={m:sum(f["mse"][m]*f["n"] for f in folds)/105 for m in MODELS}
    week={m:sum(summaries["week"][w]["mse"][m] for w in v58.WEEKS)/4 for m in MODELS}
    return {"context":context,"policy":policy,
            "n_original_heldout_groups":len(folds),
            "n_original_plant_predictions":105,
            "group_equal_model_mse":eq,
            "plant_weighted_model_mse":plant,
            "week_equal_model_mse":week,
            "group_equal_R2_to_R3_gain":eq["R2"]-eq["R3"],
            "plant_weighted_R2_to_R3_gain":plant["R2"]-plant["R3"],
            "week_equal_R2_to_R3_gain":week["R2"]-week["R3"],
            "week_equal_R0_to_R3_gain":week["R0"]-week["R3"],
            "plant_weighted_R0_to_R3_gain":plant["R0"]-plant["R3"],
            "n_groups_R3_better_than_R2":sum(f["mse"]["R3"]<f["mse"]["R2"] for f in folds),
            "n_weeks_R3_better_than_R2":sum(summaries["week"][w]["gain_R2_R3"]>0 for w in v58.WEEKS),
            "by_original_week":summaries["week"],
            "by_original_water_code":summaries["water"],
            "full_original_heldout_group_risks":folds}

def parent_oracle(data,prior):
    checks={}
    for pol in POLICIES:
        for ctx in CONTEXTS:
            old=prior["fixed_context_policy_results"][pol+"__"+ctx]
            b=v59.evaluate(data,pol,ctx)
            require(b["n_folds"]==old["n_folds"],"V61_OLDER_SPLITS_DRIFT")
            maxdiff=0.
            for x,y in zip(b["folds"],old["folds"]):
                require(x["fold"]==y["fold"],"V61_ORIGINAL_FOLD_ID_DRIFT")
                for k in ("B_mse","V_mse"):
                    maxdiff=max(maxdiff,abs(x[k]-y[k]))
            require(maxdiff<=1e-10,
                    "V61_V59_FROZEN_ORIGINAL_CONTEXT_PREDICTION_CHANGED")
            checks[pol+"__"+ctx]=maxdiff
    return checks

def placebo(data,actual,reg):
    strata=defaultdict(list)
    for i,r in enumerate(data):
        if r["has_visit"]>0:
            strata[(r["week"],r["treat"])].append(i)
    # Keep zero-visit source plants out of artificial guild-composition shuffles.
    mincount=min(len(ix) for ix in strata.values())
    rng=random.Random(reg["permutation_seed"])
    folds=v59.splits(data,"week4")
    original={x["fold"]:x["mse"]["R2"] for x in actual["full_original_heldout_group_risks"]}
    reference=[]
    for _ in range(200):
        shuffled=[dict(x) for x in data]
        for key in sorted(strata):
            indices=strata[key]
            vals=[data[i]["masked_nonbomb_share"] for i in indices]
            rng.shuffle(vals)
            for i,val in zip(indices,vals):
                shuffled[i]["masked_nonbomb_share"]=val
        gain=[]
        for key,train_idx,test_idx in folds:
            train=[shuffled[i] for i in train_idx]
            test=[shuffled[i] for i in test_idx]
            fitted=fit(train,"R3","linear_week","week4")
            loss=sum(risk(x["y"],predict(fitted,x)) for x in test)/len(test)
            gain.append(original[key]-loss)
        reference.append(sum(gain)/4)
    observed=actual["week_equal_R2_to_R3_gain"]
    return {"n_placebos":len(reference),
            "seed":reg["permutation_seed"],
            "minimum_original_positive_visitor_stratum_n":mincount,
            "n_source_positive_visitor_strata":len(strata),
            "guild_share_only_shuffled_within_original_week_water_and_visitor_positive":True,
            "original_no_visit_plants_never_given_artificial_positive_share":True,
            "observed_week_equal_gain":observed,
            "placebo_median":v58.quantile(reference,.5),
            "placebo_q025":v58.quantile(reference,.025),
            "placebo_q975":v58.quantile(reference,.975),
            "placebo_min":min(reference),"placebo_max":max(reference),
            "n_source_shuffles_at_or_above_observed":sum(v>=observed for v in reference),
            "not_a_causal_randomization_p_value":True}

def run():
    reg,phasea,prior=registry()
    v58_reg=v58.registry()
    original=v58.get_original_excel(v58_reg)
    parent=v58.parent_source(v58_reg)
    old,cohort=v58.load_original_plant_rows(original,v58_reg,parent)
    extra=v59.original_extra_rows(original)
    prepared=v59.hydrate(old,extra)
    source_bykey=source_group_keys(original)
    data,guildaudit=attach_guild(prepared,source_bykey,phasea)
    parity=parent_oracle(data,prior)
    cases={}
    for policy in POLICIES:
        for ctx in CONTEXTS:
            cases[policy+"__"+ctx]=score(data,policy,ctx)
            p=cases[policy+"__"+ctx]
            original_same=prior["fixed_context_policy_results"][policy+"__"+ctx]
            require(abs(p["group_equal_model_mse"]["R0"]-original_same["fold_equal"]["B_mse"])<1e-10
                    and abs(p["group_equal_model_mse"]["R1"]-original_same["fold_equal"]["V_mse"])<1e-10,
                    "V61_R0_R1_SOURCE_PARENT_ORACLE_NUMERIC_PARITY_FAIL")
    actual=cases["week4__linear_week"]
    reference=placebo(data,actual,reg)
    rescued=(actual["week_equal_R2_to_R3_gain"]>0 and
             actual["plant_weighted_R2_to_R3_gain"]>0 and
             actual["week_equal_R0_to_R3_gain"]>0 and
             actual["plant_weighted_R0_to_R3_gain"]>0 and
             actual["n_weeks_R3_better_than_R2"]>=3 and
             actual["week_equal_R2_to_R3_gain"]>reference["placebo_q975"])
    return {
        "analysis_type":reg["analysis_type"],
        "source_original_author_sha256":reg["source_author_excel_sha256"],
        "source_v59_negative_result_still_not_established":True,
        "n_original_published_studies_added":0,
        "same_original_105_plant_cohort":cohort["exact_original_complete_numeric_plants"],
        "source_phaseA_guild_quality":guildaudit,
        "exact_parent_v59_original_risk_replay_max_differences":parity,
        "full_8_registered_original_contexts":cases,
        "primary_whole_week_guild_share_placebo":reference,
        "primary_full_season_guild_rescue_gate_pass":rescued,
        "primary_verdict":("DESCRIPTIVE_ORIGINAL_MERTENSIA_GUILD_SHARE_RESCUES_SEASONAL_TRANSFER"
                           if rescued else "GUILD_COMPOSITION_DOES_NOT_RESCUE_WHOLE_WEEK_TRANSFER"),
        "not_independent_causal_pollinator_phenology_mechanism":True,
        "not_genetic_offspring_or_ancestral_floral_state_evidence":True,
        "original_raw_plant_ids_or_author_observations_redistributed":False}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    out=run()
    if args.check:
        require(json.loads(RECEIPT.read_text())==out,
                "V61_ORIGINAL_GUILD_MODEL_SOURCE_RECEIPT_CHANGED")
        print("V61_ORIGINAL_105_PLANTS_8_DOMAINS_GUILD_PLACEBO_EXACT_RECEIPT_PASS")
    else:
        data=json.dumps(out,sort_keys=True,separators=(",",":"),ensure_ascii=True,allow_nan=False)
        n=(len(data)+3499)//3500
        for i in range(n):
            print("V61_ORIGINAL_GUILD_RESULT_%03d_OF_%03d="%
                  (i+1,n)+data[i*3500:(i+1)*3500])

if __name__=="__main__":main()
