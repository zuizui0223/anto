#!/usr/bin/env python3
"""Original Mertensia guild count/source-codebook audit ONLY, no seed scoring.

Original Dryad v4 SHA256 == official archival Zenodo 4731053 bytes.
Original 115 plant keys, identical v57 105 previously eligible plants.
Reads numerical GUILD COUNTS but no original mseed numeric cell values.
"""
from __future__ import annotations
import argparse
import hashlib
import io
import json
import math
import re
import statistics
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter,defaultdict
from pathlib import Path

import analyze_original_Mertensia_20array_visitation_v58 as v58
import analyze_original_Mertensia_season_water_transfer_v59 as v59
import audit_original_Mertensia_Zenodo_equivalence_v57 as orig
import audit_original_Mertensia_exp3_sameplant_grain_v57 as grain

ROOT=Path(__file__).resolve().parents[1]
REG=ROOT/"data/external/anto_v60_phasea_guild_source_registry_20261209.json"
PARENT=ROOT/"results/anto_v59_mertensia_season_water_transfer_20261126.json"
RESULT=ROOT/"results/anto_v60_phasea_original_guild_source_20261209.json"
GUILDS=("sBombVis","sNonBombVis","sVis","sbbVis","sflyVisits")
ELIGIBLE=("flrCnt","mcorW","mcorL","mVisRate","mseed")
LABELS=("week","array","treat","plantID")
NS=v58.NS

class V60AuditError(ValueError):pass
def req(ok,reason):
    if not ok:raise V60AuditError(reason)

def registry():
    r=json.loads(REG.read_text())
    req(r["analysis_type"]=="V60_PHASEA_ORIGINAL_MERTENSIA_GUILD_FIELD_SOURCE_ONLY"
        and r["source_original_doi"]=="10.7280/D16D7Z"
        and r["source_original_excel_sha256"]=="152e09ab8bd0f49c2c5052e284fbaeb3f7362fd0f82998ed1a27001bd0e7250d"
        and r["source_original_zenodo_md5"]=="db86f8286007b6176bf957334eba9ca4"
        and r["v59_original_source_result_git_blob_sha1"]=="d33e19aa719f354ce09e9f6a575474e91e088564"
        and r["source_original_rows"]==115 and r["source_v58_complete_plants"]==105
        and r["guild_columns"]==list(GUILDS)
        and r["new_seed_or_visitor_model_fit"] is False
        and r["no_seed_outcome_numeric_aggregate_or_correlation"] is True
        and r["do_not_rehost_plant_observations"] is True
        and r["new_original_biological_studies"]==0,
        "V60_PHASEA_SOURCE_SCOPE_CHANGED")
    req(v58.gitblob(PARENT.read_bytes())==r["v59_original_source_result_git_blob_sha1"],
        "V60_V59_FROZEN_NEGATIVE_TRANSFER_RECEIPT_CHANGED")
    p=json.loads(PARENT.read_text())
    req(p["primary_verdict"]=="WHOLE_WEEK_VISITOR_TRANSFER_NOT_ESTABLISHED"
        and p["n_plants"]==105,
        "V60_PRIOR_NEGATIVE_SEASON_TRANSFER_REINTERPRETED")
    return r

def author_dictionary(r):
    official=orig.get_original_official_metadata()
    zen=orig.verify_zenodo()
    name="gallagher&campbell_frontiersinecology&evolution_metaDataFile.docx"
    blob=orig.fetch_zenodo_exact(zen[name],name,orig.FILES[name])
    v,dtype=orig.checksum_matches(blob,official[name]["digest"])
    w,zt=orig.checksum_matches(blob,zen[name]["checksum"])
    req(v and w and dtype=="SHA256" and zt=="MD5"
        and hashlib.sha256(blob).hexdigest()==v59.registry()["metadata_sha256"],
        "V60_SOURCE_DOCX_BOTH_AUTHOR_DIGESTS_CHANGED")
    with zipfile.ZipFile(io.BytesIO(blob)) as archive:
        root=ET.fromstring(archive.read("word/document.xml"))
    ns={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    snippets=[]
    for item in root.findall(".//w:p",ns):
        line=" ".join(x.text or "" for x in item.findall(".//w:t",ns)).strip()
        if line:snippets.append(" ".join(line.split()))
    out={}
    terms=GUILDS+("mVisRate","mseed")
    for term in terms:
        out[term]=[row[:180] for row in snippets
                   if re.search(r"\b"+term+r"\b",row,re.I)][:5]
    return {"double_digest_original_author_docx":True,
            "bounded_source_field_definitions":out}

def author_source_audit(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as book:
        req(book.testzip() is None and "xl/worksheets/sheet11.xml" in book.namelist(),
            "V60_AUTHOR_WORKSHEET_ZIP_INVALID")
        shared=[]
        if "xl/sharedStrings.xml" in book.namelist():
            root=ET.fromstring(book.read("xl/sharedStrings.xml"))
            for si in root.findall("m:si",NS):
                shared.append("".join(n.text or "" for n in si.findall(".//m:t",NS)))
        xml=ET.fromstring(book.read("xl/worksheets/sheet11.xml"))
        rows=xml.findall(".//m:sheetData/m:row",NS)
        def mapping(elem,needed=None):
            z={}
            for c in elem.findall("m:c",NS):
                m=re.match(r"^([A-Z]+)\d+$",c.attrib.get("r",""))
                if not m:continue
                col=grain.colnumber(m.group(1))
                if needed is None or col in needed:
                    z[col]=v58.interpret_cell(c,shared).strip()
            return z
        keys={v:i for i,v in mapping(rows[0]).items() if v}
        req(set(GUILDS+ELIGIBLE+LABELS).issubset(keys),
            "V60_REQUIRED_ORIGINAL_GUILD_AND_COHORT_HEADER_ABSENT")
        cols={keys[k] for k in GUILDS+ELIGIBLE+LABELS}
        tokenmissing=("","na","nan","n/a","none","null",".","#n/a","#value!")
        audit=[]
        sourcekey=set()
        nrows=0
        for row in rows[1:]:
            z=mapping(row,cols)
            labels=tuple(z.get(keys[x],"").strip() for x in LABELS)
            if not any(labels):continue
            nrows+=1
            req(all(labels) and labels not in sourcekey,
                "V60_ORIGINAL_PLANT_ID_BLANK_OR_DUPLICATE")
            sourcekey.add(labels)
            values={k:z.get(keys[k],"").strip() for k in ELIGIBLE}
            if any(v.lower() in tokenmissing for v in values.values()):
                continue
            guild={}
            for k in GUILDS+("mVisRate",):
                value=z.get(keys[k],"").strip()
                if value.lower() in tokenmissing:
                    guild[k]=None
                    continue
                try:
                    guild[k]=float(value)
                except ValueError:
                    guild[k]="INVALID_STRING"
            # Group metadata only. No seed outcome numerical values read.
            audit.append({"week":labels[0],"array":labels[1],"treat":labels[2],
                          "guild":guild})
        req(nrows==115 and len(sourcekey)==115 and len(audit)==105,
            "V60_PRIOR_115_SOURCE_105_CANDIDATE_PLANTS_CHANGED")
        req(set(x["week"] for x in audit)==set(v58.WEEKS)
            and set(x["treat"] for x in audit)==set(v58.TREAT)
            and len(set((x["week"],x["array"]) for x in audit))==20,
            "V60_ORIGINAL_WEEK_ARRAY_COHORT_CHANGED")
        return audit

def count_summary(rows,author_doc):
    count={k:Counter() for k in GUILDS+("mVisRate",)}
    byweek={w:{"n":0,"bee_sum":0.,"nonbee_sum":0.,"overall_sum":0.,
              "n_nonbee_positive":0,"n_bomb_positive":0,
              "n_zero_guild_total":0} for w in v58.WEEKS}
    bywater={t:{"n":0,"bee_sum":0.,"nonbee_sum":0.,"n_nonbee_positive":0}
             for t in v58.TREAT}
    identities=Counter()
    auditvalues={k:[] for k in GUILDS+("mVisRate",)}
    for row in rows:
        wk,treat=row["week"],row["treat"]
        m=row["guild"]
        byweek[wk]["n"]+=1
        bywater[treat]["n"]+=1
        for col,val in m.items():
            if val is None:
                count[col]["MISSING"]+=1
            elif not isinstance(val,(int,float)) or not math.isfinite(val):
                count[col]["INVALID"]+=1
            elif val<0:
                count[col]["NEGATIVE"]+=1
            else:
                count[col]["NONNEGATIVE_FINITE"]+=1
                if val==0:count[col]["ZERO"]+=1
                if val!=int(val):count[col]["NONINTEGER"]+=1
                auditvalues[col].append(val)
        a,b,total=(m.get(k) for k in ("sBombVis","sNonBombVis","sVis"))
        if all(isinstance(x,(float,int)) and math.isfinite(x) and x>=0 for x in (a,b,total)):
            byweek[wk]["bee_sum"]+=a
            byweek[wk]["nonbee_sum"]+=b
            byweek[wk]["overall_sum"]+=total
            byweek[wk]["n_nonbee_positive"]+=int(b>0)
            byweek[wk]["n_bomb_positive"]+=int(a>0)
            byweek[wk]["n_zero_guild_total"]+=int(a+b==0)
            bywater[treat]["bee_sum"]+=a
            bywater[treat]["nonbee_sum"]+=b
            bywater[treat]["n_nonbee_positive"]+=int(b>0)
            if abs(a+b-total)<=1e-8:identities["sBomb_plus_sNonBomb_equals_sVis"]+=1
            else:identities["sBomb_plus_sNonBomb_differs_from_sVis"]+=1
            if a+b>0:identities["plants_with_defined_two_guild_share"]+=1
        if all(isinstance(m.get(k),(int,float)) for k in ("sbbVis","sflyVisits","sNonBombVis")):
            if abs(m["sbbVis"]+m["sflyVisits"]-m["sNonBombVis"])<=1e-8:
                identities["sbb_plus_sfly_equals_nonbomb"]+=1
            else: identities["sbb_plus_sfly_differs_from_nonbomb"]+=1
    def desc(vals):
        return {"n_valid":len(vals),
                "min":min(vals) if vals else None,
                "median":statistics.median(vals) if vals else None,
                "max":max(vals) if vals else None,
                "sum":sum(vals)}
    return {"analysis_type":"V60_ORIGINAL_MERTENSIA_GUILD_SOURCE_ONLY",
            "original_biological_studies_added":0,"original_plant_ids_exported":False,
            "original_seed_values_accessed":False,"visitor_seed_predictive_model_fitted":False,
            "source_original_115_plant_rows":115,
            "source_same_105_complete_candidate_cohort":len(rows),
            "original_columns":list(GUILDS),
            "column_status_counts":{k:dict(v) for k,v in count.items()},
            "source_count_descriptives":{k:desc(v) for k,v in auditvalues.items()},
            "guild_count_additivity":dict(identities),
            "by_original_week":byweek,"by_original_water_code":bywater,
            "original_author_metadata":author_doc,
            "source_guild_predictor_admitted_without_new_protocol":False}

def run():
    r=registry()
    raw=v58.get_original_excel(v58.registry())
    rows=author_source_audit(raw)
    dictionary=author_dictionary(r)
    return count_summary(rows,dictionary)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    x=p.parse_args()
    result=run()
    if x.check:
        req(json.loads(RESULT.read_text())==result,
            "V60_SOURCE_ONLY_GUILD_RECEIPT_MISMATCH")
        print("V60_ORIGINAL_105_PLANTS_GUILD_SOURCE_SEMANTICS_REPLAY_PASS")
    else:
        print("V60_GUILD_SOURCE_AUDIT="+json.dumps(result,sort_keys=True,separators=(",",":"),ensure_ascii=True))
if __name__=="__main__":main()
