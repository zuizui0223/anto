"""Source and model risk tests: Mertensia guild composition cannot be postselected."""
from __future__ import annotations
import json
import math
import sys
import unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
import analyze_original_Mertensia_week_guild_transfer_v61 as v

class OriginalGuildWholeWeek(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r,cls.phasea,cls.prior=v.registry()

    def test_frozen_105_source_and_104_of_105_count_admission(self):
        self.assertEqual(self.r["source_original_complete_plant_records"],105)
        self.assertEqual(self.r["source_no_visit_plant_count"],29)
        self.assertEqual(self.r["source_positive_visit_plant_count"],76)
        self.assertEqual(self.phasea["guild_count_additivity"]
                         ["sBomb_plus_sNonBomb_equals_sVis"],104)
        self.assertEqual(self.phasea["guild_count_additivity"]
                         ["sBomb_plus_sNonBomb_differs_from_sVis"],1)

    def test_original_v59_season_failure_not_rewritten(self):
        self.assertEqual(self.prior["primary_verdict"],
                         "WHOLE_WEEK_VISITOR_TRANSFER_NOT_ESTABLISHED")
        self.assertTrue(self.r["prior_v59_season_failure_remains"])
        self.assertTrue(self.r["posthoc_scientific_question"])
        self.assertTrue(self.r["no_independent_original_study_added"])

    def test_zero_guild_share_not_literally_zero_percent(self):
        self.assertIn("NOT literal 0% share",self.r["nonbomb_share_masked"])
        self.assertIn("visit-positive",self.r["permutation_strata"])
        self.assertEqual(self.r["source_registered_guild_fields"],
                         ["sBombVis","sNonBombVis","sVis"])

    @staticmethod
    def synthetic():
        rows=[]
        for w in v.v58.WEEKS:
            for a in ("1","2","3","4","5"):
                for j in range(6 if w=="1" else 5):
                    i=len(rows)
                    t=v.v58.TREAT[(j+i)%3]
                    total=0 if i%5==0 else 1+(i%6)
                    nb=min(total,i%4)
                    rows.append({
                        "id":(w,a,t,str(i)),"week":w,"array":a,
                        "group":(w,a),"treat":t,"week_num":float(w),
                        "log_flower":math.log1p(3+(i%19)),
                        "mcorW":2.5+i*.017+(i%3)*.1,
                        "mcorL":7.+(i%12)*.12,
                        "log_visit":math.log1p(total/6),
                        "mVWC":8.+(i%21)*.6,
                        "y":math.log1p(1+(i*7)%19),
                        "has_visit":float(total>0),
                        "masked_nonbomb_share":nb/total if total>0 else 0.,
                        "log_nonbomb_count":math.log1p(nb)})
        assert len(rows)==105
        return rows

    def test_primary_model_families_prespecified(self):
        self.assertEqual(v.MODELS,("R0","R1","R2","R3","R4"))
        self.assertEqual(v.feat("R1","linear_week"),
                         ["log_flower","mcorW","mcorL","week_num","log_visit"])
        self.assertEqual(v.feat("R2","linear_week")[-1],"has_visit")
        self.assertEqual(v.feat("R3","linear_week")[-1],"masked_nonbomb_share")
        self.assertEqual(v.feat("R4","linear_week")[-1],"log_nonbomb_count")
        self.assertEqual(v.ALPHA,5.)

    def test_original_R0_R1_are_unmodified_v59_oracles(self):
        data=self.synthetic()
        train=data[6:]
        for name in ("R0","R1"):
            f=v.fit(train,name,"linear_week","week4")
            self.assertTrue(f["oracle_v59"])
            old=v.v59.fit(train,"linear_week",name=="R1","week4")
            self.assertAlmostEqual(v.predict(f,data[0]),
                v.v59.predict(old,data[0]),places=13)

    def test_r2_r3_share_feature_difference_only_one_slope(self):
        train=self.synthetic()[6:]
        a=v.fit(train,"R2","linear_week","week4")
        b=v.fit(train,"R3","linear_week","week4")
        self.assertFalse(a["oracle_v59"])
        self.assertEqual(len(b["beta"]),len(a["beta"])+1)
        self.assertIn("has_visit",a["stats"])
        self.assertIn("has_visit",b["stats"])
        self.assertIn("masked_nonbomb_share",b["stats"])

    def test_holdout_prediction_leaves_original_seed_value_unused(self):
        rows=self.synthetic();f=v.fit(rows[6:],"R3","linear_week","week4")
        original=v.predict(f,rows[0])
        fake=dict(rows[0]);fake["y"]=999.
        self.assertEqual(original,v.predict(f,fake))

    def test_four_original_week_and_three_water_code_full_holdouts(self):
        rows=self.synthetic()
        for policy,n in [("week4",4),("water3",3),("safe16",16),("array20",20)]:
            s=v.score(rows,policy,"linear_week")
            self.assertEqual(s["n_original_heldout_groups"],n)
            self.assertEqual(s["n_original_plant_predictions"],105)
            self.assertEqual(len(s["full_original_heldout_group_risks"]),n)

    def test_r2_r3_error_alignment_is_exact_identity(self):
        x=[{"R2_mse":4,"R3_mse":1,"R2_residual":2,"R3_correction":1},
           {"R2_mse":9,"R3_mse":4,"R2_residual":3,"R3_correction":1},
           {"R2_mse":1,"R3_mse":0,"R2_residual":1,"R3_correction":1}]
        z=v.error_alignment(x)
        self.assertAlmostEqual(z["gain_R2_R3"],z["alignment_2ed"]-z["squared_correction_d2"])
        self.assertAlmostEqual(z["gain_R2_R3"],3.)

    def test_negative_source_visit_additivity_not_deleted(self):
        self.assertTrue(self.r["not_causal_pollinator_effect"])
        # Test deliberately expects the explicit flag that this is NOT a causal
        # effect, not a 105/105 exact whole-guild count identity.
        self.assertEqual(self.r["source_group_counts_disagree_sVis_n"],1)

    def test_registered_200_source_identity_placebo_preserves_no_visit_plants(self):
        rows=self.synthetic()
        primary=v.score(rows,"week4","linear_week")
        p=v.placebo(rows,primary,self.r)
        self.assertEqual(p["n_placebos"],200)
        self.assertTrue(p["original_no_visit_plants_never_given_artificial_positive_share"])
        self.assertTrue(p["not_a_causal_randomization_p_value"])

    def test_source_metadata_never_presents_new_seed_pollen_outcomes(self):
        self.assertTrue(self.r["original_raw_plant_rows_not_rehosted"])
        self.assertTrue(self.r["not_causal_pollinator_effect"])
        self.assertTrue(self.r["no_independent_original_study_added"])

    def test_exact_stored_original_result_when_frozen(self):
        if not v.RECEIPT.exists():
            self.skipTest("Full source actual outcome not yet frozen")
        z=json.loads(v.RECEIPT.read_text())
        self.assertEqual(len(z["full_8_registered_original_contexts"]),8)
        self.assertEqual(z["same_original_105_plant_cohort"],105)
        self.assertEqual(z["primary_whole_week_guild_share_placebo"]["n_placebos"],200)
        self.assertTrue(z["source_v59_negative_result_still_not_established"])

if __name__=="__main__":unittest.main()
