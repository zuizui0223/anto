"""ANTO v60 source-only guild counts: never use mseed outcomes."""
import sys
import unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
import audit_original_Mertensia_guild_counts_v60 as g

class V60GuildSource(unittest.TestCase):
    def test_prior_negative_mertensia_result_pinned(self):
        r=g.registry()
        self.assertEqual(r["v59_original_source_result_git_blob_sha1"],
                         "d33e19aa719f354ce09e9f6a575474e91e088564")
        self.assertEqual(r["source_v58_complete_plants"],105)
        self.assertTrue(r["no_seed_outcome_numeric_aggregate_or_correlation"])
        self.assertFalse(r["new_seed_or_visitor_model_fit"])
    def test_original_groups_not_inferred_guild_effects(self):
        self.assertEqual(g.GUILDS,("sBombVis","sNonBombVis","sVis",
                                   "sbbVis","sflyVisits"))
        self.assertNotIn("mseed",g.GUILDS)
    def test_source_only_missing_and_count_consistency(self):
        rows=[
            {"week":"1","array":"1","treat":"A",
             "guild":{"sBombVis":3.,"sNonBombVis":2.,"sVis":5.,
                      "sbbVis":1.,"sflyVisits":1.,"mVisRate":.4}},
            {"week":"2","array":"1","treat":"C",
             "guild":{"sBombVis":0.,"sNonBombVis":0.,"sVis":0.,
                      "sbbVis":0.,"sflyVisits":0.,"mVisRate":0.}}
        ]
        z=g.count_summary(rows,{"synthetic":True})
        self.assertEqual(z["guild_count_additivity"]["sBomb_plus_sNonBomb_equals_sVis"],2)
        self.assertEqual(z["guild_count_additivity"]["plants_with_defined_two_guild_share"],1)
        self.assertFalse(z["original_seed_values_accessed"])
        self.assertFalse(z["visitor_seed_predictive_model_fitted"])
    def test_inconsistent_original_components_are_counted_not_fixed(self):
        rows=[{"week":"3","array":"3","treat":"D",
               "guild":{"sBombVis":2.,"sNonBombVis":4.,"sVis":9.,
                        "sbbVis":0.,"sflyVisits":0.,"mVisRate":1.5}}]
        x=g.count_summary(rows,{})
        self.assertEqual(x["guild_count_additivity"]["sBomb_plus_sNonBomb_differs_from_sVis"],1)
        self.assertEqual(x["guild_count_additivity"]["sbb_plus_sfly_differs_from_nonbomb"],1)
    def test_present_visit_rate_not_conflated_with_visit_count(self):
        rows=[{"week":"4","array":"1","treat":"D",
               "guild":{"sBombVis":1.,"sNonBombVis":0.,"sVis":1.,
                        "sbbVis":0.,"sflyVisits":0.,"mVisRate":.005}}]
        z=g.count_summary(rows,{})
        self.assertEqual(z["source_count_descriptives"]["mVisRate"]["sum"],.005)
        self.assertEqual(z["source_count_descriptives"]["sVis"]["sum"],1.0)
    def test_bad_source_guild_cell_not_imputed_as_zero(self):
        rows=[{"week":"1","array":"1","treat":"A",
               "guild":{"sBombVis":None,"sNonBombVis":2.,"sVis":2.,
                        "sbbVis":None,"sflyVisits":0.,"mVisRate":.4}}]
        z=g.count_summary(rows,{})
        self.assertEqual(z["column_status_counts"]["sBombVis"]["MISSING"],1)
        self.assertEqual(z["by_original_week"]["1"]["bee_sum"],0)
        self.assertFalse(z["source_guild_predictor_admitted_without_new_protocol"])
    def test_original_115_vs_105_not_new_study(self):
        self.assertEqual(g.registry()["new_original_biological_studies"],0)
if __name__=="__main__":unittest.main()
