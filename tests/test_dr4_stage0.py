"""Offline tests for src/dr4_stage0.py (E79): the velocity guard and the crossmatch classification. Synthetic ids."""
import unittest

import pandas as pd

from src import dr4_stage0 as s


IDS = ["1000000000000000001", "1000000000000000002"]


class Guard(unittest.TestCase):
    def test_host_queries_pass(self):
        for q in (s.q_xmatch(IDS), s.q_cone(IDS), s.q_same_id(IDS), s.q_nss(IDS)):
            s.guard_select(q)                       # must not raise

    def test_refuses_velocity_columns(self):
        for col in ("g.radial_velocity", "r.rv_amplitude_robust", "g.vbroad", "g.has_systemic_rv",
                    "s.rv_gspspec_epoch_mean", "x.radial_velocity_sys", "U"):
            with self.assertRaises(SystemExit):
                s.guard_select(f"SELECT g.source_id, {col} FROM gaiadr4.gaia_source AS g")
        with self.assertRaises(SystemExit):
            s.guard_columns(["source_id", "radial_velocity_error"])

    def test_literal_table_names_are_not_columns(self):
        s.guard_select("SELECT source_id, 'LIA' AS solution_type, 'rvs_two_body_orbit' AS nss_table FROM t")

    def test_field_slice_is_not_host_guarded_but_has_no_host_ids(self):
        q = s.q_slice()
        self.assertIn("random_index <", q)
        self.assertNotIn(" IN (", q)


class Classify(unittest.TestCase):
    def _frames(self):
        stars = pd.DataFrame({"sample": ["WASP", "WASP", "EBLM", "EBLM"], "name": ["a", "b", "c", "d"],
                              "dr3": ["11", "12", "13", "14"]})
        xm = pd.DataFrame({
            "dr3_source_id": [11, 12, 13, 13],
            "source_id": [11, 99, 13, 98],
            "angular_distance": [1.0, 2.0, 0.5, 900.0],
            "magnitude_difference": [0.0, 0.01, 0.0, 3.0],
            "probable_match": [True, True, True, False],
            "ra": [1.0, 2.0, 3.0, 3.0001], "non_single_star": [0, 0, 2, 0],
            "astrometry_origin": ["all_source_astrometry"] * 3 + ["all_source_astrometry"],
            "astrometric_params": [95, 95, 95, 31]})
        cone = pd.DataFrame({"dr3_source_id": [11, 12, 13, 13], "source_id": [11, 99, 13, 98],
                             "sep_mas": [3.0, 5.0, 2.0, 900.0], "g_dr3": [10.0] * 4, "g_dr4": [10.0, 10.0, 10.0, 13.0]})
        same = pd.DataFrame({"source_id": [11, 13], "in_gaia_source": [True, True]})
        nss = pd.DataFrame({"source_id": [13], "solution_type": ["SB1"], "nss_table": ["nss_two_body_orbit"]})
        return stars, xm, cone, same, nss

    def test_statuses(self):
        r = s.classify(*self._frames()).set_index("name")
        self.assertEqual(r.loc["a", "status"], "same source_id")
        self.assertEqual(r.loc["b", "status"], "source_id changed")
        self.assertFalse(r.loc["b", "dr3_id_in_dr4"])
        self.assertEqual(r.loc["c", "n_candidates"], 2)
        self.assertEqual(r.loc["c", "n_probable"], 1)
        self.assertEqual(r.loc["c", "status"], "same source_id")
        self.assertTrue(r.loc["c", "nss_any"])
        self.assertEqual(r.loc["c", "nss_tables"], "nss_two_body_orbit")
        self.assertEqual(r.loc["d", "status"], "no match")
        self.assertTrue(r.loc[["a", "b", "c"], "cone_agrees"].all())


# module-level entry points for tests/run_tests.py (it collects test_* functions)
def test_guard_host_queries_pass():
    Guard("test_host_queries_pass").test_host_queries_pass()


def test_guard_refuses_velocity_columns():
    Guard("test_refuses_velocity_columns").test_refuses_velocity_columns()


def test_guard_literal_table_names():
    Guard("test_literal_table_names_are_not_columns").test_literal_table_names_are_not_columns()


def test_field_slice_has_no_host_ids():
    Guard("test_field_slice_is_not_host_guarded_but_has_no_host_ids").test_field_slice_is_not_host_guarded_but_has_no_host_ids()


def test_classify_statuses():
    Classify("test_statuses").test_statuses()


def test_guard_refuses_systemic_velocity_columns():
    for col in ("t.center_of_mass_velocity", "t.center_of_mass_velocity_error", "r.radial_velocity_sys_error"):
        try:
            s.guard_select(f"SELECT t.source_id, {col} FROM gaiadr4.nss_two_body_orbit AS t")
        except SystemExit:
            continue
        raise AssertionError(f"{col} not refused")


def test_slice_b_poe_uses_origin_table_division():
    """E84: parallax_over_error is blank for non-standard origins, so the field rule divides per source."""
    p = {"plx_min": 1.0, "bp_lo": 0.4, "bands": [{"b_lo": 0, "b_hi": 90.0001, "bp_hi": 3.0}]}
    q = s.q_slice_b(p)
    assert "g.parallax_over_error" not in q
    assert "(g.visibility_periods_used > 8 OR g.astrometry_origin <> 'all_source_astrometry')" in q
    for pre in ("g", "na", "nt"):
        assert f"{pre}.parallax / {pre}.parallax_error > 10" in q


if __name__ == "__main__":
    unittest.main()
