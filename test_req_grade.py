# Tests for the frozen requiem-2d-watch grader. Apache-2.0. Hand-traced values in comments.
import unittest

import req_grade as G

VISITS_2026 = [61194.87, 61223.39, 61250.74, 61285.65, 61356.42]


def ctrl_ok():
    return {"public": True,
            "images": [{"name": n, "snr": 20.0, "offset_arcsec": 0.1} for n in ("SN1", "SN2", "SN3")],
            "search": {"public": True, "coverage": True, "search_max_snr": 1.0,
                       "control_max_snr": 3.0, "inj_snr": 9.0}}


def ep(mjd, s=1.0, ctrl=3.0, inj=9.0, public=True, label=None):
    return {"label": label or str(mjd), "mjd": mjd, "public": public, "coverage": True,
            "search_max_snr": s, "control_max_snr": ctrl, "inj_snr": inj}


class TestGeometry(unittest.TestCase):
    def test_search_center(self):
        c = G.search_center()
        self.assertAlmostEqual(c["x"], -4.556, places=6)
        self.assertAlmostEqual(c["y"], 6.157, places=6)
        # 4.556"/3600/cos(21.9254791 deg = 0.9276701) = 0.00136423 deg east of the BCG
        self.assertAlmostEqual(c["ra"], 24.5170674, places=5)
        self.assertAlmostEqual(c["dec"], -21.9237688, places=6)

    def test_sign_convention_matches_rodney(self):
        # Rodney+2021 SN4 lies ~5.3" E, 7.0" N of the BCG -> x negative (east), as in Suyu Table 6.
        x, y = G.radec_to_offset(G.RODNEY_SN4["ra"], G.RODNEY_SN4["dec"])
        self.assertAlmostEqual(x, -5.3, places=1)
        self.assertAlmostEqual(y, 7.0, places=1)

    def test_round_trip(self):
        ra, dec = G.offset_to_radec(-4.2, 5.9)
        x, y = G.radec_to_offset(ra, dec)
        self.assertAlmostEqual(x, -4.2, places=9)
        self.assertAlmostEqual(y, 5.9, places=9)


class TestStatus(unittest.TestCase):
    def test_statuses(self):
        self.assertEqual(G.epoch_status({"public": False}), "NO_DATA")
        self.assertEqual(G.epoch_status({"public": True, "coverage": False}), "NO_COVERAGE")
        self.assertEqual(G.epoch_status(ep(1, s=6.0, ctrl=4.0)), "CANDIDATE")
        self.assertEqual(G.epoch_status(ep(1, s=6.0, ctrl=7.0)), "AMBIGUOUS")
        self.assertEqual(G.epoch_status(ep(1, s=2.0, inj=5.0)), "NOT_DETECTED")
        self.assertEqual(G.epoch_status(ep(1, s=2.0, inj=4.9)), "INSENSITIVE")


class TestWindows(unittest.TestCase):
    def test_merge_five_visits(self):
        eps = [dict(ep(t), status="NOT_DETECTED") for t in VISITS_2026]
        E = G.excluded_peak_dates(eps)
        self.assertEqual(len(E), 1)
        self.assertAlmostEqual(E[0][0], 61134.87, places=6)
        self.assertAlmostEqual(E[0][1], 61386.42, places=6)

    def test_gravity_and_glafic_median(self):
        E = [[61134.87, 61386.42]]
        grav = G.EXTRA_MODELS[0]
        ex = G.h0_exclusions(grav, E)
        # t(72.0) = 61381.58 in, t(71.9) = 61386.86 out; t(77.0) = 61135.24 in, t(77.1) = 61130.64 out
        self.assertEqual(ex["median"], [[72.0, 77.0]])
        # +-1 sigma (-67/+72 d scaled by 70/H0) plus 20 d must sit inside E: 73.7 .. 75.2
        self.assertEqual(ex["one_sigma_plus_20d"], [[73.7, 75.2]])
        self.assertEqual(ex["one_sigma_plus_20d_plus_shape"], [])
        glafic = [m for m in G.MODELS if m["name"] == "glafic"][0]
        self.assertEqual(G.h0_exclusions(glafic, E)["median"], [[68.4, 73.2]])


class TestGrade(unittest.TestCase):
    def test_ungradable(self):
        c = ctrl_ok()
        c["images"][2]["snr"] = 4.0
        r = G.grade({"control": c, "epochs": [ep(t) for t in VISITS_2026]})
        self.assertEqual(r["outcome"], "UNGRADABLE")

    def test_not_yet(self):
        eps = [ep(60989.62)] + [ep(t, public=False) for t in VISITS_2026]
        r = G.grade({"control": ctrl_ok(), "epochs": eps})
        self.assertEqual(r["outcome"], "NOT_YET")
        # 2025-11-09 alone: Gravity.jl H0 79.6 .. 81.7 excluded
        self.assertEqual(r["models"]["Gravity.jl SPEMD"]["median"], [[79.6, 81.7]])

    def test_not_seen_final(self):
        eps = [ep(60989.62)] + [ep(t) for t in VISITS_2026]
        r = G.grade({"control": ctrl_ok(), "epochs": eps})
        self.assertEqual(r["outcome"], "NOT_SEEN")
        self.assertEqual(r["stage"], "FINAL")
        self.assertTrue(r["models"]["Gravity.jl SPEMD"]["shoes_73_excluded_median"])
        self.assertTrue(r["models"]["glafic"]["shoes_73_excluded_median"])
        self.assertFalse(r["models"]["glafic"]["planck_67p4_excluded_median"])
        self.assertEqual(r["headline"]["primary_models"], 10)

    def test_interim(self):
        eps = [ep(t) for t in VISITS_2026[:2]] + [ep(t, public=False) for t in VISITS_2026[2:]]
        r = G.grade({"control": ctrl_ok(), "epochs": eps})
        self.assertEqual(r["outcome"], "NOT_SEEN")
        self.assertEqual(r["stage"], "INTERIM")

    def test_candidate(self):
        eps = [ep(t) for t in VISITS_2026[:3]] + [ep(61285.65, s=8.0, ctrl=4.0)]
        r = G.grade({"control": ctrl_ok(), "epochs": eps})
        self.assertEqual(r["outcome"], "CANDIDATE")
        # peak in [61255.65, 61345.65] -> Gravity.jl H0 in [72.69, 74.47]
        self.assertEqual(r["candidate_h0"]["Gravity.jl SPEMD"], [72.69, 74.47])

    def test_control_offset(self):
        c = ctrl_ok()
        c["images"][0]["offset_arcsec"] = 0.5
        ok, _ = G.controls_pass(c)
        self.assertFalse(ok)


if __name__ == "__main__":
    unittest.main()
