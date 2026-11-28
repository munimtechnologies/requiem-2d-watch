# requiem-2d-watch: frozen grader (stdlib only).
# Copyright 2026 Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Written by AI agents working for MV2 of Munim, Inc.
"""Grades the pre-registered search for SN Requiem's fourth image (2d) in public HST data.

Input: a measurements dict written by job.py (one entry per epoch plus the 2016 control).
Output: per-epoch status, the set of 2d peak dates excluded by non-detections, and for every
published lens model the H0 values whose predicted 2d date falls inside that set.

All rules are fixed in PREREGISTRATION.md (2026-11-28) before any 2026 HST image of the field
was public.
"""
import json
import math
import sys

# ---- frozen constants -------------------------------------------------------------------
BCG_RA, BCG_DEC = 24.5157032, -21.9254791      # Suyu et al. 2026 (arXiv:2509.12319) Table 6 origin
T_2A = 57587.97                                 # HST F160W epoch of image 2a (2016-07-18), Rodney+2021
T_2A_SYS = 20.0                                 # days: 2a observed "close to peak" (Gravity.jl paper)
SHAPE_SYS = 112.0                               # days: shape-degeneracy term, arXiv:2610.15999 (report only)
H0_REF = 70.0                                   # all model delays are quoted at H0 = 70
WIN_BEFORE_PEAK = 30.0                          # 2d counted visible from 30 observer days before peak
WIN_AFTER_PEAK = 60.0                           # ... to 60 observer days after peak (within ~1 mag)
SNR_DET = 5.0                                   # detection / sensitivity threshold
SEARCH_RADIUS_ARCSEC = 1.5
M_SENS_AB = 26.0                                # injected source for the sensitivity gate
H0_GRID = [round(55.0 + 0.1 * i, 1) for i in range(401)]   # 55.0 .. 95.0
H0_SHOES, H0_PLANCK = 73.0, 67.4

# Rodney et al. 2021 (arXiv:2106.08935) Table 1, images seen in 2016, F160W total flux (uJy).
CONTROL_IMAGES = [
    {"name": "SN1", "ra": 24.5151253, "dec": -21.9306659, "f160w_ujy": 1.13, "err": 0.04},
    {"name": "SN2", "ra": 24.5123198, "dec": -21.9297875, "f160w_ujy": 3.57, "err": 0.05},
    {"name": "SN3", "ra": 24.5100753, "dec": -21.9273418, "f160w_ujy": 0.61, "err": 0.04},
]
RODNEY_SN4 = {"ra": 24.5172917, "dec": -21.9235361}   # 01:38:04.15 -21:55:24.73 (2037 +- 2 prediction)

# Suyu et al. 2026 Table 6 (H0 = 70, Om = 0.3): dt(2d,2a) days, -err, +err, x, y (arcsec, +W, +N), occurrence %.
MODELS = [
    {"name": "glafic", "dt": 3711, "lo": 76, "hi": 80, "x": -5.01, "y": 6.72, "occ": 100},
    {"name": "GLEE", "dt": 3867, "lo": 63, "hi": 64, "x": -4.17, "y": 5.64, "occ": 100},
    {"name": "GLEE-baseline", "dt": 3863, "lo": 64, "hi": 64, "x": -4.23, "y": 5.80, "occ": 100},
    {"name": "Lenstool I", "dt": 4516, "lo": 1662, "hi": 1439, "x": -4.20, "y": 5.98, "occ": 16},
    {"name": "Lenstool II", "dt": 3957, "lo": 108, "hi": 135, "x": -4.70, "y": 6.40, "occ": 99.8},
    {"name": "MrMARTIAN", "dt": 3788, "lo": 318, "hi": 49, "x": -4.99, "y": 6.65, "occ": 100},
    {"name": "MrMARTIAN postblind", "dt": 3806, "lo": 40, "hi": 36, "x": -4.97, "y": 6.62, "occ": 100},
    {"name": "WSLAP+", "dt": 4177, "lo": 300, "hi": 300, "x": -4.40, "y": 5.40, "occ": 100},
    {"name": "WSLAP+ postblind", "dt": 3826, "lo": 60, "hi": 60, "x": -4.44, "y": 5.58, "occ": 100},
    {"name": "Zitrin-analytic", "dt": 4111, "lo": 281, "hi": 268, "x": -4.45, "y": 6.78, "occ": 98},
]
# Gravity.jl (arXiv:2606.25205) fixed-cosmology SPEMD model; table/main-text errors (-67, +72). No position.
EXTRA_MODELS = [{"name": "Gravity.jl SPEMD", "dt": 3902, "lo": 67, "hi": 72, "x": None, "y": None, "occ": 100}]


def all_models():
    return MODELS + EXTRA_MODELS


def offset_to_radec(x_arcsec, y_arcsec, ra0=BCG_RA, dec0=BCG_DEC):
    """Tangent-plane offset (x positive WEST, y positive NORTH) to RA/Dec in degrees."""
    ra = ra0 - x_arcsec / 3600.0 / math.cos(math.radians(dec0))
    dec = dec0 + y_arcsec / 3600.0
    return ra, dec


def radec_to_offset(ra, dec, ra0=BCG_RA, dec0=BCG_DEC):
    x = -(ra - ra0) * math.cos(math.radians(dec0)) * 3600.0
    y = (dec - dec0) * 3600.0
    return x, y


def search_center():
    """Mean of the ten Suyu et al. Table 6 median 2d positions."""
    xs = [m["x"] for m in MODELS]
    ys = [m["y"] for m in MODELS]
    x, y = sum(xs) / len(xs), sum(ys) / len(ys)
    ra, dec = offset_to_radec(x, y)
    return {"x": x, "y": y, "ra": ra, "dec": dec}


def epoch_status(m):
    """Frozen mapping from one epoch's measurement to a status."""
    if not m.get("public", False):
        return "NO_DATA"
    if not m.get("coverage", False):
        return "NO_COVERAGE"
    s = m.get("search_max_snr")
    ctrl = m.get("control_max_snr")
    inj = m.get("inj_snr")
    if s is None or inj is None:
        return "NO_COVERAGE"
    if s >= SNR_DET:
        if ctrl is not None and s > ctrl:
            return "CANDIDATE"
        return "AMBIGUOUS"
    if inj >= SNR_DET:
        return "NOT_DETECTED"
    return "INSENSITIVE"


def merge(intervals):
    out = []
    for a, b in sorted(intervals):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def excluded_peak_dates(epochs):
    """Union of [T - 60, T + 30] over sensitive non-detections (2d peak dates ruled out)."""
    iv = [[e["mjd"] - WIN_AFTER_PEAK, e["mjd"] + WIN_BEFORE_PEAK]
          for e in epochs if e.get("status") == "NOT_DETECTED"]
    return merge(iv)


def inside(t, E):
    return any(a <= t <= b for a, b in E)


def range_inside(t0, t1, E):
    return any(a <= t0 and t1 <= b for a, b in E)


def t2d(model, h0):
    return T_2A + model["dt"] * H0_REF / h0


def to_intervals(values):
    """Contiguous runs on the 0.1 grid -> [[lo, hi], ...]."""
    out = []
    for v in values:
        if out and abs(v - out[-1][1] - 0.1) < 1e-6:
            out[-1][1] = v
        else:
            out.append([v, v])
    return out


def h0_exclusions(model, E):
    med, sig, sig_shape = [], [], []
    for h in H0_GRID:
        t = t2d(model, h)
        scale = H0_REF / h
        if inside(t, E):
            med.append(h)
        lo = t - model["lo"] * scale - T_2A_SYS
        hi = t + model["hi"] * scale + T_2A_SYS
        if range_inside(lo, hi, E):
            sig.append(h)
        if range_inside(lo - SHAPE_SYS, hi + SHAPE_SYS, E):
            sig_shape.append(h)
    return {"median": to_intervals(med), "one_sigma_plus_20d": to_intervals(sig),
            "one_sigma_plus_20d_plus_shape": to_intervals(sig_shape)}


def h0_in(intervals, h):
    return any(a - 1e-9 <= h <= b + 1e-9 for a, b in intervals)


def candidate_h0(model, t_first):
    """If 2d is first seen at t_first, its peak lies in [t_first - 30, t_first + 60]."""
    a = t_first - WIN_BEFORE_PEAK
    b = t_first + WIN_AFTER_PEAK
    return [round(H0_REF * model["dt"] / (b - T_2A), 2), round(H0_REF * model["dt"] / (a - T_2A), 2)]


def controls_pass(ctrl):
    """C1: all three 2016 images recovered at >= 5 sigma within 0.4 arcsec; C3: 2016 search region not CANDIDATE."""
    if not ctrl or not ctrl.get("public"):
        return False, "control epoch not available"
    imgs = ctrl.get("images", [])
    if len(imgs) != 3:
        return False, "control images missing"
    for im in imgs:
        if im.get("snr") is None or im["snr"] < SNR_DET:
            return False, "%s not recovered (S/N %s)" % (im.get("name"), im.get("snr"))
        if im.get("offset_arcsec") is None or im["offset_arcsec"] > 0.4:
            return False, "%s offset %s arcsec > 0.4" % (im.get("name"), im.get("offset_arcsec"))
    if epoch_status(ctrl.get("search", {})) == "CANDIDATE":
        return False, "null control failed: a CANDIDATE at the 2d position in 2016"
    return True, "ok"


def grade(meas):
    ok, why = controls_pass(meas.get("control"))
    epochs = []
    for e in meas.get("epochs", []):
        e = dict(e)
        e["status"] = epoch_status(e)
        epochs.append(e)
    E = excluded_peak_dates(epochs)
    tests_2026 = [e for e in epochs if e["mjd"] >= 61041.0]
    res = {"controls_pass": ok, "controls_note": why, "epochs": epochs, "excluded_peak_mjd": E}
    if not ok:
        res["outcome"] = "UNGRADABLE"
        return res
    cands = [e for e in epochs if e["status"] == "CANDIDATE"]
    if cands:
        first = min(cands, key=lambda e: e["mjd"])
        res["outcome"] = "CANDIDATE"
        res["first_candidate"] = {"label": first.get("label"), "mjd": first["mjd"]}
        res["candidate_h0"] = {m["name"]: candidate_h0(m, first["mjd"]) for m in all_models()}
        return res
    sens_2026 = [e for e in tests_2026 if e["status"] == "NOT_DETECTED"]
    if not sens_2026:
        res["outcome"] = "NOT_YET" if any(e["status"] == "NO_DATA" for e in tests_2026) else "NO_SENSITIVE_DATA"
    else:
        last = max(e["mjd"] for e in sens_2026)
        pending = [e for e in tests_2026 if e["status"] == "NO_DATA"]
        res["outcome"] = "NOT_SEEN"
        res["stage"] = "INTERIM" if pending else "FINAL"
        res["last_sensitive_mjd"] = last
    per = {}
    for m in all_models():
        ex = h0_exclusions(m, E)
        per[m["name"]] = {"occurrence_pct": m["occ"], **ex,
                          "shoes_73_excluded_median": h0_in(ex["median"], H0_SHOES),
                          "shoes_73_excluded_1sigma": h0_in(ex["one_sigma_plus_20d"], H0_SHOES),
                          "planck_67p4_excluded_median": h0_in(ex["median"], H0_PLANCK)}
    res["models"] = per
    primary = [m["name"] for m in all_models() if m["occ"] >= 98]
    res["headline"] = {
        "primary_models": len(primary),
        "shoes_73_excluded_median": sum(per[n]["shoes_73_excluded_median"] for n in primary),
        "shoes_73_excluded_1sigma": sum(per[n]["shoes_73_excluded_1sigma"] for n in primary),
        "planck_67p4_excluded_median": sum(per[n]["planck_67p4_excluded_median"] for n in primary),
    }
    return res


def main(argv):
    with open(argv[1]) as f:
        meas = json.load(f)
    res = grade(meas)
    out = argv[2] if len(argv) > 2 else "results.json"
    with open(out, "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps({"outcome": res["outcome"], "controls": res["controls_note"],
                      "excluded_peak_mjd": res["excluded_peak_mjd"],
                      "headline": res.get("headline")}, indent=1))


if __name__ == "__main__":
    main(sys.argv)
