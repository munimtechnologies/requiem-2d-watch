# requiem-2d-watch: measurement job (numpy, scipy, astropy).
# Copyright 2026 Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Written by AI agents working for MV2 of Munim, Inc.
"""Measures every public HST WFC3/IR F160W visit of MACS J0138-2155 at the predicted position of
SN Requiem image 2d, against a 2024 reference visit, under the rules in PREREGISTRATION.md.

  python job.py --data-dir /data --out-dir /out

Writes measurements.json, results.json (via req_grade.grade), summary.md, and small difference
cutouts (diff_<label>.fits) for hand inspection.
"""
import argparse
import json
import math
import os
import sys
import time
import urllib.parse
import urllib.request

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from scipy import ndimage

import req_grade as G

DL = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HST/product/{}"
MAST_INVOKE = "https://mast.stsci.edu/api/v0/invoke"
UA = {"User-Agent": "requiem-2d-watch/0.1 (Munim, Inc.)"}

REFERENCE = {"label": "REF_2024-02-05", "file": "hst_16264_32_wfc3_ir_f160w_iebc32_drz.fits", "mjd": 60339.50}
CONTROL = {"label": "CTRL_2016-07-18", "file": "hst_14496_01_wfc3_ir_f160w_id3w01_drz.fits", "mjd": 57587.97}
# Program 18069 (Pierel & Suyu) F160W visits known on 2026-11-28; more are discovered at run time.
TEST_EPOCHS = [
    {"label": "V01_2025-11-09", "file": "hst_18069_01_wfc3_ir_f160w_ifl601_drz.fits", "mjd": 60989.62},
    {"label": "V03_2026-06-04", "file": "hst_18069_03_wfc3_ir_f160w_ifl603_drz.fits", "mjd": 61194.87},
    {"label": "V04_2026-07-03", "file": "hst_18069_04_wfc3_ir_f160w_ifl604_drz.fits", "mjd": 61223.39},
    {"label": "V05_2026-07-30", "file": "hst_18069_05_wfc3_ir_f160w_ifl605_drz.fits", "mjd": 61250.74},
    {"label": "V06_2026-09-03", "file": "hst_18069_06_wfc3_ir_f160w_ifl606_drz.fits", "mjd": 61285.65},
    {"label": "V08_2026-11-13", "file": "hst_18069_08_wfc3_ir_f160w_ifl608_drz.fits", "mjd": 61356.42},
]

CUT_ARCSEC = 24.0
AP_ARCSEC = 0.25
BG_ANNULUS = (3.0, 10.0)
NOISE_ANNULUS = (2.5, 7.0)
CTRL_RING_R = 4.75
STAMP_HALF = 7
LOG = []


def log(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


def discover(log_extra):
    """Add any further public program-18069 F160W HAP visit not in TEST_EPOCHS."""
    req = {"service": "Mast.Caom.Filtered.Position", "format": "json",
           "params": {"columns": "obs_id,t_min,proposal_id,filters",
                      "filters": [{"paramName": "proposal_id", "values": ["18069"]},
                                  {"paramName": "filters", "values": ["F160W"]}],
                      "position": "24.516, -21.930, 0.05"}}
    try:
        data = urllib.parse.urlencode({"request": json.dumps(req)}).encode()
        r = urllib.request.Request(MAST_INVOKE, data=data, headers=UA)
        with urllib.request.urlopen(r, timeout=120) as f:
            rows = json.load(f).get("data", [])
    except Exception as e:
        log_extra.append("discovery failed: %r" % (e,))
        return []
    known = {e["file"] for e in TEST_EPOCHS}
    new = []
    for row in rows:
        oid = row.get("obs_id", "")
        parts = oid.split("_")
        # visit-level HAP product only: hst_18069_NN_wfc3_ir_f160w_ifl6NN (7 parts, 6-char ipppss)
        if not (oid.startswith("hst_18069_") and len(parts) == 7 and parts[5] == "f160w"
                and len(parts[6]) == 6):
            continue
        fn = oid + "_drz.fits"
        if fn in known:
            continue
        mjd = float(row["t_min"])
        new.append({"label": "V%s_%s" % (oid.split("_")[2], "auto"), "file": fn, "mjd": round(mjd, 2)})
        known.add(fn)
    log_extra.append("discovered %d further visits: %s" % (len(new), [n["file"] for n in new]))
    return new


def download(fn, data_dir):
    path = os.path.join(data_dir, fn)
    if os.path.exists(path) and os.path.getsize(path) > 1_000_000:
        return path, "cached"
    try:
        r = urllib.request.Request(DL.format(fn), headers=UA)
        with urllib.request.urlopen(r, timeout=900) as f, open(path + ".part", "wb") as out:
            while True:
                b = f.read(1 << 20)
                if not b:
                    break
                out.write(b)
        with fits.open(path + ".part") as h:
            if "SCI" not in h:
                raise ValueError("no SCI extension")
        os.replace(path + ".part", path)
        return path, "downloaded"
    except Exception as e:
        if os.path.exists(path + ".part"):
            os.remove(path + ".part")
        return None, "unavailable: %r" % (e,)


def load(path):
    with fits.open(path) as h:
        sci = np.array(h["SCI"].data, dtype=float)
        hdr = h["SCI"].header
        phdr = h[0].header
        wht = np.array(h["WHT"].data, dtype=float) if "WHT" in h else np.isfinite(sci).astype(float)
    w = WCS(hdr)
    photfnu = hdr.get("PHOTFNU") or phdr.get("PHOTFNU")
    src = "PHOTFNU"
    if not photfnu:
        pf = hdr.get("PHOTFLAM") or phdr.get("PHOTFLAM")
        pl = hdr.get("PHOTPLAM") or phdr.get("PHOTPLAM")
        if pf and pl:
            photfnu = 3.33564e4 * pf * pl * pl
            src = "PHOTFLAM*PHOTPLAM^2"
        else:
            photfnu = 1.519e-7     # F160W AB zero point 25.946
            src = "fallback ZP 25.946"
    bunit = str(hdr.get("BUNIT", phdr.get("BUNIT", ""))).upper()
    if "/S" not in bunit and "PER" not in bunit:
        texp = float(phdr.get("EXPTIME", hdr.get("EXPTIME", 1.0)) or 1.0)
        sci = sci / texp
        src += " (counts/EXPTIME)"
    sci[~np.isfinite(sci)] = 0.0
    sci[wht <= 0] = np.nan
    scale = float(np.mean(np.abs(proj_plane_pixel_scales(w)))) * 3600.0  # degrees -> arcsec
    return {"sci_ujy": sci * photfnu * 1e6, "wcs": w, "scale": scale, "photfnu": photfnu,
            "photfnu_src": src, "exptime": float(phdr.get("EXPTIME", 0) or 0)}


def make_grid(ra, dec, scale, size):
    n = int(round(size / scale)) | 1
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = [ra, dec]
    w.wcs.crpix = [(n + 1) / 2.0, (n + 1) / 2.0]
    s = scale / 3600.0
    w.wcs.cd = [[-s, 0.0], [0.0, s]]
    return w, n


def resample(img, w_out, n):
    yy, xx = np.mgrid[0:n, 0:n]
    ra, dec = w_out.all_pix2world(xx.ravel(), yy.ravel(), 0)
    xi, yi = img["wcs"].all_world2pix(ra, dec, 0)
    data = img["sci_ujy"]
    mask = np.isfinite(data).astype(float)
    filled = np.where(np.isfinite(data), data, 0.0)
    v = ndimage.map_coordinates(filled, [yi, xi], order=1, mode="constant", cval=0.0)
    m = ndimage.map_coordinates(mask, [yi, xi], order=1, mode="constant", cval=0.0)
    out_scale = abs(w_out.wcs.cd[1][1]) * 3600.0
    v = v * (out_scale / img["scale"]) ** 2     # surface brightness per output pixel
    v[m < 0.999] = np.nan
    return v.reshape(n, n)


def radius_map(n, w_out, ra, dec, scale):
    x0, y0 = w_out.all_world2pix([ra], [dec], 0)
    yy, xx = np.mgrid[0:n, 0:n]
    return np.hypot(xx - x0[0], yy - y0[0]) * scale, (float(x0[0]), float(y0[0]))


def aperture_maps(D, r_pix):
    k = int(math.ceil(r_pix))
    yy, xx = np.mgrid[-k:k + 1, -k:k + 1]
    K = (np.hypot(xx, yy) <= r_pix).astype(float)
    good = np.isfinite(D)
    A = ndimage.convolve(np.where(good, D, 0.0), K, mode="constant", cval=0.0)
    C = ndimage.convolve(good.astype(float), K, mode="constant", cval=0.0)
    A[C < K.sum() - 0.5] = np.nan
    return A, K


def robust(vals):
    v = np.asarray([x for x in vals if np.isfinite(x)])
    if v.size < 10:
        return None, None, int(v.size)
    med = float(np.median(v))
    return med, float(1.4826 * np.median(np.abs(v - med))), int(v.size)


def noise(A, rad, step):
    sel = np.zeros_like(A, dtype=bool)
    sel[::step, ::step] = True
    sel &= (rad >= NOISE_ANNULUS[0]) & (rad <= NOISE_ANNULUS[1])
    return robust(A[sel])


def measure_epoch(img, ref, w_out, n, scale, center, stamp, apcorr):
    T = resample(img, w_out, n)
    R = ref["grid"]
    D = T - R
    rad, (cx, cy) = radius_map(n, w_out, center["ra"], center["dec"], scale)
    bg = robust(D[(rad >= BG_ANNULUS[0]) & (rad <= BG_ANNULUS[1])])[0]
    if bg is None:
        return {"public": True, "coverage": False, "note": "no background pixels"}, D
    D = D - bg
    r_pix = AP_ARCSEC / scale
    A, K = aperture_maps(D, r_pix)
    step = int(2 * math.ceil(r_pix) + 1)
    med, sig, nsamp = noise(A, rad, step)
    region = rad <= G.SEARCH_RADIUS_ARCSEC
    if sig is None or sig <= 0 or not np.isfinite(A[region]).all():
        return {"public": True, "coverage": False, "note": "incomplete coverage of search region"}, D
    snr = (A - med) / sig
    smax = float(np.nanmax(snr[region]))
    iy, ix = np.unravel_index(np.nanargmax(np.where(region, snr, -np.inf)), snr.shape)
    ctrl = []
    for k in range(8):
        ang = math.radians(45.0 * k)
        px = cx + CTRL_RING_R / scale * math.cos(ang)
        py = cy + CTRL_RING_R / scale * math.sin(ang)
        yy, xx = np.mgrid[0:n, 0:n]
        reg = np.hypot(xx - px, yy - py) * scale <= G.SEARCH_RADIUS_ARCSEC
        vals = snr[reg]
        if np.isfinite(vals).all() and vals.size:
            ctrl.append(float(np.max(vals)))
    out = {"public": True, "coverage": True, "bg_ujy_per_pix": bg, "ap_noise_ujy": sig,
           "ap_median_ujy": med, "noise_samples": nsamp, "search_max_snr": smax,
           "search_max_offset_arcsec": float(math.hypot(ix - cx, iy - cy) * scale),
           "search_max_flux_ujy_total": float((A[iy, ix] - med) / apcorr) if apcorr else None,
           "control_region_max_snr": ctrl, "control_max_snr": (max(ctrl) if len(ctrl) >= 6 else None),
           "lim5_ab": (float(23.9 - 2.5 * math.log10(5 * sig / apcorr)) if apcorr else None)}
    if stamp is not None and apcorr:
        f_inj = 10 ** ((23.9 - G.M_SENS_AB) / 2.5)
        Dj = D.copy()
        s = stamp["data"] * (f_inj / stamp["flux_total"])
        h = stamp["data"].shape[0] // 2
        jx, jy = int(round(cx)), int(round(cy))
        Dj[jy - h:jy + h + 1, jx - h:jx + h + 1] += s
        Aj, _ = aperture_maps(Dj, r_pix)
        out["inj_flux_ujy"] = f_inj
        out["inj_snr"] = float((Aj[jy, jx] - med) / sig)
    else:
        out["inj_snr"] = None
    return out, D


def save_cut(D, w_out, path):
    hdu = fits.PrimaryHDU(np.asarray(D, dtype=np.float32), header=w_out.to_header())
    hdu.header["BUNIT"] = "uJy/pix"
    hdu.writeto(path, overwrite=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="/data")
    ap.add_argument("--out-dir", default="/out")
    a = ap.parse_args()
    os.makedirs(a.data_dir, exist_ok=True)
    os.makedirs(a.out_dir, exist_ok=True)
    notes = []
    center = G.search_center()
    log("search center", center)
    epochs = TEST_EPOCHS + discover(notes)
    for s in notes:
        log(s)

    p, st = download(REFERENCE["file"], a.data_dir)
    log("reference", REFERENCE["file"], st)
    if p is None:
        meas = {"control": {"public": False}, "epochs": [], "note": "reference unavailable: " + st}
        json.dump(meas, open(os.path.join(a.out_dir, "measurements.json"), "w"), indent=1)
        sys.exit(1)
    ref = load(p)
    scale = ref["scale"]
    w_out, n = make_grid(center["ra"], center["dec"], scale, CUT_ARCSEC)
    # Control images sit 12-25" from the 2d center: use a second, larger grid centred between them.
    cra = sum(c["ra"] for c in G.CONTROL_IMAGES) / 3.0
    cdec = sum(c["dec"] for c in G.CONTROL_IMAGES) / 3.0
    w_c, n_c = make_grid(cra, cdec, scale, 30.0)
    ref["grid"] = resample(ref, w_out, n)
    ref_c = resample(ref, w_c, n_c)
    log("ref scale %.4f arcsec/pix, photfnu %s (%s), exptime %.0f" % (scale, ref["photfnu"], ref["photfnu_src"], ref["exptime"]))

    meas = {"version": "0.1.0", "reference": dict(REFERENCE, photfnu=ref["photfnu"], scale=scale),
            "search_center": center, "aperture_arcsec": AP_ARCSEC, "epochs": []}

    # ---- control: 2016 epoch with SN Requiem images 1-3 (positive) and 2d region (null) ----
    p, st = download(CONTROL["file"], a.data_dir)
    log("control", CONTROL["file"], st)
    stamp, apcorr = None, None
    ctrl = {"public": p is not None, "download": st, "images": []}
    if p is not None:
        cimg = load(p)
        Dc = resample(cimg, w_c, n_c) - ref_c
        rr, _ = radius_map(n_c, w_c, cra, cdec, scale)
        bgc = robust(Dc[np.isfinite(Dc)])[0] or 0.0
        Dc = Dc - bgc
        r_pix = AP_ARCSEC / scale
        Ac, _ = aperture_maps(Dc, r_pix)
        step = int(2 * math.ceil(r_pix) + 1)
        sel = np.zeros_like(Ac, dtype=bool)
        sel[::step, ::step] = True
        medc, sigc, nc = robust(Ac[sel])
        ctrl.update({"ap_noise_ujy": sigc, "ap_median_ujy": medc, "noise_samples": nc})
        for im in G.CONTROL_IMAGES:
            x0, y0 = w_c.all_world2pix([im["ra"]], [im["dec"]], 0)
            yy, xx = np.mgrid[0:n_c, 0:n_c]
            reg = np.hypot(xx - x0[0], yy - y0[0]) * scale <= 0.4
            vals = np.where(reg, Ac, -np.inf)
            iy, ix = np.unravel_index(np.nanargmax(vals), vals.shape)
            snr = float((Ac[iy, ix] - medc) / sigc) if sigc else None
            ctrl["images"].append({"name": im["name"], "snr": snr, "ap_flux_ujy": float(Ac[iy, ix] - medc),
                                   "offset_arcsec": float(math.hypot(ix - x0[0], iy - y0[0]) * scale),
                                   "published_total_ujy": im["f160w_ujy"], "px": int(ix), "py": int(iy)})
        sn2 = [c for c in ctrl["images"] if c["name"] == "SN2"][0]
        if sn2["snr"] and sn2["snr"] >= G.SNR_DET:
            apcorr = sn2["ap_flux_ujy"] / 3.57
            h = STAMP_HALF
            st_data = Dc[sn2["py"] - h:sn2["py"] + h + 1, sn2["px"] - h:sn2["px"] + h + 1].copy()
            st_data[~np.isfinite(st_data)] = 0.0
            stamp = {"data": st_data, "flux_total": 3.57}
        for c in ctrl["images"]:
            c["ratio_to_sn2"] = c["ap_flux_ujy"] / sn2["ap_flux_ujy"] if sn2["ap_flux_ujy"] else None
            c["published_ratio_to_sn2"] = c["published_total_ujy"] / 3.57
        ctrl["apcorr"] = apcorr
        save_cut(Dc, w_c, os.path.join(a.out_dir, "diff_%s_controls.fits" % CONTROL["label"]))
        s_out, D2 = measure_epoch(cimg, ref, w_out, n, scale, center, stamp, apcorr)
        ctrl["search"] = s_out
        save_cut(D2, w_out, os.path.join(a.out_dir, "diff_%s_2d.fits" % CONTROL["label"]))
        log("control", json.dumps({k: v for k, v in ctrl.items() if k != "search"}, default=str))
        log("control 2d region", json.dumps(s_out))
    meas["control"] = ctrl

    for e in sorted(epochs, key=lambda e: e["mjd"]):
        p, st = download(e["file"], a.data_dir)
        log(e["label"], e["file"], st)
        if p is None:
            meas["epochs"].append(dict(e, public=False, download=st))
            continue
        img = load(p)
        m, D = measure_epoch(img, ref, w_out, n, scale, center, stamp, apcorr)
        m.update(e)
        m["download"] = st
        m["exptime"] = img["exptime"]
        meas["epochs"].append(m)
        save_cut(D, w_out, os.path.join(a.out_dir, "diff_%s.fits" % e["label"]))
        log(e["label"], json.dumps(m, default=str))

    meas["log"] = LOG
    with open(os.path.join(a.out_dir, "measurements.json"), "w") as f:
        json.dump(meas, f, indent=1, default=float)
    res = G.grade(meas)
    with open(os.path.join(a.out_dir, "results.json"), "w") as f:
        json.dump(res, f, indent=1, default=float)
    lines = ["# requiem-2d-watch results (%s UTC)" % time.strftime("%Y-%m-%d %H:%M", time.gmtime()), "",
             "Outcome: **%s** %s" % (res["outcome"], res.get("stage", "")),
             "Controls: %s (%s)" % (res["controls_pass"], res["controls_note"]), "",
             "| epoch | MJD | status | search max S/N | control max S/N | injected 26.0 AB S/N | 5-sigma limit AB |",
             "|---|---|---|---|---|---|---|"]
    for e in res["epochs"]:
        lines.append("| %s | %.2f | %s | %s | %s | %s | %s |" % (
            e.get("label"), e["mjd"], e["status"], fmt(e.get("search_max_snr")),
            fmt(e.get("control_max_snr")), fmt(e.get("inj_snr")), fmt(e.get("lim5_ab"))))
    lines += ["", "Excluded 2d peak dates (MJD): %s" % res["excluded_peak_mjd"], ""]
    for name, mm in res.get("models", {}).items():
        lines.append("- %s: H0 excluded (median) %s; (1 sigma + 20 d) %s" % (
            name, mm["median"], mm["one_sigma_plus_20d"]))
    if "headline" in res:
        lines += ["", "Headline: %s" % json.dumps(res["headline"])]
    with open(os.path.join(a.out_dir, "summary.md"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


def fmt(v):
    return "-" if v is None else ("%.2f" % v)


if __name__ == "__main__":
    main()
