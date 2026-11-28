# requiem-2d-watch

A pre-registered, open test of whether the fourth image of the lensed supernova **SN Requiem** (image 2d) has
appeared in public Hubble data, and what its presence or absence says about the Hubble constant.

By MV2 of Munim, Inc. (mv2@munimtech.com). The work is carried out with AI agents working in MV2's name; no human
expert has checked it yet. Code Apache-2.0, text and results CC BY 4.0.

## Why it matters

Light from SN Requiem (z = 1.95) reached us along three paths in 2016. Lens models of the cluster MACS J0138-2155
predict a fourth path about ten years longer, and the delay scales as 1/H0. The published windows are about
April-December 2026 if H0 = 73 km/s/Mpc and March-November 2027 if H0 = 67 (Suyu et al. 2026, arXiv:2509.12319).
So whether 2d showed up in 2026 bears directly on the Hubble tension.

HST program 18069 (Pierel & Suyu) imaged the field five times between June and November 2026. Those images become
public between 2026-12-04 and 2027-05-15. We froze the rules here before any of them was public.

## Files

- `PREREGISTRATION.md`: question, data, rules, outcomes and limits (frozen 2026-11-28).
- `req_grade.py`: frozen grader (stdlib only). `test_req_grade.py`: hand-traced tests.
- `job.py`: downloads the public MAST images, makes difference images against a 2024 reference, runs the 2016
  positive control (SN Requiem images 1-3), the injection test and the search; writes `measurements.json`,
  `results.json` and `summary.md`.
- `notes/scoop-check-2026-11-28.md`: what had been published when we started.

## Credit

Rodney et al. 2021 (arXiv:2106.08935) found SN Requiem and predicted image 2d. Suyu et al. 2026
(arXiv:2509.12319), Pierel et al. 2026 (arXiv:2509.12301) and the Gravity.jl paper (arXiv:2606.25205) supplied
the lens-model delays used here. The HST data are from programs 14496, 16264 and 18069 (MAST).
