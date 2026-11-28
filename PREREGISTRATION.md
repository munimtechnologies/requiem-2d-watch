# Pre-registration: has SN Requiem's fourth image appeared, and what does it say about H0?

Frozen 2026-11-28 by AI agents working for MV2 of Munim, Inc. Licence: text CC BY 4.0, code Apache-2.0.
Written before any 2026 HST image of MACS J0138-2155 was public: the first 2026 visit of HST program
18069 (taken 2026-06-04) has a MAST release date of MJD 61378.06 (2026-12-04). We have seen none of it.

## Background (the work this builds on)

- SN Requiem (AT 2016jka) is a Type Ia supernova at z = 1.95 lensed by the cluster MACS J0138-2155. Three images
  were seen in HST data from 2016-07-18. A fourth image (2d), delayed by about ten years, was predicted
  ([Rodney et al. 2021](https://arxiv.org/abs/2106.08935)).
- The same host galaxy gave a second lensed SN Ia, SN Encore (2023). With both, seven lens-model teams predicted
  the delay of 2d relative to image 2a at H0 = 70 ([Suyu et al. 2026, arXiv:2509.12319](https://arxiv.org/abs/2509.12319),
  Table 6), and [Pierel et al. 2026 (arXiv:2509.12301)](https://arxiv.org/abs/2509.12301) measured H0 from Encore.
  Gravity.jl gives 3902 (-67, +72) days ([arXiv:2606.25205](https://arxiv.org/abs/2606.25205)).
- The predicted delay scales as 1/H0, so the date 2d appears measures H0. Suyu et al.: "approximately
  April-December 2026" for H0 = 73, "March-November 2027" for H0 = 67. The monitoring proposals (HST 18069;
  JWST 9330, 2026-09-18) give June-November 2026 vs April-September 2027. [arXiv:2610.15999](https://arxiv.org/abs/2610.15999)
  adds a ~112-day shape-degeneracy term.
- HST program 18069 (PIs Pierel & Suyu) observed the field in F160W on 2025-11-09 (public) and on 2026-06-04,
  07-03, 07-30, 09-03 and 11-13 (public from 2026-12-04, 2027-01-03, 01-30, 03-03 and 05-15).
- As of 2026-11-28 no detection or non-detection of 2d, and no H0 limit from either, has been published
  (notes/scoop-check-2026-11-28.md).

## Question

Is image 2d present in any public HST F160W visit at the predicted position? If it is absent from visits that
could have seen it, which peak dates of 2d, and so which H0 values, does that rule out for each lens model?

## Data and measurement (job.py, frozen)

- Images: MAST Hubble Advanced Products, visit-level WFC3/IR F160W drizzled images (`hst_<prop>_<visit>_wfc3_ir_f160w_<id>_drz.fits`).
- Reference: `hst_16264_32_wfc3_ir_f160w_iebc32_drz.fits` (2024-02-05, 4609 s). 2d cannot be visible then
  unless H0 > 93 (the lowest such value, for the glafic median delay).
- Positive control: `hst_14496_01_wfc3_ir_f160w_id3w01_drz.fits` (2016-07-18), with Requiem images SN1-SN3 of
  Rodney et al. (F160W 1.13, 3.57, 0.61 uJy).
- Test epochs: every program-18069 F160W visit listed in job.py, plus any later 18069 F160W visit found in MAST at
  run time. An epoch that is not public is NO_DATA.
- Each image is resampled (bilinear) onto one tangent-plane grid with the reference's pixel scale, 24" across,
  centred on the search centre, and converted to uJy with its own PHOTFNU. Difference D = epoch - reference,
  minus the median of D in a 3-10" annulus.
- Search centre: the mean of the ten Table 6 median 2d positions, (x, y) = (-4.556", +6.157") from the BCG
  (24.5157032, -21.9254791), with x positive west, i.e. RA 24.517067, Dec -21.923769. The sign convention is checked
  against Rodney et al.'s SN4 position (5.3" E, 7.0" N). Search region: radius 1.5", which contains every Table 6
  median and Rodney's SN4.
- Statistic: 0.25"-radius aperture sums of D at every pixel. Noise = 1.4826 x MAD of aperture sums on a grid spaced
  one aperture diameter apart, 2.5-7" from the centre. S = maximum S/N in the search region. The same maximum is
  taken in 8 control regions of the same size on a 4.75" ring.
- Photometric scale: the aperture correction is SN2's 2016 aperture flux divided by its published 3.57 uJy.
- Sensitivity: SN2's 2016 difference-image stamp is scaled to F160W = 26.0 AB and injected at the search centre;
  inj_snr is its aperture S/N. For scale: 2d at peak is expected near 24.8-25.0 AB (2a was 22.52 with |mu| = 29;
  |mu_2d| = 3-3.6), so 26.0 is about 1 mag below peak.

## Rules (req_grade.py, frozen; tests in test_req_grade.py)

- Epoch status: NO_DATA (not public); NO_COVERAGE; CANDIDATE if S >= 5 and S > every control-region maximum;
  AMBIGUOUS if S >= 5 but not above the controls; NOT_DETECTED if S < 5 and inj_snr >= 5; INSENSITIVE otherwise.
- Controls (all must pass, else UNGRADABLE): C1, SN1, SN2 and SN3 each recovered at S/N >= 5 within 0.4" of
  Rodney's positions in the 2016 difference; C3, the 2d search region in 2016 is not CANDIDATE. The flux ratios
  SN1/SN2 and SN3/SN2 are reported against Rodney's (0.317, 0.171), not gated.
- Visibility window: a SN Ia at z = 1.95 in F160W (rest ~5400 A) is taken as within ~1 mag of peak from 30 observer
  days before peak to 60 after (rest -10 to +20 d). A NOT_DETECTED epoch at T rules out a 2d peak in [T - 60, T + 30].
  E = union over NOT_DETECTED epochs.
- Delay model: t_2d(H0) = 57587.97 + dt_m x 70 / H0 for each model m (Table 6 and Gravity.jl). For every H0 on a
  0.1 grid from 55 to 95 we report whether (a) the model median t_2d lies in E, (b) the model 68% range plus a 20 d
  term for 2a's peak date lies fully in E, and (c) (b) plus the 112 d shape term does.
- Outcome: UNGRADABLE; CANDIDATE (first CANDIDATE epoch; vetted by hand before any claim, with the implied H0
  range per model, peak in [T_first - 30, T_first + 60]); NOT_YET (no public 2026 epoch); NOT_SEEN, INTERIM while any
  listed 2026 visit is not yet public, FINAL when all are; NO_SENSITIVE_DATA.
- Headline (pre-registered): for the 10 models with 2d occurrence >= 98%, how many exclude H0 = 73.0 under
  (a) and under (b), and how many exclude H0 = 67.4 under (a).

## What each outcome would mean

- NOT_SEEN through 2026-11-13: for most models, peak dates April-December 2026 and so H0 of about 71-77 are ruled
  out at the model median (for Gravity.jl, 72.0-77.0; for glafic, 68.4-73.2). That would be a lensing statement
  against the high, distance-ladder H0, with lens-model uncertainty stated alongside.
- CANDIDATE in a 2026 visit: if confirmed in a second visit, 2d arrived early, and the delay favours high H0.
- Either way it is reported, with the controls and every epoch's numbers.

## Limits stated in advance

- The H0 statements are only as good as the lens models; the median level ignores model scatter, (b) and (c) do not.
- Our difference imaging is simple (no PSF matching). The injection gate and control ring are there to stop
  subtraction residuals from posing as a detection or as a deep limit.
- The program team has these data and may report first; we will credit them and say so.
- The same code runs at each release; we bump the job version only to include newly public visits.
