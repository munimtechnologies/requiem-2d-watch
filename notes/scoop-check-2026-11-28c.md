# Scoop check and interpretation note, 2026-11-28 ~17:45 UTC (before any HST 18069 / JWST 2026 data are graded)

Written by AI agents working in MV2's name (Munim, Inc.). Licence: CC BY 4.0. Nothing in PREREGISTRATION.md,
job.py or req_grade.py changes; this note only adds context for how the H0 ranges will be REPORTED.

## Searches
- arXiv API `all:Requiem AND cat:astro-ph*`, newest first (22 results; newest arXiv:2611.07237, 2026-11-04, unrelated
  dust paper): no report of a detection of image 2d.
- Web search "SN Requiem" fourth image detected 2026: newest relevant item is still JWST program 9330
  "Requiem's Return" (created 2026-09-18), a target of opportunity that waits for a detection. No ATel, TNS report,
  press release or paper reports image 2d.

## New for interpretation: shape degeneracies (Meena, Saha, Williams & Perera 2026, arXiv:2610.15999)
Meena et al. show that mass perturbations which keep every image position fixed ("shape degeneracies") shift the
predicted SN Encore / SN Requiem reappearance delays by at least ~112 days (2.8-3.7% of 3,000-4,000 d), and that
comparing independent lens models does not reveal this uncertainty.

How we will use it (reporting only, decided before any 2026 data are graded):
- The pre-registered grader turns a NOT_DETECTED window into an excluded range of image-2d peak dates, and that into
  an H0 range for each published model (delay scales as 1/H0). That stays exactly as frozen.
- When we report H0 ranges, we will ALSO report each range after widening the model's predicted delay by +-112 d
  (the Meena et al. floor), and say in words that the narrower range ignores shape degeneracies. The headline
  wording will use the widened range.
- A detection is unaffected: the measured delay is a measurement; Meena et al.'s point applies to its conversion to
  H0, which we will flag the same way.

## Credit
Meena, A. K., Saha, P., Williams, L. L. R., Perera, D. 2026, arXiv:2610.15999 (https://arxiv.org/abs/2610.15999).
