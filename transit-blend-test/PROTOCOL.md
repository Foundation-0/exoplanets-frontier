# Protocol: does TIC 224279805 dim, or a star next to it?

Written and committed on 1 January 2027, before any pixel or light curve used here was read. What was already known is
listed at the end.

## Question

TIC 224279805 (Tmag 12.15) shows a dip of about 0.7% every 22.984 days. Two explanations make different predictions.

- **H-transit.** Something crosses TIC 224279805 itself. The light that goes missing is centred on that star. The dip has the
  same depth in every aperture once other stars' light is removed.
- **H-blend.** Another star dims, and its light falls in the same TESS pixels. Then the missing light is centred on that
  star. It must also be bright enough: a dip whose ingress is short cannot be a deep eclipse that was diluted.

A blend with a star that Gaia does not resolve makes the same predictions as H-transit at TESS resolution. This protocol
cannot reject that case. It says so, and gives the observation that can.

**Timing alone cannot separate the hypotheses.** An eclipsing binary next door keeps time as well as a planet does.

## Data

- TESS full-frame image cubes, MAST public S3 bucket, 13 by 13 pixels, 0.6 days either side of each predicted dip.
- Gaia DR3 positions and magnitudes, MAST's public copy.
- SPOC 2-minute light curves of sectors 29 and 69, as a check by a different reduction of the same telescope.

All seven dips of TIC 224279805 that fall in TESS data up to sector 110 are used: sectors 2, 29, 69, 96, 103, 105, 106.

## Controls

Both were chosen by rule from the ExoFOP table of 21 December 2026 frozen in pull request 15, before their pixels were read.
Rule: depth 4000 to 13000 ppm and Tmag 11 to 13.2, then the smallest distance in (ln period, ln depth, magnitude).

- **Matched control**: TOI-4994.01 = TIC 277128619, a confirmed planet. Period 21.49 d, depth 5960 ppm, Tmag 11.95. Expected:
  light lost from the target.
- **Negative control**: TOI-4053.01 = TIC 235684392. Period 21.79 d, depth 12277 ppm, Tmag 13.03. Nearest
  object that ExoFOP retired as a nearby eclipsing binary and whose comment names the star responsible (TIC 235684390).
  Two nearer objects by the distance rule name no star, so they have no answer to check against. The named star is 5.9 arcsec
  away, 0.28 of a pixel. That is harder than the candidate's case.

Seven events each: take the first dip in each sector that is at least 95% covered with no bad-quality frame, sort by
time, take seven evenly spaced. They are in `targets.py`.

## Measurements

1. Times are recomputed for each star: remove the barycentric correction of the CCD centre, add the star's own.
2. Background: a plane through the faintest 40% of pixels, subtracted from each frame.
3. Each pixel gets a straight line in time through the out-of-dip frames.
4. Image of the lost light = mean out of dip minus mean in dip. The same point-spread function that fits the Gaia stars in
   the direct image is fitted to it with free position. The offset is that position minus the fitted position of the target.
5. Dip times: one trapezoid shape for all events, free time and straight line for each. Errors are multiplied by the
   red-noise factor of the residuals.
6. Ephemeris: weighted straight line in cycle number, full covariance. Errors grow by sqrt(chi2/dof) when that exceeds 1.

## Tests and what would falsify each claim

| Test | Passes for H-transit | Falsifies H-transit |
|---|---|---|
| A. Timing holdout: fit sectors 2 to 103, predict 105 and 106 | both within 3 sigma | either beyond 5 sigma |
| B. Position: mean offset over events | within 3 sigma of the target, and every star bright enough is beyond 5 sigma | target beyond 5 sigma and a capable star within 3 |
| C. Depth in 3x3 and 5x5 pixels, corrected for Gaia stars | agree within 3 sigma | differ by more than 5 sigma |
| D. Ingress: limit on the magnitude difference of the true source | no resolved star in 160 arcsec is bright enough | a resolved star is bright enough and B does not exclude it |
| E. Odd and even dips; secondary dip at half phase | agree within 3 sigma; none above 3 sigma | differ by more than 5 sigma |

Anything between the two limits is **undecided**.

**Gate.** Test B counts only if it gets both controls right: the planet within 3 sigma of its star, and the blend closer to
TIC 235684390 than to the target, with the target beyond 3 sigma. If the gate fails, no positional verdict is given.

A star is "bright enough" if a total eclipse of it could make the dip. Test D tightens this with the ingress time, following
Seager & Mallen-Ornelas (2003) and Vanderburg et al. (2019).

## What can be said at the end

The strongest allowed statement is "the resolved-blend hypothesis is rejected". It is never "planet confirmed".

## Known before this was written

- Hawthorn et al. 2024 (MNRAS 528, 1841) found the sector 2 and 29 dips, and say the period was solved with NGTS. Their NGTS
  times were not readable from here.
- This repository reported the dip in sectors 2, 29, 69, 103 and 106, on target to 2 to 5 arcsec, and the sector 106 dip on
  time. eumemic/exoplanets reported similar. So tests B and A for sector 106 are repeats with new code.
- Sector 105 was not reported in either. It is the only event whose outcome is unknown.
- Pull request 15 finds no stellar-mass companion at this period in Gaia DR4 velocities (K = 0.06 +/- 0.78 km/s).

## Amendment 1 (1 January 2027, before any dip was measured)

Checking the files for empty frames showed that SPOC set 287 of 425 frames to zero in sector 96 and 339 of 454 in sector 105,
because of scattered light. In sector 105 that covers the whole dip. The cube timestamps are present, which is why the
coverage count above missed it.

The raw frames (`ffir`) of those sectors are public. Each pixel's raw-to-calibrated map (a gain and an offset) is fitted on
the frames SPOC kept, and applied to the zeroed ones. Rules, fixed now:

- The map is accepted only if, on every second good frame held back from the fit, the background-subtracted 3x3 flux of the
  target has a scatter below 500 ppm around SPOC's own value.
- Sector 106, where SPOC kept every frame, is rebuilt the same way as a check: map fitted outside the dip only.
- If the map is rejected, or the sector 105 dip time has an error above 30 minutes, sector 105 counts as **not testable**, and
  test A rests on sector 106 alone. Sector 106 is not a blind test.

### Outcome of Amendment 1, and the rule that follows

The raw frames cannot be rebuilt either. Across the sector 105 dip the 169 pixels hold 2 to 4 different values, so the
detector was saturated and the star is not in the data. Sector 105 is **not testable**. Nothing was fitted.

Rule for every star: an event is used only if at least 80% of its in-dip frames hold data. That drops sectors 96 and 105
for the candidate and nothing for the controls. Five events remain: sectors 2, 29, 69, 103, 106. Test A becomes: fit
sectors 2, 29, 69 and 103, predict 106.

## Amendment 2 (1 January 2027, after offsets from a faulty version had been seen)

**Not blind.** A first version of step 4 was run, and its offsets were looked at, for all three stars. It was faulty: the
fit to the direct image changed its own weights while it ran, so it never moved from its starting point. It gave the
candidate 11 arcsec in sector 2 and a mean of 2.0 +/- 1.6 arcsec. A first repair was worse, with offsets up to 100 arcsec.
The faults were then found from the direct images and from planted tests, not from the offsets:

- the star image in TESS is lopsided near the corners of a CCD, and a symmetric profile leaves 10 to 50% of the peak behind;
- the negative control's field holds a bright source that Gaia DR3 does not list (TIC 10001446717, Tmag 13.8, 50 arcsec
  from the target, probably a galaxy).

Step 4 is replaced. Stars other than the target are fitted and subtracted from the direct image, with their fluxes free
within 15% of Gaia's (the extra source: free). Then **the direct image and the lost-light image are fitted in the same way**,
with the same profile, pixels (within 3.5 of the target) and weights. If the lost light comes from the target, the two
images are copies of each other and any error in the profile cancels.

Two rules added: an event is used only if its own dip is found at 5 sigma or more (this drops sector 86 of the negative
control, where scattered light leaves bands across the image), and the error of a mean offset is never smaller than the
scatter between events implies (already in the first version).

The limits in the table of tests and the gate are unchanged.
