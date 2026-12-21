# Protocol: weighing transiting-planet claims with Gaia DR4, at the period the transits already give

Written and committed on 21 December 2026, before any epoch velocity of a target was analysed. What had been looked
at by then: the archive schema, the format of the velocity files of two stars (TIC hosts of Gaia DR4
6507925182103208960 and 2524040649365516032; first rows printed, nothing fitted), and the abstract of arXiv:2612.18653,
which weighs one TESS object (TIC 317801367) in a similar way. That object is used only as a known answer.

## Question

Gaia DR4 (2 December 2026) publishes the radial velocity of every bright star at every transit of the spectrograph.
For a transit candidate the period P and the transit time T0 are already known. So the velocity signal of whatever
transits has one unknown amplitude and one known phase. Which transit claims does that refute, and which does it
free from the suspicion that a star is transiting?

## Why the test polices itself

For a circular orbit, v(t) = gamma - K sin(2 pi (t - T0)/P), and **K must be positive**: a star whose companion has
just passed in front of it moves towards us. Noise does not know this. The fit also has a cosine term, C, which is
zero for a circular orbit. So the negative tail of K, and both tails of C, measure the false-alarm rate in the same
stars, with the same time sampling.

## Samples

1. `CONF`: transiting planets in the NASA Exoplanet Archive.
2. `TOI`: TESS Objects of Interest, with their TFOPWG disposition.
3. `EUM`: candidates in `eumemic/exoplanets` (`results_public/candidates*.csv`), including the 348 on this repo's
   Platinum and Gold list. Claim C-08 in `CLAIMS.md` names Gaia DR4 as its falsifier.

The same star and period in two samples is one target. Stars go TIC -> Gaia DR2 -> DR3 -> DR4 through the archive's
neighbourhood tables, or DR3 -> DR4 where the planet table gives a DR3 number.

## Fit

- Data: `EPOCH_PARAMETERS_RVS_SINGLE`, rows with `rv_validity_flag` true. At least 8 rows.
- Ephemeris gate: the phase uncertainty at the middle of the Gaia data, from the errors of P and T0, is at most 0.1.
  A missing T0 error is taken as 0.007 d. A missing period error excludes the target.
- Weighted least squares for gamma, K, C. Errors are multiplied by sqrt(max(1, reduced chi-squared)).
- S = K / sigma_K. If the control stars of gate G2 show a scatter of S larger than 1, every sigma is multiplied by it.
- The same fit at 2P, in case the true period is twice the listed one (two alike eclipses). There K may have either sign.

## Gates that must pass before any candidate result is read

- **G1, known masses.** For confirmed companions with published K and an expected S of at least 7, at least 80% are
  recovered with S >= 5, and the weighted mean of (measured K / published K) is within 10% of 1.
- **G2, known small signals.** For confirmed planets with published K < 0.3 km/s: the mean of S is within 0.15 of 0
  after subtracting the expected signal, and the robust scatter of S and of C/sigma_C is reported and used as above.
- **G3, one known star.** TIC 317801367 gives K within 2 sigma of 7.86 +/- 1.32 km/s.

If a gate fails, the failure is the result, and no candidate is called refuted.

## Decisions

Companion mass m2 follows from K, P and the host's catalogue mass, for an edge-on circular orbit. A missing host mass
is marked, and no mass verdict is given.

A **detection** needs all of: S >= 5; S >= 4 with any single velocity left out; |C| <= 0.5 K; and |S| larger than in
at least 98% of 200 fits to the same velocities at wrong periods (P times 1 +/- 5 to 20%) and random T0.

| Verdict | Rule |
|---|---|
| `STAR` | detection, and m2 - 2 sigma > 0.075 Msun |
| `SUBSTELLAR` | detection, and m2 + 2 sigma < 0.075 Msun |
| `STRADDLES` | detection, and neither of the above |
| `BINARY_2P` | no detection at P, and a detection at 2P (same rules, |S| in place of S) |
| `NOT_LOCKED` | a significant signal at P (chi-squared improvement for K and C above 30) that is not a detection |
| `NO_STAR` | none of the above, and K + 3 sigma_K means m2 < 0.075 Msun |
| `PLANET_MASS` | none of the above, and K + 3 sigma_K means m2 < 13 Jupiter masses |
| `UNINFORMATIVE` | the rest |

The number of targets with S <= -5 that pass the same rules mirrored is the measured count of false `STAR`,
`SUBSTELLAR` and `STRADDLES` verdicts. It is reported beside them.

## What a verdict does not say

- `NO_STAR` and `PLANET_MASS` speak about the star that Gaia measured. A fainter eclipsing binary, unresolved or
  beside it, can still cause the dips. They remove one false-positive scenario. They do not validate a planet.
- They assume a circular orbit.
- A `STAR` verdict with the light of a third star in the spectrum gives too low a mass, not too high.

## Neighbours

Every DR4 eclipsing binary (`vari_eclipsing_binary`) within 60 arcsec of a target, other than the target, is
compared with the ephemeris. A match needs: a period ratio of 1/2, 1 or 2 within 0.1%, an eclipse within 0.05 in
phase of the predicted transit (phase of the EB's own orbit, both eclipses allowed), and enough light: EB depth
times flux ratio at least 0.3 times the transit depth. The target itself being such a binary is listed separately.
Chance matches are counted by giving each target the ephemeris of another target, 100 times.

## What would change these results

Changes to this file after its first commit are listed below, with the reason.

### Amendment 1 (21 December 2026, after the first run of the gates and before any candidate verdict was computed)

The first run of the gates, at commit d5b933f, gave: G2 passed (1,117 planets, mean S -0.005, scatter of S 0.98 and of
C 1.00, none beyond 5). **G1 failed** (3 planets, 2 recovered, ratio 0.87 +/- 0.06). **G3 failed** (star absent).
The failures were in the gates, not yet in the method:

- Only three planets in the NASA table are heavy enough for G1. One, HAT-P-2 b, has an eccentricity of 0.52, and G1
  compared its published K with a circular fit.
- TIC 317801367 is neither a TOI nor a confirmed planet, so it was never in the target list.

The gates become:

- **G1**: the 118 stars of the EBLM survey (Triaud et al. 2017, arXiv:1707.07521), each transited by a star of 0.1 to
  0.6 Msun with a published orbit. This is the false positive the test is meant to catch. The three planets of the
  first run stay in. The published orbit, with its eccentricity, is sampled at the Gaia times and put through
  the same fit. That gives the expected K. Among systems with at least 8 valid velocities, phase error at most 0.1
  and expected S >= 7: at least 80% must be detections under the full rules, and the median of (measured K / expected
  K) must be within 10% of 1.
- **G2**: unchanged.
- **G3**: unchanged, with the star and its published ephemeris added.

No threshold for a verdict was changed.

### Amendment 2 (21 December 2026, after the verdicts were computed at commit fc48ff7 + `analyse.py all`, before any eccentricity was fitted)

The mirrored verdicts, meant to count false alarms, are 79 `MIRROR_STAR`, 1 `MIRROR_SUBSTELLAR` and 1
`MIRROR_STRADDLES`, against 347 `STAR`. By the rule above that would mean about 23% of the `STAR` verdicts are false.
But noise does not make them: no confirmed planet has one, and half have |S| above 13.

**Hypothesis (post hoc).** A negative K means the star that Gaia measures is in *front* at the dip. The dip is then
the secondary eclipse of a binary whose primary eclipse is not seen. Santerne et al. (2013) described this false
positive for transit surveys.

**Prediction, written before looking.** At the two conjunctions the bodies are (1 - e^2)/(1 +/- e sin w) apart, w
being the argument of periastron of the measured star. Only the secondary eclipse is seen only if it happens at the
smaller distance, which needs an eccentric orbit with **e sin w < 0**. The same argument gives `STAR` systems the
opposite tendency, much weaker, because most show both eclipses or have circular orbits.

**Test.** Fit gamma, K, e and w with the period and the time of conjunction fixed. Use the systems where e sin w is
measured to better than 0.1 (one sigma). Uncertain signs count as neither.

- Supported if, among `MIRROR_STAR` systems with |e sin w| above 2 sigma, at least 90% are negative.
- Refuted if fewer than 70% are negative. Then the 79 stand as unexplained, and the false-verdict estimate stands.

**A second control.** Every target also gets the ephemeris of another target at random. The verdicts that come out
count the false alarms from noise, unrelated binaries and pulsation together.
