# Does TIC 224279805 dim, or a star next to it?

TIC 224279805 is a planet candidate: every 22.984 days it loses about 0.75% of its light for 5.9 hours. A planet can do that. So can a pair of
eclipsing stars whose light falls in the same pixels. This folder tests the two against each other on public TESS images, with a
known planet and a known blend put through the same code.

**Result: every star in Gaia's catalogue within 160 arcsec is ruled out as the source. A star too close for Gaia to separate is not.** This is not a
planet confirmation.

**Status: claimed.** An AI (Claude) did this on 1 January 2027. No person has checked it yet.

![Where the light is lost, the five dips, and their timing](results/figure.png)

## Results

| Star | Distance from its own star | Distance from the suspect | Expected | Right? |
|---|---|---|---|---|
| TOI-4994 b, confirmed planet | 1.5 arcsec, 2.3 sigma | - | on the star | yes |
| TOI-4053.01, known blend | 6.0 arcsec, 5.9 sigma | 0.2 sigma from TIC 235684390, the star ExoFOP names | 5.8 arcsec north | yes |
| **TIC 224279805** | **0.9 +/- 0.8 arcsec, 0.6 sigma** | over 60 sigma from the nearest star bright enough, 46 arcsec away | open | |

The tests were fixed in [`PROTOCOL.md`](PROTOCOL.md) before any pixel was read:

| Test | Outcome |
|---|---|
| A. Predict the sector 106 dip from the four earlier ones | 2.1 minutes early, prediction good to 5.7: **pass** |
| B. Position of the lost light | **pass**; both controls came out right |
| C. Same depth in 3x3 and 5x5 pixels | differ by 59 +/- 135 ppm: **pass** |
| D. Is a resolved star bright enough, given the short ingress? | one is (46 arcsec away), and B excludes it: **pass** |
| E. Odd against even dips; a dip at half the period | 2.6 sigma; none: **pass**, the first one narrowly |

- **Period** 22.984155 +/- 0.000035 days. Mid-dip BJD(TDB) 2459955.6314 +/- 0.0017 (cycle 69 counted from sector 2).
- **Timing proves less than it seems.** The known blend keeps time too: each of its six dips is predicted by the others to within 24 minutes. Test A says the
  prediction is usable, not that this is a planet.
- **The period is not a fraction of 22.98 days.** Sectors 29 and 69 show no dip at a half, third or quarter of it. The
  deepest other dip in either is about 850 ppm.
- **A hidden star must be bright.** The ingress is too short for a strongly diluted eclipse, so the star that dims is at most 2.8 magnitudes
  fainter than TIC 224279805. An unrelated star that bright within 1 arcsec is about a 1 in 25,000 chance, estimated from the
  single one within 160 arcsec. A companion bound to the star has no such argument against it.
- **Gaia DR4 velocities** (from pull request 15) put a companion on this orbit below 34 Jupiter masses at 3 sigma. That leaves planets
  and brown dwarfs.

### Cross-checks

| Against | Difference |
|---|---|
| Hawthorn et al. 2024, two dip times | 3.0 and 4.0 minutes (error here: 3.3) |
| SPOC's own report for sectors 29 and 69 | 3.2 and -2.5 minutes; period 1.1 sigma |
| eumemic/exoplanets, prediction for March 2027 | 1.2 minutes (errors 4.2 and 4.1) |
| SPOC 2-minute light curves, fitted here | 6.5 minutes in sector 29 (1.1 sigma), -0.6 in sector 69 |

They all use the same TESS photons. They test the method, not the sky. NGTS would be an independent telescope.

## What did not go to plan

- **The only blind event is lost.** Nobody had reported sector 105, so it was meant as the real test. Scattered light saturated the detector for
  the whole dip: the raw images show 2 to 4 different values in 169 pixels. Sector 96 lost most of its dip in the same way.
  Sector 106 had been reported before, so test A is a repeat.
- **The position step was rewritten after I had seen offsets from a faulty version.** Amendment 2 says what was wrong and how it was found. The
  limits did not change. The blend control, whose answer is known, is the reason to trust the new version.
- **The quoted depth errors are probably too small.** The planet and the blend show odd-even differences of 2.2 sigma as well, and
  neither should. Read the candidate's 2.6 sigma in that light.
- Test C has little power for a star 5.8 arcsec away, and the blend's depths vary between sectors by far more than their errors, because its field is crowded.
- One more event of the blend (sector 86) was dropped for bands of scattered light.

## What cannot be said from here

- **Whether NGTS already settled it.** Hawthorn et al. say the period was solved with NGTS, and Hawthorn's Warwick thesis has a section on this
  star. arXiv, the thesis server, ExoFOP, VizieR, the ESO archive and the Gaia archives could not be reached from this session. **Read
  that thesis before spending telescope time.** If its NGTS times disagree with the period above by more than 3 sigma, this ephemeris is wrong.
- **Whether a bound companion is eclipsed.** TESS pixels cannot tell, and Gaia DR3 does not resolve it.
- **The mass.** Gaia's velocities are far too coarse for a planet.

## The observation that would settle it

Each step can fail the transit hypothesis. They are in order of cost.

1. **Sharp image** (adaptive optics or speckle). Needs 2.8 magnitudes of contrast between about 0.05 and 1 arcsec. A star found there reopens the blend
   case. Nothing found leaves only companions closer still.
2. **One dip in two colours at once**, g and z. A hidden cooler star adds less light in g, so its eclipse looks shallower there:

   | Hidden star | Magnitudes fainter (TESS) | z depth minus g depth | Error needed for 5 sigma |
   |---|---|---|---|
   | K7 | 2.8 | 5100 ppm | 1020 ppm |
   | K4 | 1.9 | 3000 ppm | 600 ppm |
   | K0 | 1.1 | 800 ppm | 160 ppm |
   | G8 | 0.7 | 240 ppm | 50 ppm |

   Equal depths at 300 ppm rule out K4 and cooler. They say little about a near-twin, which step 1 or 3 must find. (Black bodies, no limb darkening.)
3. **Velocities at the two extremes**, in [`results/velocity_times.csv`](results/velocity_times.csv). Saturn's mass gives about 22 m/s, a 13
   Jupiter-mass object 940 m/s. Line shapes that move with the orbit would mean a blend.

Best nights for a full dip, from [`results/windows.csv`](results/windows.csv) (2027 and 2028, three sites):

| Mid-dip (UTC) | 1 sigma | Where | Moon |
|---|---|---|---|
| 2027-09-07 22:52 | 4.5 min | Sutherland, whole dip | half lit, 80 degrees away |
| **2027-09-30 22:30** | 4.5 min | **Sutherland, whole dip**; Paranal, the end | dark |
| 2028-08-17 17:10 | 5.1 min | Siding Spring, start and most of the dip | 10% lit |

Start an hour before and end an hour after. **A dip absent within 3 sigma of these times (14 to 15 minutes), at 5 sigma in depth, falsifies the ephemeris.**
The errors assume a constant period; a third body could shift a dip by more.

## Reproduce

The inputs (7.5 MB) are in the folder. About a minute in all:

```bash
pip install -r requirements.txt
```
```bash
python -m unittest test_blend
```
```bash
python analyse.py > /dev/null && python predict.py && python figure.py
```

`fetch.py`, `gaia_scene.py` and `raw_frames.py` fetch the pixels, Gaia stars and raw frames again from MAST's public S3 bucket, without an account.

| File | What it holds |
|---|---|
| `results/results.json` | every number above, and the verdict of each test by rule |
| `results/events.csv` | time, depth and position of each of the 18 dips used |
| `results/windows.csv` | 32 predicted dips with errors and visibility |
| `results/unresolved_star.csv` | what a hidden star would do in g and z |

## Credit

TESS images and light curves: NASA's TESS mission and its SPOC pipeline, from MAST at STScI. Gaia DR3 and DR4: ESA Gaia, DPAC. Controls: ExoFOP-TESS,
from the snapshot in pull request 15, which also supplied the DR4 velocities. Candidate: Hawthorn et al. 2024 and eumemic/exoplanets. Ingress limit:
Seager & Mallen-Ornelas 2003, Vanderburg et al. 2019. Star table: Pecaut & Mamajek 2013.
