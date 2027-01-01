# Which transiting-planet claims does Gaia DR4 refute?

Gaia DR4 (2 December 2026) publishes the velocity of every bright star at each pass of its spectrograph. A transit
claim already gives the period and the time of the dip. So one number is left to measure: how fast the star moves at
that period and phase. A planet moves it by metres per second, a star by tens of kilometres per second.

I ran that test on 10,072 transit claims around 9,183 stars: NASA's confirmed planets, the TESS Objects of Interest
(TOIs), and the candidates of [eumemic/exoplanets](https://github.com/eumemic/exoplanets).

**Status: claimed.** An AI (Claude) did this work on 21 December 2026. No person has checked it yet.

![Known binaries, TIC 409696823, and the orbits of the wrong-sign systems](results/figure.png)

## Results

1. **160 candidates orbit with a star, and their public notes raise no doubt.** 108 are TOIs still listed as planet
   candidates, 31 are TOIs listed as ambiguous, 21 are eumemic candidates. For 70 of them, DR4's own binary catalogue
   has no orbit at that period either (53 of the 108). The list is [`results/stellar.csv`](results/stellar.csv),
   rows with `already_doubted` = 0 and verdict `STAR` or `MIRROR_STAR`.
2. **No confirmed planet is refuted.** Of 2,959 tested, none has a star on the transit's orbit. For 907 planets whose
   mass was never measured, a circular orbit with a star is now excluded. Another 562 such planets stay untested,
   because their velocities are too few or too noisy. Four confirmed planets have a signal at their period that does not
   fit a circular orbit (`NOT_LOCKED`): HAT-P-2 b, whose orbit is known to be eccentric, TOI-4603 b, TOI-5422 b and
   KOI-1783.01. The last deserves a closer look.
3. **This repository's own Platinum and Gold list loses 9 targets.** 322 of its targets could be tested. 252 pass,
   58 cannot be decided, 9 orbit with a star, and 3 move at the transit period in a way that does not fit a
   transit. One of the 9 is TIC 409696823, which `CLAIMS.md` names as one of the two coolest clean candidates.
4. **79 systems move the wrong way.** Gaia puts the bright star in *front* at the dip. The dip would then be the
   secondary eclipse of a binary: a faint companion star passing *behind*. See below for how well that holds.
5. **388 candidates have an eclipsing binary next door that can make the dips**, at the right period, phase and
   brightness. Chance gives 0.23. Nearly all were already suspected. Ten are TOIs still listed as planet candidates,
   and no confirmed planet is among them ([`results/neighbours.csv`](results/neighbours.csv)).
6. **DR4 lists five more planet candidates as eclipsing binaries at twice the period**: TOI-2954, TOI-3142, TOI-3178,
   TOI-3223 and TOI-7123. In the same table WASP-121 b, a real planet, appears at its own period. Being in the table
   is therefore not proof by itself.

### The repository's list

| TIC | Class | Period (d) | K (km/s) | Companion (solar masses) | Verdict |
|---|---|---|---|---|---|
| 66628090 | Platinum | 10.51 | -29.6 | 0.43 | `MIRROR_STAR` |
| 339273980 | Platinum | 7.08 | -15.8 | 0.16 | `MIRROR_STAR` |
| 399549266 | Platinum | 17.04 | -16.0 | 0.23 | `MIRROR_STAR` |
| 409696823 | Platinum | 24.95 | -19.8 | 0.27 | `MIRROR_STAR` |
| 119285824 | Gold | 17.71 | -14.6 | 0.17 | `MIRROR_STAR` |
| 231281916 | Gold | 29.52 | -17.0 | 0.32 | `MIRROR_STAR` |
| 242938063 | Gold | 23.10 | -12.8 | 0.16 | `MIRROR_STAR` |
| 369987896 | Gold | 16.56 | -25.9 | 0.31 | `MIRROR_STAR` |
| 156374011 | Gold | 2.87 | +23.2 | 0.13 | `STAR` |
| 196601989 | Gold | 23.83 | -20.1 | - | `NOT_LOCKED` |
| 218169245 | Gold | 14.95 | -24.2 | - | `NOT_LOCKED` |
| 452780076 | Gold | 22.73 | +7.2 | - | `NOT_LOCKED` |

The other cool candidate named in `CLAIMS.md`, TIC 399695544, is undecided: its velocities are too noisy. Pull request #8
lists TIC 409696823 as a clean survivor of the light-curve tests. Both can be true: a secondary eclipse can look like a
clean, flat transit on the right star. The other survivor there, TIC 224279805, passes here (`NO_STAR`).

## Why believe it

[`PROTOCOL.md`](PROTOCOL.md) was committed before any target was analysed. Its two amendments give their reasons.

| Check | Outcome |
|---|---|
| 118 known companions (116 low-mass stars, 2 heavy planets or brown dwarfs) | 92% detected; measured K / expected K has a median of 0.995 |
| 1,117 planets too light for Gaia to feel | signal/error averages -0.005 with scatter 0.98; none beyond 5 |
| TIC 317801367, a known disguised star | K = 9.1 +/- 1.4 km/s, published 7.9 +/- 1.3 |
| Every target given another target's period and phase | no `STAR`, `MIRROR_STAR` or `SUBSTELLAR` in 9,956 trials |
| 328 binaries that DR4 also solved, independently | K agrees: median ratio 0.976 |

Most of the known binaries that were missed have eccentric orbits, which the circular fit handles badly. One, EBLM J1023-43,
is detected but with 41 km/s where 65 is expected.

### What failed

- **The first run of the gates failed.** They were too thin (three planets) and left out the known star. Amendment 1
  replaced them with the 118 binaries before any verdict was computed.
- **The wrong-sign systems were not foreseen.** The protocol says that wrong-sign detections count false alarms. By
  that rule 79 against 347 `STAR` verdicts would mean about 23% are false. The swap test finds none, so noise and
  unrelated signals do not explain them.
- **The explanation narrowly missed its own bar.** Seeing only the secondary eclipse requires e sin w < 0 for the
  measured star. Amendment 2 fixed the test before any eccentricity was fitted: at least 90% of clear cases negative.
  The result is 46 of 52, or 88%. That is neither supported nor refuted by the registered rule, though chance would
  give 26. Of the six exceptions, four carry earlier notes of a strong secondary eclipse or a doubtful period.

A later check, not registered, points the same way. If the companion went behind, the dip could not take away more
light than the companion gives. For 66 of 73 systems it does not (within a factor of 1.5). If the companion passed in front, the
dips should be about 18 times deeper than they are ([`results/depth.json`](results/depth.json)).

Whichever eclipse it is, these systems have a companion of stellar mass at the period of the dips. Santerne et al.
(2013) described this kind of false positive.

## What a verdict does not say

- `NO_STAR` and `PLANET_MASS` do not validate a planet. They exclude one false positive: a star in a circular orbit around
  the star Gaia measured. A faint binary in the background can still cause the dips.
- "No doubt in the public notes" means the disposition and comment on ExoFOP on 21 December 2026, searched by
  keyword. Observers may know more than they have posted, and papers were not searched object by object.
- Masses use the host mass in the TIC or NASA table, and an edge-on circular orbit.
- `STAR` rows close to the 0.075 solar-mass limit depend on that host mass.

## Verdicts

| | `STAR` | `MIRROR_STAR` | `STRADDLES` | `SUBSTELLAR` | `NO_STAR` | `PLANET_MASS` | other |
|---|---|---|---|---|---|---|---|
| All 10,072 | 347 | 79 | 51 | 34 | 3,825 | 2,351 | 3,385 |

The rules for each are in the protocol. All rows are in [`results/verdicts.csv`](results/verdicts.csv), counts per
group in [`results/summary.json`](results/summary.json).

## Reproduce

Everything needed is in this folder. `inputs/` holds the velocities and the catalogue snapshots of 21 December 2026,
because ExoFOP and the NASA table change daily.

```bash
pip install numpy scipy matplotlib
xz -dk inputs/*.xz inputs/tap/*.xz
python -m unittest test_orbit test_secondary                    # recovers planted orbits
python analyse.py gates inputs/epochs.csv inputs/epochs_known.csv
python analyse.py all inputs/epochs.csv
python secondary.py inputs/epochs.csv                           # about 90 seconds
python neighbours.py
python novelty.py inputs/exofop.csv results/dr4_orbits.csv
python compare.py results/dr4_orbits.csv ../results/platinum_followup_targets.csv
python depth.py inputs/dwarf_table.txt
python figure.py inputs/epochs.csv
```

To go further back, or to repeat it with newer catalogues:

| Step | Command |
|---|---|
| Fetch today's catalogues | `tools/fetch_inputs.sh NEW_DIR EUMEMIC_DIR` |
| Rebuild the target list | `python build_targets.py inputs EUMEMIC_DIR` (eumemic/exoplanets at commit `e2eee92`) |
| Rebuild the known binaries | `python build_known.py EBLM.tex`, from the arXiv source of 1707.07521, then `python tools/match_known.py inputs` |
| Fetch the velocities | `python fetch_rv.py results/targets.csv epochs.csv work/` (7 minutes; range reads of a 320 GB table; needs pyarrow, requests) |
| Fetch DR4's own orbits | `python tools/votable.py inputs`, then `python tools/tap.py queries/nss_orbits.adql OUT.csv tg=inputs/tap/tg.vot` |
| Find the eclipsing binaries near targets | `python tools/near_ebs.py WORK_DIR` |

What we learned about the DR4 archive: anonymous asynchronous jobs are cut off at about 60 seconds, so joins on
`source_id` work and cone joins do not. DataLink takes about 5 seconds a star. Reading the bulk Parquet files by HTTP
range is far faster. 256 stars fetched both ways agree in all 7,462 velocities.

SHA-256 of the unpacked velocities: `epochs.csv` `7b6bda8548ba66c32be147a9b4a1e679c869adda6e3a620b1253217e39b8a59a`,
`epochs_known.csv` `cdaef52f632ab58ec9d6ad13663aac87e12ca8c5b0dea99b6def952ca3fb9aee`.

## Earlier work

- arXiv:2612.18653 weighed one TESS object, TIC 317801367, with DR4 velocities. Here it is a known answer.
- arXiv:2612.03385 and arXiv:2612.15775 search DR4 itself for planets.
- Triaud et al. 2017 (arXiv:1707.07521) measured the 118-star comparison sample.
- Santerne et al. 2013 (arXiv:1307.2003) described binaries that show only their secondary eclipse.

I found no earlier sweep of all transit claims against DR4 velocities. That search was short.

## Credit

This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia),
processed by the Gaia Data Processing and Analysis Consortium (DPAC). It also uses the NASA Exoplanet Archive,
ExoFOP-TESS, the TESS Input Catalog at MAST, the dwarf table of Pecaut & Mamajek (2013), and the candidate lists of
eumemic/exoplanets.
