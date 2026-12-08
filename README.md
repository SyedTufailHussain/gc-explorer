# gc-explorer

Small Python tool to look at a globular cluster in HST (HUGS) and Chandra data together.

```
python scripts/explore_cluster.py "NGC 6397"
```

Follow-up to my [Star-Detection-Pipeline](https://github.com/SyedTufailHussain/Star-Detection-Pipeline),
where I detected stars in one HUGS image of NGC 6397. Here I use the full HUGS catalogue instead and
add the X-ray sources.

## What it does

- gets the cluster position, distance and reddening from the Harris catalogue (2010 ed.)
- downloads the HUGS catalogue (F275W, F336W, F438W, F606W, F814W), makes optical and UV CMDs,
  fits a main-sequence ridge line and marks stars far blue/red of it
- overplots Montreal WD cooling tracks (0.5, 0.6 Msun, and 0.2 Msun just as a guide)
- queries the Chandra Source Catalog 2.1 and plots hardness ratios, flagging very soft sources
  (where qLMXBs usually are)
- matches X-ray sources to HUGS stars, and estimates chance matches by shifting the X-ray
  positions 8" in 8 directions and matching again

Outputs go to `outputs/<cluster>/` (summary.png, xray_sources.csv, counterparts.csv, report.txt).

![NGC 6397](docs/ngc6397_summary.png)

## NGC 6397

From `outputs/ngc6397/report.txt`:

- 17007 stars in HUGS, 13270 with good F606W/F814W photometry
- 82 CSC sources inside r_h (2.9'), 63 of them in the HUGS field
- 47 of the 63 have a star in the error circle, but ~20 are expected by chance. So maybe ~27 are
  real, but from positions alone I can't tell which.
- The brightest very soft source is 2CXO J174041.4-534004, which is at the position of the known
  qLMXB U24 (Grindlay et al. 2001; Guillot et al. 2011). Good check that the soft cut works.
- A few matched stars are well blue of the MS and bright in F275W, where CVs should be.

## NGC 362 (check against Kumawat et al. 2024)

```
python scripts/explore_cluster.py "NGC 362" --radius 1.0
```

Kumawat, Heinke, Cohn & Lugger (2024) found the brightest source X1 has a soft, blackbody-like
spectrum (likely qLMXB).

- the brightest CSC source within 1' (2CXO J010314.8-705055) is also the only very soft one
  (HR_ms = -0.66, HR_hm = -0.77), consistent with that
- CSC has 26 sources within 1' vs 33 in the paper (CSC detection is more conservative)
- 25 of 26 sources have a star in the error circle, but ~25 are expected by chance. So in NGC 362
  positions alone don't identify anything; you need the UV colours, which is what the paper used.

![NGC 362](docs/ngc0362_summary.png)

## Limitations

- The Montreal tables have V and I, not HST filters, so I use V, I in place of F606W, F814W.
  Probably ~0.1 mag off in colour, so the tracks are only a guide.
- The HUGS field (cluster core) doesn't go deep enough for the end of the NGC 6397 WD cooling
  sequence. For that you need the deep outer-field ACS data (Hansen et al. 2007), which is what
  my MPhil thesis used.
- Hardness ratios are not spectral fits. Proper classification would need spectra (CIAO/Sherpa)
  and variability.
- The CMD labels and the "very soft" flag are just for picking things to look at. Foreground stars
  can be soft too.

## Running it

```
python -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt
.venv\Scripts\python scripts\explore_cluster.py "NGC 6397"
.venv\Scripts\python -m pytest
```

(On Linux/Mac use `.venv/bin/python`.) The first run downloads the catalogues into `data/`
(a few MB for NGC 6397, ~50 MB for NGC 362). I've only run NGC 6397 and NGC 362 so far.

## Data / references

- HUGS: Piotto et al. 2015, AJ 149, 91; Nardiello et al. 2018, MNRAS 481, 3382
- CSC 2.1: Evans et al. 2024, ApJS 274, 22
- Harris 1996, AJ 112, 1487 (2010 edition)
- WD models: Bédard et al. 2020, ApJ 901, 93; https://www.astro.umontreal.ca/~bergeron/CoolingModels
- Extinction: Schlegel, Finkbeiner & Davis 1998

I used an AI coding assistant for parts of the code. I ran everything and checked the results
against the papers above.
