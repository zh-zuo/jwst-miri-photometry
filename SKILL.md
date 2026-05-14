---
name: jwst-miri-photometry
description: >
  Performs aperture photometry on JWST MIRI imaging data. Use this skill whenever the user provides a JWST MIRI FITS image (i2d.fits, level-3 calibrated) and wants to measure flux at a position, determine if a source is detected, or compute an upper limit. Triggers include: measuring flux from MIRI images, photometry at a sky coordinate or pixel position, upper limits from MIRI non-detections, JWST mid-infrared source characterization, measuring mid-IR flux densities, checking if a source is detected in MIRI data. Always invoke this skill when aperture photometry on JWST/MIRI data is needed, even if the user just says "measure the flux" or "is this source detected?" with a FITS file.
---

# JWST MIRI Aperture Photometry

This skill measures aperture photometry on JWST MIRI level-3 calibrated images (i2d.fits files). It handles both detections (flux + uncertainty) and non-detections (3-sigma upper limits).

## What you need from the user

1. **FITS image path**: JWST MIRI i2d.fits file (level-3, calibrated; units must be MJy/sr)
2. **Source position**: RA/Dec (J2000, decimal degrees or sexagesimal) **or** pixel x,y coordinates
3. **Filter name**: e.g., `F1500W`, `F1800W`, `F2100W`, `F2550W`, `F560W`, `F770W`, `F1000W`, `F1130W`, `F1280W`
4. **Aperture correction file**: path to `jwst_miri_apcorr_0010.fits` — **required**. Download from [JWST CRDS](https://jwst-crds.stsci.edu/) if needed.

If any of these are missing, ask before proceeding. If the user provides multiple filters, run photometry on each independently.

## Design Principles

**Aperture calibration**: Aperture radius and EE fraction come exclusively from the official JWST aperture correction file (`jwst_miri_apcorr_0010.fits`). This ensures calibration is tied to the actual instrument response rather than generic approximations.

**Photometric uncertainty**: The 1-sigma uncertainty is always the standard deviation of randomly placed empty apertures (100 apertures, 3r–10r from source, sigma-clipped). Before sampling, sources are detected in the cutout using DAOStarFinder (5-sigma threshold) and any candidate aperture position within r_px of a detected source is rejected — ensuring only genuinely source-free sky is sampled. This empirical approach captures correlated pixel noise, background gradients, and residual structure that the pipeline ERR array does not account for. It gives a consistent, meaningful uncertainty for both detections and non-detections — the same quantity used for upper limits (3 × sigma).

## Workflow Overview

Run `scripts/run_photometry.py`. It handles everything end-to-end.

```
Load FITS image → Extract WCS → Convert position to pixels
→ Create cutout around source → 2D background subtraction (MMMBackground)
→ Get aperture radius from apcorr file → Circular aperture + annulus photometry
→ Measure empirical noise (100 empty apertures, sigma-clipped std)
→ SNR = flux / noise_1sigma
→ If SNR >= 3: report flux +/- noise in uJy/mJy
→ If SNR < 3: report 3-sigma upper limit = 3 * noise
→ Optional diagnostic plot
```

## Running the Script

```bash
python scripts/run_photometry.py \
    --image /path/to/image_i2d.fits \
    --ra 169.5342 --dec 32.5412 \
    --filter F1500W \
    --apcorr /path/to/jwst_miri_apcorr_0010.fits \
    [--snr_threshold 3.0] \
    [--output_dir ./photometry_output] \
    [--plot]
```

Or with pixel coordinates:
```bash
python scripts/run_photometry.py \
    --image /path/to/image_i2d.fits \
    --x 512 --y 489 \
    --filter F1500W \
    --apcorr /path/to/jwst_miri_apcorr_0010.fits \
    [--plot]
```

## Interpreting Output

**Detected source (SNR >= 3):**
```
Filter:              F1500W
Aperture radius:     4.52 px
EE fraction:         0.80
Noise (1-sigma):     5.2 uJy  (from empty apertures)
SNR:                 8.4

Status:  *** DETECTED ***
Flux:    43.7 +/- 5.2 uJy
Flux:    0.043700 +/- 0.005200 mJy
```

**Non-detection (SNR < 3):**
```
Filter:              F1500W
Aperture radius:     4.52 px
EE fraction:         0.80
Noise (1-sigma):     5.2 uJy  (from empty apertures)
SNR:                 1.2

Status:  NON-DETECTION
3-sigma UL:  < 15.6 uJy
3-sigma UL:  < 0.015600 mJy
```

## Step-by-Step Detail for Manual Use

### 1. Load image and WCS
```python
from jwst import datamodels
from astropy.io import fits
from astropy.wcs import WCS

img  = datamodels.open('path/to/i2d.fits')
data = img.data      # MJy/sr
hdr  = fits.open('path/to/i2d.fits')['SCI'].header
wcs  = WCS(hdr, naxis=2)
```

### 2. Convert position to pixels
```python
from astropy.coordinates import SkyCoord
import astropy.units as u

coord = SkyCoord(ra=169.5342*u.deg, dec=32.5412*u.deg)
x, y  = wcs.world_to_pixel(coord)
position = (float(x), float(y))
```

### 3. Cutout and background subtraction
```python
from astropy.nddata import Cutout2D
from astropy.stats import SigmaClip
from photutils.background import Background2D, MMMBackground, MADStdBackgroundRMS

cutout = Cutout2D(data, position, (500, 500), wcs=wcs)
pos    = cutout.input_position_cutout

sky    = Background2D(cutout.data, box_size=(10,10), filter_size=(21,21),
                      sigma_clip=SigmaClip(sigma=3.0, maxiters=10),
                      bkg_estimator=MMMBackground(),
                      bkgrms_estimator=MADStdBackgroundRMS(), fill_value=0.0)
skysub = cutout.data - sky.background
```

### 4. Aperture radius from calibration file
```python
from astropy.io import fits
import numpy as np

t    = fits.open('jwst_miri_apcorr_0010.fits')[1].data
mask = ((np.char.upper(t['filter'].astype(str)) == 'F1500W') &
        (np.char.upper(t['subarray'].astype(str)) == 'FULL'))
rows = t[mask]
idx  = np.argmin(np.abs(rows['eefraction'] - 0.80))
r_px = float(rows[idx]['radius'])
ee   = float(rows[idx]['eefraction'])
```

### 5. Aperture photometry (net flux only — no error from ERR array)
```python
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry

ap  = CircularAperture(pos, r=r_px)
ann = CircularAnnulus(pos, r_in=2*r_px, r_out=3*r_px)

ps  = aperture_photometry(skysub, ap)
pa  = aperture_photometry(skysub, ann)

scale = ap.area / ann.area
net   = float(ps['aperture_sum']) - float(pa['aperture_sum']) * scale
```

### 6. Empirical noise from source-free empty apertures
```python
import random
from astropy.stats import SigmaClip
from photutils.detection import DAOStarFinder

# Detect sources to avoid contaminating the noise estimate
fwhm_px = 3.0  # conservative PSF FWHM estimate for detection
daofind  = DAOStarFinder(threshold=5.0 * sky.background_rms_median, fwhm=fwhm_px)
sources  = daofind(skysub)
src_xy   = (np.column_stack([sources['xcentroid'], sources['ycentroid']])
            if sources is not None and len(sources) > 0 else np.empty((0, 2)))

def overlaps_source(xb, yb):
    if len(src_xy) == 0:
        return False
    return bool(np.any(np.hypot(src_xy[:, 0] - xb, src_xy[:, 1] - yb) < r_px))

vals = []
while len(vals) < 100:
    angle = random.uniform(0, 2 * np.pi)
    dist  = random.uniform(3 * r_px, 10 * r_px)
    xb = pos[0] + dist * np.cos(angle)
    yb = pos[1] + dist * np.sin(angle)
    if overlaps_source(xb, yb):
        continue   # skip positions contaminated by a neighboring source
    v  = float(aperture_photometry(skysub, CircularAperture((xb, yb), r_px))['aperture_sum'])
    if np.isfinite(v):
        vals.append(v)

clipped   = SigmaClip(sigma=3.0, maxiters=10)(vals).compressed()
noise_raw = np.std(clipped, ddof=1)   # MJy/sr * px
```

### 7. Convert to uJy and report
```python
pixel_sr = 2.89107749132645e-13   # sr/pixel for 0.11 arcsec/pixel scale

flux_uJy  = net       * pixel_sr / ee * 1e12   # MJy/sr*px -> uJy
noise_uJy = noise_raw * pixel_sr / ee * 1e12

snr = flux_uJy / noise_uJy

if snr >= 3.0:
    print(f"DETECTED: {flux_uJy:.2f} +/- {noise_uJy:.2f} uJy  (SNR={snr:.1f})")
else:
    print(f"NON-DETECTION: 3-sigma UL < {3*noise_uJy:.2f} uJy  (SNR={snr:.1f})")
```

## Key Calibration Constant

- **Pixel solid angle**: 2.89107749132645e-13 sr/pixel (for standard MIRI 0.11 arcsec/pixel)
- **Unit conversion**: `uJy = raw_sum [MJy/sr*px] * pixel_sr [sr/px] / EE * 1e12`
- **Detection threshold**: SNR >= 3 (configurable with `--snr_threshold`)

## Important Notes

- JWST MIRI i2d images are in **MJy/sr** — always apply the pixel solid angle conversion.
- The aperture correction file is **required**; the script will raise a clear error with download instructions if it's missing.
- The **annulus** (r_in=2r, r_out=3r) removes local background from the flux measurement. The **empty apertures** (separate step, run on the original sky-subtracted cutout) measure the noise level. These are complementary: the annulus corrects the flux, the empty apertures quantify uncertainty.
- For ambiguous cases (SNR 2–4), show the diagnostic image and mention the SNR so the user can make an informed call on whether to treat it as a tentative detection.
- If pixels are flagged bad (check `img.dq` for saturated pixels), they may bias the photometry — examine the diagnostic plot carefully near bright sources.
