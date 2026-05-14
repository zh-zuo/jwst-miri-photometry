# JWST MIRI Calibration Reference

## Pixel Scale
- Standard MIRI full-array imaging: **0.11 arcsec/pixel**
- Pixel solid angle: **2.89107749132645 × 10⁻¹³ sr/pixel**

## Aperture Correction Parameters
Source: `jwst_miri_apcorr_0010.fits` (CRDS context), and MIRI documentation.

| Filter | λ_pivot (µm) | PSF FWHM (arcsec) | PSF FWHM (px) | EE fraction | Ap. radius (px) |
|--------|--------------|--------------------|---------------|-------------|-----------------|
| F560W  | 5.60         | 0.207              | 1.88          | 0.85        | ~3.8            |
| F770W  | 7.70         | 0.269              | 2.45          | 0.85        | ~4.9            |
| F1000W | 10.00        | 0.328              | 2.98          | 0.83        | ~6.0            |
| F1130W | 11.30        | 0.360              | 3.27          | 0.82        | ~6.5            |
| F1280W | 12.80        | 0.420              | 3.82          | 0.82        | ~7.6            |
| F1500W | 15.00        | 0.488              | 4.44          | 0.82        | ~8.9            |
| F1800W | 18.00        | 0.591              | 5.37          | 0.80        | ~10.7           |
| F2100W | 21.00        | 0.674              | 6.13          | 0.80        | ~12.3           |
| F2550W | 25.50        | 0.803              | 7.30          | 0.78        | ~14.6           |

Aperture radius ≈ 2.0 × FWHM (in pixels) for the hardcoded fallback.
The official aperture correction file uses radii at 0.80 EE by default.

## Unit Conversion Chain
JWST MIRI i2d images are in **MJy/sr**.

```
raw_sum  [MJy/sr × pixel_count]  (aperture_photometry output)
    × pixel_solid_angle [sr/pixel]
    ÷ EE_fraction
    × 1e9                         (MJy → mJy: 1 MJy = 1e9 mJy)
= flux [mJy]
    × 1e3
= flux [µJy]
```

So:
- `flux_mJy = raw_sum × 2.89e-13 / EE × 1e9`
- `flux_µJy = raw_sum × 2.89e-13 / EE × 1e12`

## Systematic Uncertainty
- 2% of the measured flux, added in quadrature to the random errors
- Accounts for photometric calibration uncertainty in JWST pipeline products

## Detection Threshold
- Standard: **SNR ≥ 3** (3-sigma detection)
- Tentative detection: SNR = 2–3 (report with caution)
- Non-detection: SNR < 3 → compute 3-sigma upper limit

## Background Estimation
- **Global background**: 2D polynomial using `photutils.Background2D`
  - Algorithm: MMMBackground (mode = 3×median − 2×mean; robust to faint sources)
  - Box size: 10×10 pixels; filter size: 21×21 pixels
  - Sigma clipping: σ=3.0, max 10 iterations

- **Local background check**: Circular annulus r_in=2r, r_out=3r around source

- **Background noise for upper limits**: N=100 random empty apertures, placed 3r–10r from source;
  take sigma-clipped standard deviation

## Upper Limits
- 3-sigma upper limit = 3 × σ_empty_apertures (in physical flux units)
- This empirical method is preferred over propagating error arrays alone,
  as it captures correlated noise and background structure

## References
- MIRI documentation: https://jwst-docs.stsci.edu/jwst-mid-infrared-instrument
- Aperture corrections: CRDS file `jwst_miri_apcorr_0010.fits`
- Photutils: https://photutils.readthedocs.io/
