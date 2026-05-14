# jwst-miri-photometry

A [Claude Code skill](https://docs.claude.com/en/docs/claude-code/skills) for performing aperture photometry on JWST MIRI level-3 calibrated imaging data (`*_i2d.fits`). Reports flux + 1σ uncertainty for detections, 3σ upper limits for non-detections, with empirical noise estimation from empty apertures.

## Install

Drop the repo into your Claude Code skills directory:

```bash
git clone https://github.com/zh-zuo/jwst-miri-photometry.git ~/.claude/skills/jwst-miri-photometry
```

Claude Code will auto-discover `SKILL.md` and invoke the skill when you ask for photometry on a MIRI image.

## Standalone use

The underlying script also runs without Claude Code:

```bash
python scripts/run_photometry.py \
    --image /path/to/image_i2d.fits \
    --ra 169.5342 --dec 32.5412 \
    --filter F1500W \
    --apcorr /path/to/jwst_miri_apcorr_0010.fits \
    --plot
```

Or with pixel coordinates (`--x`, `--y`). See `SKILL.md` for the full argument list.

## Method

- Aperture radius and encircled-energy fraction come from the official JWST aperture-correction reference file (`jwst_miri_apcorr_*.fits`) so the calibration is tied to the actual instrument response.
- 1σ uncertainty is the σ-clipped standard deviation of 100 randomly-placed empty apertures (3r–10r from the target), with sources first detected via `DAOStarFinder` and rejected as candidate empty-aperture positions. This captures correlated pixel noise and residual structure that the pipeline `ERR` array misses.
- Detection threshold defaults to SNR ≥ 3; non-detections are reported as `3 × σ` upper limits.

See `references/miri_calibration.md` for the calibration notes and `SKILL.md` for the full workflow description.

## Requirements

```
astropy
photutils
numpy
scipy
matplotlib
```

Plus the JWST MIRI aperture-correction reference file from [JWST CRDS](https://jwst-crds.stsci.edu/).

## License

MIT — see `LICENSE`.
