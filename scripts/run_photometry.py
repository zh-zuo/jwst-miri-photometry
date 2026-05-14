#!/usr/bin/env python3
"""
JWST MIRI Aperture Photometry Script
=====================================
Performs aperture photometry on a JWST MIRI level-3 (i2d.fits) image at a
given sky position or pixel position.

Aperture radius and EE fraction are read exclusively from the official JWST
aperture correction file (jwst_miri_apcorr_0010.fits) -- this is required.

Photometric uncertainty (for both detections and non-detections) is always
the empirical 1-sigma noise measured from randomly placed empty apertures.
This captures correlated noise and background structure that the pipeline
error array misses, and gives a consistent uncertainty definition across all
filters and observing conditions.

Outputs:
  - Detection status with SNR
  - If detected: flux +/- 1-sigma (empty aperture noise) in uJy and mJy
  - If not detected: 3-sigma upper limit in uJy and mJy
  - Optional diagnostic plot

Usage:
  python run_photometry.py --image img.fits --ra 169.53 --dec 32.54 \
      --filter F1500W --apcorr jwst_miri_apcorr_0010.fits [--plot]
  python run_photometry.py --image img.fits --x 512 --y 489 \
      --filter F1500W --apcorr jwst_miri_apcorr_0010.fits [--plot]
"""

import argparse
import os
import sys
import random
import warnings
import numpy as np

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.stats import SigmaClip
from astropy.wcs import WCS

from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry
from photutils.background import Background2D, MMMBackground, MADStdBackgroundRMS

warnings.filterwarnings("ignore")

# Pixel solid angle in steradians for standard MIRI 0.11 arcsec/pixel scale
PIXEL_SOLID_ANGLE_SR = 2.89107749132645e-13  # sr per pixel

N_EMPTY_APERTURES = 100   # random apertures for empirical noise estimation


def load_image(image_path):
    """Load JWST MIRI image. Tries jwst datamodels first, falls back to astropy."""
    try:
        from jwst import datamodels
        img = datamodels.open(image_path)
        data = img.data.astype(float)
        try:
            hdr = fits.open(image_path)['SCI'].header
            wcs = WCS(hdr, naxis=2)
        except Exception:
            wcs = WCS(fits.getheader(image_path, 1), naxis=2)
        print(f"Loaded via jwst datamodels: {image_path}")
        return data, wcs
    except (ImportError, Exception) as e:
        print(f"jwst datamodels not available ({e}), falling back to astropy.fits")

    with fits.open(image_path) as hdul:
        if 'SCI' in hdul:
            data = hdul['SCI'].data.astype(float)
            wcs  = WCS(hdul['SCI'].header, naxis=2)
        else:
            data = hdul[0].data.astype(float)
            wcs  = WCS(hdul[0].header, naxis=2)

    print(f"Loaded via astropy.fits: {image_path}")
    return data, wcs


def get_aperture_radius(filter_name, apcorr_file, target_eef=0.80):
    """
    Retrieve the aperture radius corresponding to a target encircled energy fraction
    from the official JWST aperture correction file.

    This function reads the JWST MIRI aperture correction FITS table and selects
    the row corresponding to the specified filter and FULL subarray. It then finds
    the aperture radius whose encircled energy fraction is closest to the requested
    target value.

    Parameters
    ----------
    filter_name : str
        JWST filter name (e.g., 'F1500W', 'F1800W', 'F2100W').
    apcorr_file : str
        Path to the JWST aperture correction FITS file
        (e.g., jwst_miri_apcorr_0010.fits).
    target_eef : float, optional
        Target encircled energy fraction. Default is 0.80.

    Returns
    -------
    aperture_radius_px : float
        Aperture radius in pixels corresponding to the selected encircled energy fraction.
    ee_fraction : float
        Encircled energy fraction associated with the returned aperture radius.

    Raises
    ------
    ValueError
        If no aperture correction file is provided or if the requested filter
        is not found in the file.
    FileNotFoundError
        If the aperture correction file does not exist at the specified path.

    Notes
    -----
    Aperture radii should always be obtained from the official JWST calibration
    files to ensure consistent photometric calibration. This function selects
    the aperture radius whose encircled energy fraction is closest to the
    requested target value rather than requiring an exact match.

    Examples
    --------
    >>> r, ee = get_aperture_radius('F1500W', 'jwst_miri_apcorr_0010.fits')
    >>> print(r, ee)
    """

    if not apcorr_file:
        raise ValueError(
            "An aperture correction file is required (--apcorr path/to/jwst_miri_apcorr_0010.fits). "
            "Download it from JWST CRDS: https://jwst-crds.stsci.edu/"
        )
    if not os.path.exists(apcorr_file):
        raise FileNotFoundError(
            f"Aperture correction file not found: {apcorr_file}\n"
            "Download jwst_miri_apcorr_0010.fits from JWST CRDS."
        )

    fname = filter_name.upper()
    t = fits.open(apcorr_file)[1].data
    mask = ((np.char.upper(t['filter'].astype(str)) == fname) &
            (np.char.upper(t['subarray'].astype(str)) == 'FULL'))
    rows = t[mask]

    if len(rows) == 0:
        available = sorted(set(np.char.upper(t['filter'].astype(str))))
        raise ValueError(
            f"Filter '{fname}' not found in aperture correction file. "
            f"Available filters: {available}"
        )

    idx  = np.argmin(np.abs(rows['eefraction'] - target_eef))
    r_px = float(rows[idx]['radius'])
    ee   = float(rows[idx]['eefraction'])
    print(f"Aperture from correction file: r={r_px:.2f} px, EE={ee:.2f}")
    return r_px, ee


def sky_to_pixel(wcs, ra=None, dec=None, x=None, y=None):
    """Return (x_px, y_px) from sky or pixel input."""
    if ra is not None and dec is not None:
        coord = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame='icrs')
        px = wcs.world_to_pixel(coord)
        return float(px[0]), float(px[1])
    if x is not None and y is not None:
        return float(x), float(y)
    raise ValueError("Provide either (ra, dec) or (x, y)")


def subtract_background(data):
    """2D background subtraction using MMMBackground with sigma clipping."""
    sigma_clip = SigmaClip(sigma=3.0, maxiters=10)
    bkg = Background2D(
        data, box_size=(10, 10), filter_size=(21, 21),
        sigma_clip=sigma_clip,
        bkg_estimator=MMMBackground(),
        bkgrms_estimator=MADStdBackgroundRMS(),
        fill_value=0.0,
    )
    return data - bkg.background, bkg


def aperture_phot(skysub, position, r_px):
    """
    Measure net flux via circular aperture with annulus background subtraction.
    Annulus: r_in=2r, r_out=3r.
    Returns (net_flux_raw, ap, ann) in native MJy/sr*px units.
    Uncertainty is NOT computed here -- it comes from empty apertures instead.
    """
    ap  = CircularAperture(position, r=r_px)
    ann = CircularAnnulus(position, r_in=2 * r_px, r_out=3 * r_px)

    ps = aperture_photometry(skysub, ap)
    pa = aperture_photometry(skysub, ann)

    scale = ap.area / ann.area
    net   = float(ps['aperture_sum']) - float(pa['aperture_sum']) * scale
    return net, ap, ann


def detect_sources(skysub, bkg_rms, fwhm_px=3.0, threshold_sigma=5.0):
    """
    Detect sources in the sky-subtracted cutout using DAOStarFinder.
    Returns an (N, 2) array of (x, y) source positions, or empty array if none found.
    fwhm_px is a conservative estimate; the exact value only affects detection sensitivity.
    """
    from photutils.detection import DAOStarFinder
    try:
        daofind = DAOStarFinder(threshold=threshold_sigma * bkg_rms, fwhm=fwhm_px,
                                exclude_border=True)
        sources = daofind(skysub)
        if sources is None or len(sources) == 0:
            return np.empty((0, 2))
        return np.column_stack([sources['xcentroid'], sources['ycentroid']])
    except Exception:
        return np.empty((0, 2))


def empty_aperture_noise(skysub, bkg_rms, position, r_px, n=N_EMPTY_APERTURES):
    """
    Empirical 1-sigma noise from N randomly placed apertures in source-free regions,
    3r-10r from the target source.

    Before sampling, detect all other sources in the cutout and exclude any candidate
    aperture position that falls within r_px of a detected source. This prevents
    contamination of the noise estimate by flux from neighboring sources, which would
    inflate the measured std and produce overestimated upper limits or underestimated
    SNRs. The sigma-clipped std of the surviving empty apertures is the authoritative
    1-sigma uncertainty used for both detections and upper limits.
    """
    x0, y0 = position
    ny, nx = skysub.shape

    # Detect sources; use the cutout's background rms as the noise scale
    src_xy = detect_sources(skysub, bkg_rms)
    n_src  = len(src_xy)
    if n_src > 0:
        print(f"  Source masking: {n_src} source(s) detected, excluding from empty apertures")

    def overlaps_source(xb, yb):
        """True if (xb, yb) is within r_px of any detected source."""
        if n_src == 0:
            return False
        dists = np.hypot(src_xy[:, 0] - xb, src_xy[:, 1] - yb)
        return bool(np.any(dists < r_px))

    vals = []
    attempts = 0

    while len(vals) < n and attempts < n * 50:
        attempts += 1
        angle = random.uniform(0, 2 * np.pi)
        dist  = random.uniform(3 * r_px, 10 * r_px)
        xb    = x0 + dist * np.cos(angle)
        yb    = y0 + dist * np.sin(angle)
        # Bounds check
        if not (r_px < xb < nx - r_px and r_px < yb < ny - r_px):
            continue
        # Source-free check
        if overlaps_source(xb, yb):
            continue
        v = float(aperture_photometry(skysub, CircularAperture((xb, yb), r=r_px))['aperture_sum'])
        if np.isfinite(v):
            vals.append(v)

    if not vals:
        return np.nan

    clipped = SigmaClip(sigma=3.0, maxiters=10)(vals).compressed()
    if len(clipped) < 5:
        clipped = np.array(vals)
    return float(np.std(clipped, ddof=1))


def to_ujy(raw, ee, pixel_sr=PIXEL_SOLID_ANGLE_SR):
    """
    Convert aperture sum (MJy/sr * pixels) to (uJy, mJy).

    Unit chain:
      raw [MJy/sr * px]
        * pixel_sr [sr/px]   -> [MJy]
        / ee_fraction        -> [MJy]  (aperture corrected)
        * 1e9                -> [mJy]  (1 MJy = 1e6 Jy = 1e9 mJy)
        * 1e3                -> [uJy]
    """
    mJy = raw * pixel_sr / ee * 1e9
    uJy = mJy * 1e3
    return uJy, mJy


def make_plot(skysub, position, r_px, flux_uJy, noise_uJy, filter_name,
              is_detected, output_path):
    """Save diagnostic PNG showing cutout with aperture/annulus and result."""
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib.patches import Circle

        fig, ax = plt.subplots(figsize=(6, 6))
        vmin, vmax = np.nanpercentile(skysub, [1, 99])
        im = ax.imshow(skysub, origin='lower', cmap='inferno',
                       vmin=vmin, vmax=vmax, interpolation='nearest')
        plt.colorbar(im, ax=ax, label='MJy/sr')

        x0, y0 = position
        for rr, color, lw, ls in [
            (r_px,   'cyan',   1.5, '-'),
            (2*r_px, 'yellow', 1.0, '--'),
            (3*r_px, 'yellow', 1.0, '--'),
        ]:
            ax.add_patch(Circle((x0, y0), rr, color=color, fill=False,
                                linewidth=lw, linestyle=ls))
        ax.plot(x0, y0, '+', color='cyan', ms=12, mew=2)

        snr = flux_uJy / noise_uJy if noise_uJy > 0 else 0.0
        if is_detected:
            title = (f"{filter_name}  DETECTED  (SNR={snr:.1f})\n"
                     f"Flux = {flux_uJy:.2f} +/- {noise_uJy:.2f} uJy")
        else:
            ul = 3.0 * noise_uJy
            title = (f"{filter_name}  NON-DETECTION  (SNR={snr:.1f})\n"
                     f"3-sigma UL < {ul:.2f} uJy")

        ax.set_title(title, fontsize=10)
        ax.set_xlabel('x (pixels)')
        ax.set_ylabel('y (pixels)')
        plt.tight_layout()
        plt.savefig(output_path, dpi=150, bbox_inches='tight')
        plt.close()
        print(f"Diagnostic plot saved: {output_path}")
    except Exception as ex:
        print(f"Warning: could not generate plot ({ex})")


def run_photometry(image_path, filter_name, apcorr_file,
                   ra=None, dec=None, x=None, y=None,
                   target_eef=0.80, snr_threshold=3.0, cutout_size=500,
                   output_dir='.', make_plot_flag=False):
    """Main function. Returns a results dict."""
    os.makedirs(output_dir, exist_ok=True)
    filter_name = filter_name.upper()

    print(f"\n{'='*60}")
    print(f"JWST MIRI Aperture Photometry: {filter_name}")
    print(f"{'='*60}")

    # Load image (data only; err array not used for uncertainty)
    data, wcs = load_image(image_path)

    # Source position in full image
    px_x, px_y = sky_to_pixel(wcs, ra=ra, dec=dec, x=x, y=y)
    print(f"Source pixel position: ({px_x:.1f}, {px_y:.1f})")

    # Cutout around source
    ny, nx = data.shape
    x0 = int(np.clip(px_x, cutout_size//2, nx - cutout_size//2))
    y0 = int(np.clip(px_y, cutout_size//2, ny - cutout_size//2))
    co  = Cutout2D(data, (x0, y0), (cutout_size, cutout_size),
                   wcs=wcs, mode='partial', fill_value=0.0)
    pos = co.input_position_cutout

    # Aperture radius from official calibration file
    r_px, ee = get_aperture_radius(filter_name, apcorr_file, target_eef=target_eef)

    # Background subtraction
    print("Subtracting 2D background...")
    skysub, sky = subtract_background(co.data)
    print(f"  Bkg median: {sky.background_median:.4f} MJy/sr")
    print(f"  Bkg RMS:    {sky.background_rms_median:.4f} MJy/sr")

    # Net source flux
    print("Running aperture photometry...")
    net, ap, ann = aperture_phot(skysub, pos, r_px)

    # Empirical noise from source-free empty apertures -- used as the photometric uncertainty
    print(f"Measuring empirical noise ({N_EMPTY_APERTURES} empty apertures, source-free regions)...")
    noise_raw = empty_aperture_noise(skysub, sky.background_rms_median, pos, r_px)

    # Convert to uJy/mJy
    flux_uJy,  flux_mJy  = to_ujy(net,       ee)
    noise_uJy, noise_mJy = (to_ujy(noise_raw, ee) if np.isfinite(noise_raw)
                             else (np.nan, np.nan))
    ul_uJy = 3.0 * noise_uJy
    ul_mJy = 3.0 * noise_mJy

    # SNR based solely on empirical noise
    snr = flux_uJy / noise_uJy if (np.isfinite(noise_uJy) and noise_uJy > 0) else 0.0
    is_detected = snr >= snr_threshold

    # Report
    print(f"\n{'─'*40}")
    print(f"Filter:              {filter_name}")
    print(f"Aperture radius:     {r_px:.2f} px")
    print(f"EE fraction:         {ee:.2f}")
    print(f"Aperture area:       {ap.area:.1f} px^2")
    print(f"Noise (1-sigma):     {noise_uJy:.3f} uJy  (from empty apertures)")
    print(f"SNR:                 {snr:.2f}")

    if is_detected:
        print(f"\nStatus:  *** DETECTED ***  (SNR = {snr:.1f} >= {snr_threshold})")
        print(f"Flux:    {flux_uJy:.3f} +/- {noise_uJy:.3f} uJy")
        print(f"Flux:    {flux_mJy:.6f} +/- {noise_mJy:.6f} mJy")
    else:
        print(f"\nStatus:  NON-DETECTION  (SNR = {snr:.2f} < {snr_threshold})")
        print(f"3-sigma UL:  < {ul_uJy:.3f} uJy")
        print(f"3-sigma UL:  < {ul_mJy:.6f} mJy")
    print(f"{'─'*40}\n")

    if make_plot_flag:
        plot_path = os.path.join(output_dir, f'photometry_{filter_name}.png')
        make_plot(skysub, pos, r_px, flux_uJy, noise_uJy,
                  filter_name, is_detected, plot_path)

    return {
        'filter':              filter_name,
        'aperture_radius_px':  r_px,
        'ee_fraction':         ee,
        'is_detected':         is_detected,
        'snr':                 snr,
        'flux_uJy':            flux_uJy   if is_detected else None,
        'flux_err_uJy':        noise_uJy  if is_detected else None,
        'flux_mJy':            flux_mJy   if is_detected else None,
        'flux_err_mJy':        noise_mJy  if is_detected else None,
        'upper_limit_uJy':     ul_uJy     if not is_detected else None,
        'upper_limit_mJy':     ul_mJy     if not is_detected else None,
        'noise_1sigma_uJy':    noise_uJy,
        'pixel_position':      (px_x, px_y),
    }


def parse_args():
    p = argparse.ArgumentParser(description='JWST MIRI aperture photometry')
    p.add_argument('--image',         required=True)
    p.add_argument('--filter',        required=True)
    p.add_argument('--apcorr',        required=True,
                   help='Path to jwst_miri_apcorr_0010.fits (required)')
    p.add_argument('--ra',            type=float, default=None)
    p.add_argument('--dec',           type=float, default=None)
    p.add_argument('--x',             type=float, default=None)
    p.add_argument('--y',             type=float, default=None)
    p.add_argument('--eef',           type=float, default=0.80,
                   help='Target enclosed energy fraction (default 0.80)')
    p.add_argument('--snr_threshold', type=float, default=3.0)
    p.add_argument('--output_dir',    default='.')
    p.add_argument('--plot',          action='store_true')
    return p.parse_args()


if __name__ == '__main__':
    args = parse_args()
    if args.ra is None and args.x is None:
        print("ERROR: Provide sky coords (--ra/--dec) or pixel coords (--x/--y)")
        sys.exit(1)
    run_photometry(
        image_path=args.image,
        filter_name=args.filter,
        apcorr_file=args.apcorr,
        ra=args.ra, dec=args.dec,
        x=args.x, y=args.y,
        target_eef=args.eef,
        snr_threshold=args.snr_threshold,
        output_dir=args.output_dir,
        make_plot_flag=args.plot,
    )
