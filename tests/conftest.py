"""
Shared fixtures and utilities for EXOP tests.
"""

import pytest
import numpy as np
import pandas as pd
from pathlib import Path
from astropy.io import fits
from astropy.time import Time
import astropy.units as u
import tempfile

# Set matplotlib to use non-interactive backend for tests
import matplotlib
matplotlib.use('Agg')


@pytest.fixture
def temp_fits_dir():
    """Create a temporary directory for FITS files."""
    with tempfile.TemporaryDirectory() as tmpdir:
        yield Path(tmpdir)


@pytest.fixture
def sample_fits_files(temp_fits_dir):
    """Create sample FITS files for testing."""
    files = []

    # Create 5 FITS files with realistic data
    for i in range(5):
        # Create image data (100x100 pixels with Gaussian noise)
        image_data = np.random.normal(1000, 50, (100, 100)).astype(np.float32)

        # Add multiple bright sources (target at (50, 50) and comparison stars)
        y, x = np.mgrid[0:100, 0:100]
        # Target at (50, 50)
        target = 500 * np.exp(-((x - 50)**2 + (y - 50)**2) / 20)
        image_data += target

        # Comparison stars at different positions
        comparison_stars = [
            (20, 20),  # Top-left
            (20, 80),  # Top-right
            (80, 20),  # Bottom-left
            (80, 80),  # Bottom-right
            (30, 70),  # Additional star
        ]
        for (cx, cy) in comparison_stars:
            comp = 400 * np.exp(-((x - cx)**2 + (y - cy)**2) / 20)
            image_data += comp

        # Create FITS header
        header = fits.Header()
        header['SIMPLE'] = True
        header['BITPIX'] = -32
        header['NAXIS'] = 2
        header['NAXIS1'] = 100
        header['NAXIS2'] = 100

        # Add timing information
        obs_time = Time('2023-01-01T00:00:00', format='isot') + i * u.minute  # 1 minute intervals
        # FITS DATE-OBS expects ISO 8601 format with T separator
        header['DATE-OBS'] = obs_time.isot
        header['MJD-OBS'] = obs_time.mjd
        header['EXPTIME'] = 30.0

        # Add target information
        header['TARGET'] = 'HD 209458'
        header['OBJECT'] = 'HD 209458'

        # Add WCS information
        header['CTYPE1'] = 'RA---TAN'
        header['CTYPE2'] = 'DEC--TAN'
        header['CRVAL1'] = 330.794857
        header['CRVAL2'] = 18.884362
        header['CRPIX1'] = 50.0
        header['CRPIX2'] = 50.0
        header['CDELT1'] = 0.000111  # ~0.4 arcsec/pixel
        header['CDELT2'] = 0.000111

        # Add airmass for detrending tests
        header['AIRMASS'] = 1.0 + 0.1 * i

        # Create HDU and save
        hdu = fits.PrimaryHDU(image_data, header=header)
        filepath = temp_fits_dir / f'test_image_{i:02d}.fits'
        hdu.writeto(filepath, overwrite=True)
        files.append(str(filepath))

    return files


@pytest.fixture
def sample_photometry_data():
    """Create sample photometry data for analysis tests."""
    times = np.arange(0, 100, 1)

    # Create realistic differential photometry data
    # Add a transit signal
    transit_depth = 0.02
    transit_center = 50
    transit_width = 5
    transit_signal = -transit_depth / (1 + np.exp((times - transit_center) / transit_width)) + \
                     -transit_depth / (1 + np.exp(-(times - transit_center - transit_width) / transit_width))

    # Add noise
    np.random.seed(42)
    noise = np.random.normal(0, 0.005, len(times))

    data = pd.DataFrame({
        'time': Time('2023-01-01T00:00:00', format='isot').jd + times / 1440,  # Convert to JD
        'flux': 10000 + np.random.normal(0, 100, len(times)),
        'flux_err': np.full(len(times), 50),
        'mag': 10 + noise,
        'mag_err': np.full(len(times), 0.01),
        'background': np.random.normal(100, 10, len(times)),
        'diff_mag': transit_signal + noise,
        'diff_mag_err': np.full(len(times), 0.01),
    })

    return data


def _create_sample_photometry_data():
    """Helper to create sample photometry data."""
    times = np.arange(0, 100, 1)

    # Create realistic differential photometry data
    # Add a transit signal
    transit_depth = 0.02
    transit_center = 50
    transit_width = 5
    transit_signal = -transit_depth / (1 + np.exp((times - transit_center) / transit_width)) + \
                     -transit_depth / (1 + np.exp(-(times - transit_center - transit_width) / transit_width))

    # Add noise
    np.random.seed(42)
    noise = np.random.normal(0, 0.005, len(times))

    data = pd.DataFrame({
        'time': Time('2023-01-01T00:00:00', format='isot').jd + times / 1440,  # Convert to JD
        'flux': 10000 + np.random.normal(0, 100, len(times)),
        'flux_err': np.full(len(times), 50),
        'mag': 10 + noise,
        'mag_err': np.full(len(times), 0.01),
        'background': np.random.normal(100, 10, len(times)),
        'diff_mag': transit_signal + noise,
        'diff_mag_err': np.full(len(times), 0.01),
    })

    return data


@pytest.fixture
def sample_photometry_data_with_outliers():
    """Create sample photometry data with outliers."""
    data = _create_sample_photometry_data()

    # Add some outliers
    data.loc[15, 'diff_mag'] = 0.05  # Bad point
    data.loc[75, 'diff_mag'] = -0.08  # Another bad point

    return data


@pytest.fixture
def sample_photometry_data_with_flags():
    """Create sample photometry data with outlier flags."""
    data = _create_sample_photometry_data()

    # Add outlier flags
    data['outlier'] = False
    data.loc[15, 'outlier'] = True
    data.loc[75, 'outlier'] = True

    return data


@pytest.fixture
def sample_per_image_data():
    """Create sample photometry data with per-image optimization columns."""
    data = _create_sample_photometry_data()

    # Add per-image optimization columns
    data['fwhm'] = np.random.normal(3.0, 0.5, len(data))
    data['aperture_radius'] = data['fwhm'] * 1.3
    data['annulus_inner'] = data['aperture_radius'] * 1.5
    data['annulus_outer'] = data['annulus_inner'] + 3.0

    return data
