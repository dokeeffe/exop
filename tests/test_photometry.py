"""
Tests for photometry pipeline functionality.
"""

import pytest
import numpy as np
import pandas as pd
from unittest.mock import patch, MagicMock

from exop.fits_io import FITSLoader
from exop.photometry import PhotometryPipeline


class TestPhotometryPipelineInit:
    """Test PhotometryPipeline initialization."""

    def test_init_with_fits_loader(self, sample_fits_files):
        """Test initialization with FITSLoader."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)

        assert pipeline.fits_loader is fits_loader
        assert pipeline.images is None
        assert pipeline.headers is None
        assert pipeline.times is None
        assert pipeline.target_name is None

    def test_load_data(self, sample_fits_files):
        """Test loading data."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        assert pipeline.images is not None
        assert pipeline.headers is not None
        assert pipeline.times is not None
        assert len(pipeline.images) == len(sample_fits_files)
        assert len(pipeline.headers) == len(sample_fits_files)
        assert len(pipeline.times) == len(sample_fits_files)

    def test_load_data_extracts_target_name(self, sample_fits_files):
        """Test that loading data extracts target name."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        assert pipeline.target_name == 'HD 209458'

    def test_load_data_handles_missing_target(self, temp_fits_dir):
        """Test loading data when target name is missing."""
        from astropy.io import fits

        # Create a FITS file without TARGET
        image_data = np.random.normal(1000, 50, (100, 100)).astype(np.float32)
        header = fits.Header()
        header['SIMPLE'] = True
        header['BITPIX'] = -32
        header['NAXIS'] = 2
        header['NAXIS1'] = 100
        header['NAXIS2'] = 100
        header['DATE-OBS'] = '2023-01-01T00:00:00'

        hdu = fits.PrimaryHDU(image_data, header=header)
        filepath = temp_fits_dir / 'no_target.fits'
        hdu.writeto(filepath, overwrite=True)

        fits_loader = FITSLoader([str(filepath)])
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        assert pipeline.target_name is None


class TestEstimateBackground:
    """Test background estimation."""

    def test_estimate_background(self, sample_fits_files):
        """Test background estimation."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()
        pipeline.estimate_background()

        assert len(pipeline.background_maps) == len(sample_fits_files)
        assert all(bg is not None for bg in pipeline.background_maps)

    def test_background_maps_have_data(self, sample_fits_files):
        """Test that background maps contain valid data."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()
        pipeline.estimate_background()

        for bg in pipeline.background_maps:
            assert hasattr(bg, 'background')
            assert bg.background.shape == (100, 100)


class TestSourceDetection:
    """Test source detection."""

    def test_detect_sources(self, sample_fits_files):
        """Test source detection."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()
        pipeline.estimate_background()

        catalog = pipeline.detect_sources()

        assert catalog is not None
        assert len(catalog) > 0

    def test_detect_sources_finds_bright_source(self, sample_fits_files):
        """Test that source detection finds the bright source at (50, 50)."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()
        pipeline.estimate_background()

        catalog = pipeline.detect_sources()

        # Find brightest source
        brightest_idx = np.argmax(catalog.segment_flux)
        x_bright = catalog[brightest_idx].xcentroid
        y_bright = catalog[brightest_idx].ycentroid

        # Should be near (50, 50)
        assert abs(x_bright - 50) < 10
        assert abs(y_bright - 50) < 10


class TestAperturePhotometry:
    """Test aperture photometry."""

    def test_aperture_photometry_timeseries(self, sample_fits_files):
        """Test aperture photometry timeseries."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        results = pipeline.aperture_photometry_timeseries(
            target_coords=(50, 50),
            aperture_radius=5.0,
            use_wcs=False
        )

        assert isinstance(results, pd.DataFrame)
        assert len(results) == len(sample_fits_files)
        assert 'time' in results.columns
        assert 'flux' in results.columns
        assert 'mag' in results.columns

    def test_aperture_photometry_has_required_columns(self, sample_fits_files):
        """Test that aperture photometry has all required columns."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        results = pipeline.aperture_photometry_timeseries(
            target_coords=(50, 50),
            aperture_radius=5.0,
            use_wcs=False
        )

        required_columns = ['time', 'flux', 'flux_err', 'mag', 'mag_err', 'background']
        for col in required_columns:
            assert col in results.columns

    def test_aperture_photometry_times_match_input(self, sample_fits_files):
        """Test that output times match input times."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        results = pipeline.aperture_photometry_timeseries(
            target_coords=(50, 50),
            aperture_radius=5.0,
            use_wcs=False
        )

        # Times should match (approximately, due to JD conversion)
        input_times = [t.jd for t in pipeline.times]
        output_times = results['time'].values

        assert np.allclose(input_times, output_times, atol=1e-4)


class TestApertureOptimization:
    """Test aperture optimization."""

    def test_optimize_aperture_radius(self, sample_fits_files):
        """Test aperture radius optimization."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        aperture_radius, annulus_inner, annulus_outer = pipeline.optimize_aperture_radius(
            target_coords=(50, 50),
            use_wcs=False
        )

        assert aperture_radius > 0
        assert annulus_inner > aperture_radius
        assert annulus_outer > annulus_inner

    def test_optimize_aperture_for_point_source(self, sample_fits_files):
        """Test aperture optimization for point source."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        aperture_radius, _, _ = pipeline.optimize_aperture_radius(
            target_coords=(50, 50),
            target_type='point_source',
            use_wcs=False
        )

        # For point sources, aperture should be ~1.3x FWHM (typically 3-5 pixels)
        assert 2.0 < aperture_radius < 8.0

    def test_optimize_aperture_for_extended_source(self, sample_fits_files):
        """Test aperture optimization for extended source."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        aperture_radius_pt, _, _ = pipeline.optimize_aperture_radius(
            target_coords=(50, 50),
            target_type='point_source',
            use_wcs=False
        )

        aperture_radius_ext, _, _ = pipeline.optimize_aperture_radius(
            target_coords=(50, 50),
            target_type='extended',
            use_wcs=False
        )

        # Extended sources should have larger apertures
        assert aperture_radius_ext > aperture_radius_pt


class TestFWHMEstimation:
    """Test FWHM (seeing) estimation."""

    def test_estimate_seeing_basic(self, sample_fits_files):
        """Test basic FWHM estimation."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        fwhm = pipeline.estimate_seeing(image_idx=0)

        assert fwhm > 0
        assert fwhm < 20  # Reasonable bounds for simulated data

    def test_estimate_seeing_all_images(self, sample_fits_files):
        """Test FWHM estimation for all images."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        # Use parallel estimation (this should cache results)
        fwhm_list = pipeline.estimate_seeing_all_images(n_sources=5, n_jobs=1)

        assert fwhm_list is not None
        assert len(fwhm_list) == len(sample_fits_files)
        assert all(f > 0 for f in fwhm_list)

    def test_fwhm_cache_created(self, sample_fits_files):
        """Test that FWHM cache is created during estimation."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        assert pipeline._fwhm_cache is None

        pipeline.estimate_seeing_all_images(n_sources=5, n_jobs=1)

        assert pipeline._fwhm_cache is not None


class TestPerImageOptimization:
    """Test per-image aperture optimization."""

    def test_aperture_photometry_per_image(self, sample_fits_files):
        """Test aperture photometry with per-image optimization."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        results = pipeline.aperture_photometry_timeseries(
            target_coords=(50, 50),
            aperture_radius=None,
            optimize_per_image=True,
            use_wcs=False
        )

        assert 'fwhm' in results.columns
        assert 'aperture_radius' in results.columns
        assert 'annulus_inner' in results.columns
        assert 'annulus_outer' in results.columns


class TestDifferentialPhotometry:
    """Test differential photometry."""

    def test_differential_photometry_manual(self, sample_fits_files):
        """Test differential photometry with manual reference stars."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        reference_coords = [(40, 40), (60, 60)]

        results = pipeline.differential_photometry(
            target_coords=(50, 50),
            reference_coords=reference_coords,
            aperture_radius=5.0
        )

        assert 'diff_mag' in results.columns
        assert 'diff_mag_err' in results.columns
        assert len(results) == len(sample_fits_files)

    def test_differential_photometry_has_magnitude_columns(self, sample_fits_files):
        """Test that differential photometry has required columns."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        reference_coords = [(40, 40), (60, 60)]

        results = pipeline.differential_photometry(
            target_coords=(50, 50),
            reference_coords=reference_coords,
            aperture_radius=5.0
        )

        required_columns = ['time', 'mag', 'diff_mag', 'diff_mag_err']
        for col in required_columns:
            assert col in results.columns

    def test_differential_photometry_sigma_clip(self, sample_fits_files):
        """Test differential photometry with sigma clipping."""
        fits_loader = FITSLoader(sample_fits_files)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        reference_coords = [(40, 40), (60, 60)]

        results = pipeline.differential_photometry(
            target_coords=(50, 50),
            reference_coords=reference_coords,
            aperture_radius=5.0,
            sigma_clip=3.0
        )

        # Should have outlier column if sigma_clip is used
        if 'outlier' in results.columns:
            assert results['outlier'].dtype == bool
