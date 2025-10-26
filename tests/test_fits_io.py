"""
Tests for FITS file I/O functionality.
"""

import pytest
from pathlib import Path
from astropy.io import fits
from astropy.time import Time
import numpy as np

from exop.fits_io import FITSLoader


class TestFITSLoaderBasic:
    """Test basic FITS loading functionality."""

    def test_init_with_valid_files(self, sample_fits_files):
        """Test initialization with valid FITS files."""
        loader = FITSLoader(sample_fits_files)
        assert len(loader.file_paths) == len(sample_fits_files)

    def test_init_with_missing_file(self, temp_fits_dir):
        """Test that initialization fails with missing files."""
        nonexistent_file = str(temp_fits_dir / 'nonexistent.fits')
        with pytest.raises(FileNotFoundError):
            FITSLoader([nonexistent_file])

    def test_init_with_invalid_fits(self, temp_fits_dir):
        """Test that initialization fails with invalid FITS files."""
        # Create an invalid FITS file
        invalid_file = temp_fits_dir / 'invalid.fits'
        invalid_file.write_text('This is not a FITS file')

        with pytest.raises(ValueError, match='Invalid FITS file'):
            FITSLoader([str(invalid_file)])

    def test_load_image_data(self, sample_fits_files):
        """Test loading image data from FITS file."""
        loader = FITSLoader(sample_fits_files)
        data, header = loader.load_image_data(sample_fits_files[0])

        assert data.shape == (100, 100)
        assert isinstance(data, np.ndarray)
        assert data.dtype == np.float64
        assert 'TARGET' in header
        assert header['TARGET'] == 'HD 209458'

    def test_load_all_images(self, sample_fits_files):
        """Test loading all images."""
        loader = FITSLoader(sample_fits_files)
        images, headers = loader.load_all_images()

        assert len(images) == len(sample_fits_files)
        assert len(headers) == len(sample_fits_files)
        assert all(img.shape == (100, 100) for img in images)
        assert all(isinstance(h, fits.Header) for h in headers)


class TestFITSLoaderTargetName:
    """Test target name extraction."""

    def test_get_target_name_from_target_keyword(self, sample_fits_files):
        """Test extraction of target name from TARGET keyword."""
        loader = FITSLoader(sample_fits_files)
        target_name = loader.get_target_name()
        assert target_name == 'HD 209458'

    def test_get_target_name_missing(self, temp_fits_dir):
        """Test that get_target_name returns None when no target found."""
        # Create a FITS file without TARGET keyword
        image_data = np.random.normal(1000, 50, (100, 100)).astype(np.float32)
        header = fits.Header()
        header['SIMPLE'] = True
        header['BITPIX'] = -32
        header['NAXIS'] = 2
        header['NAXIS1'] = 100
        header['NAXIS2'] = 100

        hdu = fits.PrimaryHDU(image_data, header=header)
        filepath = temp_fits_dir / 'no_target.fits'
        hdu.writeto(filepath, overwrite=True)

        loader = FITSLoader([str(filepath)])
        target_name = loader.get_target_name()
        assert target_name is None

    def test_get_target_name_filters_unknown(self, temp_fits_dir):
        """Test that get_target_name filters out 'UNKNOWN' values."""
        image_data = np.random.normal(1000, 50, (100, 100)).astype(np.float32)
        header = fits.Header()
        header['SIMPLE'] = True
        header['BITPIX'] = -32
        header['NAXIS'] = 2
        header['NAXIS1'] = 100
        header['NAXIS2'] = 100
        header['TARGET'] = 'UNKNOWN'

        hdu = fits.PrimaryHDU(image_data, header=header)
        filepath = temp_fits_dir / 'unknown_target.fits'
        hdu.writeto(filepath, overwrite=True)

        loader = FITSLoader([str(filepath)])
        target_name = loader.get_target_name()
        assert target_name is None


class TestFITSLoaderObservationTimes:
    """Test observation time extraction."""

    def test_get_observation_times(self, sample_fits_files):
        """Test extraction of observation times."""
        loader = FITSLoader(sample_fits_files)
        times = loader.get_observation_times()

        assert len(times) == len(sample_fits_files)
        assert all(isinstance(t, Time) for t in times)

        # Times should be monotonically increasing
        jd_values = [t.jd for t in times]
        assert all(jd_values[i] <= jd_values[i + 1] for i in range(len(jd_values) - 1))

    def test_observation_time_intervals(self, sample_fits_files):
        """Test that observation times have expected intervals."""
        loader = FITSLoader(sample_fits_files)
        times = loader.get_observation_times()

        # Convert to minutes for easier comparison
        time_diffs = np.diff([t.jd for t in times]) * 86400 / 60  # convert to minutes

        # Should be ~1 minute apart
        assert np.allclose(time_diffs, 1, atol=0.1)


class TestFITSLoaderEdgeCases:
    """Test edge cases and error handling."""

    def test_empty_file_list(self):
        """Test handling of empty file list."""
        loader = FITSLoader([])
        target_name = loader.get_target_name()
        assert target_name is None

    def test_multiple_extensions(self, temp_fits_dir):
        """Test loading from specific FITS extension."""
        # Create multi-extension FITS file
        primary_data = np.random.normal(1000, 50, (100, 100)).astype(np.float32)
        ext_data = np.random.normal(2000, 50, (100, 100)).astype(np.float32)

        header = fits.Header()
        header['TARGET'] = 'TEST'

        primary_hdu = fits.PrimaryHDU(primary_data, header=header)
        ext_hdu = fits.ImageHDU(ext_data)

        hdul = fits.HDUList([primary_hdu, ext_hdu])
        filepath = temp_fits_dir / 'multi_ext.fits'
        hdul.writeto(filepath, overwrite=True)

        loader = FITSLoader([str(filepath)])
        data, header = loader.load_image_data(str(filepath), extension=0)
        assert data.shape == (100, 100)

    def test_path_as_string_or_pathlib(self, sample_fits_files):
        """Test that both string and Path objects work."""
        # String paths
        loader1 = FITSLoader(sample_fits_files)
        assert len(loader1.file_paths) == len(sample_fits_files)

        # Path objects
        loader2 = FITSLoader([Path(f) for f in sample_fits_files])
        assert len(loader2.file_paths) == len(sample_fits_files)
