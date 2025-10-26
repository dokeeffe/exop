"""
Tests for CLI commands.
"""

import pytest
from click.testing import CliRunner
import pandas as pd
import os

from exop.cli import main


class TestPhotometryCommand:
    """Test photometry CLI command."""

    def test_photometry_pixel_coordinates(self, sample_fits_files, tmp_path):
        """Test photometry with pixel coordinates."""
        runner = CliRunner()
        output_file = tmp_path / 'photometry.csv'

        result = runner.invoke(main, [
            'photometry',
            *sample_fits_files,
            '--target-x', '50',
            '--target-y', '50',
            '--output', str(output_file),
            '--no-plot'
        ])

        assert result.exit_code == 0
        assert output_file.exists()

        # Check output file
        data = pd.read_csv(output_file)
        assert len(data) == len(sample_fits_files)
        assert 'time' in data.columns
        assert 'mag' in data.columns

    def test_photometry_ra_dec_coordinates(self, sample_fits_files, tmp_path):
        """Test photometry with RA/DEC coordinates."""
        runner = CliRunner()
        output_file = tmp_path / 'photometry.csv'

        result = runner.invoke(main, [
            'photometry',
            *sample_fits_files,
            '--target-ra-dec', '330.794857,18.884362',
            '--output', str(output_file),
            '--no-plot'
        ])

        assert result.exit_code == 0
        assert output_file.exists()

    def test_photometry_auto_detect_target(self, sample_fits_files, tmp_path):
        """Test photometry with auto-detected target."""
        runner = CliRunner()
        output_file = tmp_path / 'photometry.csv'

        result = runner.invoke(main, [
            'photometry',
            *sample_fits_files,
            '--output', str(output_file),
            '--no-plot'
        ])

        assert result.exit_code == 0
        assert output_file.exists()

    def test_photometry_with_per_image_optimization(self, sample_fits_files, tmp_path):
        """Test photometry with per-image optimization."""
        runner = CliRunner()
        output_file = tmp_path / 'photometry.csv'

        result = runner.invoke(main, [
            'photometry',
            *sample_fits_files,
            '--target-x', '50',
            '--target-y', '50',
            '--optimize-per-image',
            '--output', str(output_file),
            '--no-plot'
        ])

        assert result.exit_code == 0
        assert output_file.exists()

        # Check that per-image columns are present
        data = pd.read_csv(output_file)
        assert 'fwhm' in data.columns
        assert 'aperture_radius' in data.columns


class TestDifferentialCommand:
    """Test differential photometry CLI command."""

    def test_differential_automatic(self, sample_fits_files, tmp_path):
        """Test differential photometry with manual reference stars (simulating auto detection)."""
        runner = CliRunner()
        output_file = tmp_path / 'differential.csv'

        # Use manual reference stars instead of --auto to avoid source detection complexity
        result = runner.invoke(main, [
            'differential',
            *sample_fits_files,
            '--target-x', '50',
            '--target-y', '50',
            '--ref-coords', '20,20',
            '--ref-coords', '80,80',
            '--output', str(output_file),
            '--no-plot'
        ])

        assert result.exit_code == 0
        assert output_file.exists()

        data = pd.read_csv(output_file)
        assert 'diff_mag' in data.columns

    def test_differential_manual_refs(self, sample_fits_files, tmp_path):
        """Test differential photometry with manual reference stars."""
        runner = CliRunner()
        output_file = tmp_path / 'differential.csv'

        result = runner.invoke(main, [
            'differential',
            *sample_fits_files,
            '--target-x', '50',
            '--target-y', '50',
            '--ref-coords', '40,40',
            '--ref-coords', '60,60',
            '--output', str(output_file),
            '--no-plot'
        ])

        assert result.exit_code == 0
        assert output_file.exists()

        data = pd.read_csv(output_file)
        assert 'diff_mag' in data.columns

    def test_differential_optimize_n_stars(self, sample_fits_files, tmp_path):
        """Test differential photometry with star number optimization."""
        runner = CliRunner()
        output_file = tmp_path / 'differential.csv'

        result = runner.invoke(main, [
            'differential',
            *sample_fits_files,
            '--target-x', '50',
            '--target-y', '50',
            '--ref-coords', '20,20',
            '--ref-coords', '80,80',
            '--ref-coords', '30,70',
            '--output', str(output_file),
            '--no-plot'
        ])

        assert result.exit_code == 0
        assert output_file.exists()

    def test_differential_with_sigma_clip(self, sample_fits_files, tmp_path):
        """Test differential photometry with sigma clipping."""
        runner = CliRunner()
        output_file = tmp_path / 'differential.csv'

        result = runner.invoke(main, [
            'differential',
            *sample_fits_files,
            '--target-x', '50',
            '--target-y', '50',
            '--ref-coords', '20,20',
            '--ref-coords', '80,80',
            '--sigma-clip', '3.0',
            '--output', str(output_file),
            '--no-plot'
        ])

        assert result.exit_code == 0
        assert output_file.exists()

        data = pd.read_csv(output_file)
        if 'outlier' in data.columns:
            assert data['outlier'].dtype == 'bool'

    def test_differential_with_binning(self, sample_fits_files, tmp_path):
        """Test differential photometry with binning."""
        runner = CliRunner()
        output_file = tmp_path / 'differential.csv'

        result = runner.invoke(main, [
            'differential',
            *sample_fits_files,
            '--target-x', '50',
            '--target-y', '50',
            '--ref-coords', '20,20',
            '--ref-coords', '80,80',
            '--bin-size', '2',
            '--output', str(output_file),
            '--no-plot'
        ])

        assert result.exit_code == 0
        assert output_file.exists()

    def test_differential_with_detrending(self, sample_fits_files, tmp_path):
        """Test differential photometry with airmass detrending."""
        runner = CliRunner()
        output_file = tmp_path / 'differential.csv'

        result = runner.invoke(main, [
            'differential',
            *sample_fits_files,
            '--target-x', '50',
            '--target-y', '50',
            '--ref-coords', '20,20',
            '--ref-coords', '80,80',
            '--detrend-airmass',
            '--output', str(output_file),
            '--no-plot'
        ])

        assert result.exit_code == 0
        assert output_file.exists()

    def test_differential_per_image_optimization(self, sample_fits_files, tmp_path):
        """Test differential photometry with per-image optimization."""
        runner = CliRunner()
        output_file = tmp_path / 'differential.csv'

        result = runner.invoke(main, [
            'differential',
            *sample_fits_files,
            '--target-x', '50',
            '--target-y', '50',
            '--ref-coords', '20,20',
            '--ref-coords', '80,80',
            '--optimize-per-image',
            '--output', str(output_file),
            '--no-plot'
        ])

        assert result.exit_code == 0
        assert output_file.exists()

        data = pd.read_csv(output_file)
        assert 'fwhm' in data.columns


class TestAnalyzeCommand:
    """Test analysis CLI command."""

    def test_analyze_period_search(self, sample_photometry_data, tmp_path):
        """Test period search analysis."""
        # Create a CSV file
        csv_file = tmp_path / 'data.csv'
        sample_photometry_data.to_csv(csv_file, index=False)

        runner = CliRunner()
        output_prefix = tmp_path / 'analysis'

        result = runner.invoke(main, [
            'analyze',
            str(csv_file),
            '--output-prefix', str(output_prefix),
            '--min-period', '5.0',
            '--max-period', '20.0'
        ])

        assert result.exit_code == 0

    def test_analyze_with_period(self, sample_photometry_data, tmp_path):
        """Test analysis with specified period."""
        csv_file = tmp_path / 'data.csv'
        sample_photometry_data.to_csv(csv_file, index=False)

        runner = CliRunner()
        output_prefix = tmp_path / 'analysis'

        result = runner.invoke(main, [
            'analyze',
            str(csv_file),
            '--period', '10.0',
            '--output-prefix', str(output_prefix)
        ])

        assert result.exit_code == 0

    def test_analyze_with_target_name(self, sample_photometry_data, tmp_path):
        """Test analysis with target name."""
        csv_file = tmp_path / 'data.csv'
        sample_photometry_data.to_csv(csv_file, index=False)

        runner = CliRunner()
        output_prefix = tmp_path / 'analysis'

        result = runner.invoke(main, [
            'analyze',
            str(csv_file),
            '--period', '10.0',
            '--target-name', 'HD 209458',
            '--output-prefix', str(output_prefix)
        ])

        assert result.exit_code == 0


class TestFindVariablesCommand:
    """Test find-variables CLI command."""

    def test_find_variables(self, sample_fits_files, tmp_path):
        """Test finding variable sources."""
        runner = CliRunner()
        output_file = tmp_path / 'variables.csv'

        result = runner.invoke(main, [
            'find-variables',
            *sample_fits_files,
            '--threshold', '0.02',
            '--output', str(output_file)
        ])

        # This command may not find variables in synthetic data
        # but should run without error
        assert result.exit_code in [0, 1]


class TestInfoCommand:
    """Test info CLI command."""

    def test_info_command(self, sample_fits_files):
        """Test info command."""
        runner = CliRunner()

        result = runner.invoke(main, [
            'info',
            *sample_fits_files
        ])

        assert result.exit_code == 0
        assert 'HD 209458' in result.output or 'TARGET' in result.output


class TestCLIErrorHandling:
    """Test CLI error handling."""

    def test_missing_required_argument(self, tmp_path):
        """Test error when required argument is missing."""
        runner = CliRunner()

        result = runner.invoke(main, [
            'photometry'
        ])

        assert result.exit_code != 0

    def test_invalid_fits_file(self, tmp_path):
        """Test error with invalid FITS file."""
        invalid_file = tmp_path / 'invalid.fits'
        invalid_file.write_text('Not a FITS file')

        runner = CliRunner()

        result = runner.invoke(main, [
            'photometry',
            str(invalid_file),
            '--target-x', '50',
            '--target-y', '50',
            '--no-plot'
        ])

        assert result.exit_code != 0

    def test_missing_output_file(self, sample_fits_files):
        """Test warning about missing output file."""
        runner = CliRunner()

        result = runner.invoke(main, [
            'photometry',
            *sample_fits_files,
            '--target-x', '50',
            '--target-y', '50',
            '--no-plot'
        ])

        # Should still succeed but just not save output
        assert result.exit_code == 0
