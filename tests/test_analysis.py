"""
Tests for timeseries analysis and plotting functionality.
"""

import pytest
import numpy as np
import pandas as pd
from unittest.mock import patch, MagicMock

from exop.analysis import TimeseriesAnalysis, PhotometryPlotter


class TestTimeseriesAnalysisBasic:
    """Test basic timeseries analysis functionality."""

    def test_init_and_data_cleaning(self, sample_photometry_data):
        """Test initialization and automatic data cleaning."""
        analysis = TimeseriesAnalysis(sample_photometry_data)
        assert len(analysis.data) == len(sample_photometry_data)
        assert not analysis.data['time'].isna().any()
        assert not analysis.data['mag'].isna().any()

    def test_calculate_statistics(self, sample_photometry_data):
        """Test statistical calculations."""
        analysis = TimeseriesAnalysis(sample_photometry_data)
        stats = analysis.calculate_statistics('mag')

        assert 'mean' in stats
        assert 'median' in stats
        assert 'std' in stats
        assert 'min' in stats
        assert 'max' in stats
        assert 'rms' in stats
        assert 'n_points' in stats
        assert stats['n_points'] == len(sample_photometry_data)

    def test_statistics_values_reasonable(self, sample_photometry_data):
        """Test that statistics have reasonable values."""
        analysis = TimeseriesAnalysis(sample_photometry_data)
        stats = analysis.calculate_statistics('mag')

        assert stats['min'] <= stats['median'] <= stats['max']
        assert stats['std'] >= 0
        assert stats['rms'] >= 0


class TestTimeseriesBinning:
    """Test binning functionality."""

    def test_bin_timeseries_basic(self, sample_photometry_data):
        """Test basic binning operation."""
        analysis = TimeseriesAnalysis(sample_photometry_data)
        binned = analysis.bin_timeseries(bin_size=5)

        assert len(binned) == len(sample_photometry_data) // 5
        assert 'time' in binned.columns
        assert 'mag' in binned.columns
        assert 'diff_mag' in binned.columns

    def test_bin_includes_error_columns(self, sample_photometry_data):
        """Test that binning includes error columns."""
        analysis = TimeseriesAnalysis(sample_photometry_data)
        binned = analysis.bin_timeseries(bin_size=5)

        assert 'mag_err' in binned.columns
        assert 'diff_mag_err' in binned.columns

    def test_bin_error_propagation(self, sample_photometry_data):
        """Test that error propagation is correct (σ_bin = σ / √N)."""
        analysis = TimeseriesAnalysis(sample_photometry_data)
        bin_size = 5
        binned = analysis.bin_timeseries(bin_size=bin_size)

        # Original error should be 0.01
        original_err = sample_photometry_data['mag_err'].iloc[0]

        # Binned error should be original_err / sqrt(bin_size)
        expected_err = original_err / np.sqrt(bin_size)
        actual_err = binned['mag_err'].iloc[0]

        assert np.isclose(actual_err, expected_err, rtol=0.01)

    def test_bin_excludes_outliers(self, sample_photometry_data_with_flags):
        """Test that binning excludes flagged outliers."""
        analysis = TimeseriesAnalysis(sample_photometry_data_with_flags)

        # Binning excludes outliers
        binned_with_outliers = analysis.bin_timeseries(bin_size=5)
        n_with_outliers = len(binned_with_outliers)

        # The data has 100 points with 2 outliers = 98 good points
        # 98 // 5 = 19 bins
        assert n_with_outliers == 19

    def test_bin_size_validation(self, sample_photometry_data):
        """Test binning with different bin sizes."""
        analysis = TimeseriesAnalysis(sample_photometry_data)

        for bin_size in [2, 5, 10]:
            binned = analysis.bin_timeseries(bin_size=bin_size)
            expected_n_bins = len(sample_photometry_data) // bin_size
            assert len(binned) == expected_n_bins


class TestPeriodSearch:
    """Test period search functionality."""

    def test_period_search_basic(self, sample_photometry_data):
        """Test basic period search."""
        analysis = TimeseriesAnalysis(sample_photometry_data)
        periods, power = analysis.period_search(
            column='mag',
            min_period=0.5,
            max_period=10.0,
            n_periods=100
        )

        assert len(periods) == 100
        assert len(power) == 100
        assert np.all(periods >= 0.5)
        assert np.all(periods <= 10.0)
        assert np.all(power >= 0)

    def test_period_search_with_signal(self):
        """Test period search with known periodic signal."""
        # Create data with known period
        times = np.arange(0, 100, 1)
        true_period = 10.0
        signal = np.sin(2 * np.pi * times / true_period)
        noise = np.random.normal(0, 0.1, len(times))

        data = pd.DataFrame({
            'time': times,
            'mag': signal + noise
        })

        analysis = TimeseriesAnalysis(data)
        periods, power = analysis.period_search(
            column='mag',
            min_period=5.0,
            max_period=20.0,
            n_periods=200
        )

        # Find peak
        max_idx = np.argmax(power)
        detected_period = periods[max_idx]

        # Should detect period close to true_period
        assert abs(detected_period - true_period) < 1.0


class TestFoldLightcurve:
    """Test light curve folding."""

    def test_fold_lightcurve_basic(self, sample_photometry_data):
        """Test basic light curve folding."""
        analysis = TimeseriesAnalysis(sample_photometry_data)
        period = 10.0
        folded = analysis.fold_lightcurve(period, column='mag')

        assert 'phase' in folded.columns
        assert len(folded) == len(sample_photometry_data)
        assert np.all((folded['phase'] >= 0) & (folded['phase'] <= 1))

    def test_fold_creates_valid_phases(self, sample_photometry_data):
        """Test that folding creates valid phase values."""
        analysis = TimeseriesAnalysis(sample_photometry_data)
        period = 5.0
        folded = analysis.fold_lightcurve(period)

        # All phases should be between 0 and 1
        assert np.all(folded['phase'] >= 0)
        assert np.all(folded['phase'] < 1)

    def test_fold_with_custom_t0(self, sample_photometry_data):
        """Test folding with custom reference time."""
        analysis = TimeseriesAnalysis(sample_photometry_data)
        period = 10.0
        t0 = sample_photometry_data['time'].iloc[10]
        folded = analysis.fold_lightcurve(period, t0=t0)

        assert 'phase' in folded.columns
        assert np.all((folded['phase'] >= 0) & (folded['phase'] < 1))


class TestBinData:
    """Test binning for visualization."""

    def test_bin_data_basic(self, sample_photometry_data):
        """Test basic data binning for visualization."""
        analysis = TimeseriesAnalysis(sample_photometry_data)

        # Create dummy phase column
        analysis.data['phase'] = np.linspace(0, 1, len(analysis.data))

        binned = analysis.bin_data(column='mag', n_bins=10, bin_column='phase')

        assert len(binned) <= 10
        assert 'phase' in binned.columns
        assert 'mag_binned' in binned.columns
        assert 'mag_binned_err' in binned.columns

    def test_bin_data_error_calculation(self, sample_photometry_data):
        """Test error propagation in binned data."""
        analysis = TimeseriesAnalysis(sample_photometry_data)
        analysis.data['phase'] = np.linspace(0, 1, len(analysis.data))

        binned = analysis.bin_data(column='mag', n_bins=5)

        # Errors should be smaller than original
        original_std = sample_photometry_data['mag'].std()
        binned_err_mean = binned['mag_binned_err'].mean()

        assert binned_err_mean < original_std


class TestPhotometryPlotter:
    """Test plotting functionality."""

    def test_plotter_init(self, sample_photometry_data):
        """Test plotter initialization."""
        analysis = TimeseriesAnalysis(sample_photometry_data)
        plotter = PhotometryPlotter(analysis)
        assert plotter.analysis is analysis
        assert plotter.target_name is None

    def test_plotter_with_target_name(self, sample_photometry_data):
        """Test plotter initialization with target name."""
        analysis = TimeseriesAnalysis(sample_photometry_data)
        target_name = 'HD 209458'
        plotter = PhotometryPlotter(analysis, target_name=target_name)
        assert plotter.target_name == target_name

    @patch('exop.analysis.plt.subplots')
    def test_plot_lightcurve(self, mock_subplots, sample_photometry_data):
        """Test lightcurve plotting."""
        mock_fig = MagicMock()
        mock_ax = MagicMock()
        mock_subplots.return_value = (mock_fig, mock_ax)

        analysis = TimeseriesAnalysis(sample_photometry_data)
        plotter = PhotometryPlotter(analysis)
        fig = plotter.plot_lightcurve()

        assert fig is not None

    @patch('exop.analysis.plt.subplots')
    def test_plot_periodogram(self, mock_subplots, sample_photometry_data):
        """Test periodogram plotting."""
        mock_fig = MagicMock()
        mock_ax = MagicMock()
        mock_subplots.return_value = (mock_fig, mock_ax)

        analysis = TimeseriesAnalysis(sample_photometry_data)
        plotter = PhotometryPlotter(analysis)
        fig = plotter.plot_periodogram()

        assert fig is not None

    @patch('exop.analysis.plt.subplots')
    def test_plot_folded_lightcurve(self, mock_subplots, sample_photometry_data):
        """Test folded lightcurve plotting."""
        mock_fig = MagicMock()
        mock_ax = MagicMock()
        mock_subplots.return_value = (mock_fig, mock_ax)

        analysis = TimeseriesAnalysis(sample_photometry_data)
        plotter = PhotometryPlotter(analysis)
        fig = plotter.plot_folded_lightcurve(period=10.0)

        assert fig is not None


class TestCleanData:
    """Test data cleaning functionality."""

    def test_removes_nan_values(self):
        """Test that NaN values are removed."""
        data = pd.DataFrame({
            'time': [1, 2, np.nan, 4, 5],
            'mag': [10, 11, 12, 13, 14],
            'flux': [100, 200, 300, np.inf, 500]
        })

        analysis = TimeseriesAnalysis(data)

        # NaN and inf should be removed
        assert len(analysis.data) < len(data)
        assert not analysis.data['time'].isna().any()
        assert not np.isinf(analysis.data['flux']).any()

    def test_sorts_by_time(self, sample_photometry_data):
        """Test that data is sorted by time."""
        # Shuffle the data
        shuffled = sample_photometry_data.sample(frac=1, random_state=42)

        analysis = TimeseriesAnalysis(shuffled)

        # Should be sorted by time
        times = analysis.data['time'].values
        assert np.all(times[:-1] <= times[1:])
