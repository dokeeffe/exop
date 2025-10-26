"""
Timeseries analysis and plotting utilities.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from typing import Optional, Tuple, List, Dict, Any
from scipy import signal
from scipy.optimize import curve_fit


class TimeseriesAnalysis:
    """Analysis tools for photometric timeseries data."""
    
    def __init__(self, data: pd.DataFrame):
        """
        Initialize with photometry data.
        
        Parameters
        ----------
        data : pandas.DataFrame
            Photometry data with time, flux/mag columns
        """
        self.data = data.copy()
        self.clean_data()
        
    def clean_data(self) -> None:
        """Remove invalid data points (NaN, inf)."""
        # Remove rows with NaN or inf values in critical columns
        critical_cols = ['time', 'flux', 'mag']
        for col in critical_cols:
            if col in self.data.columns:
                # Convert to numeric, coercing errors to NaN
                self.data[col] = pd.to_numeric(self.data[col], errors='coerce')
                # Now safely check for finite values
                finite_mask = np.isfinite(self.data[col].astype(float))
                self.data = self.data[finite_mask]
        
        # Sort by time
        if 'time' in self.data.columns:
            self.data = self.data.sort_values('time').reset_index(drop=True)
    
    def calculate_statistics(self, column: str = 'mag') -> Dict[str, float]:
        """
        Calculate basic statistics for a data column.
        
        Parameters
        ----------
        column : str, optional
            Column to analyze (default: 'mag')
            
        Returns
        -------
        stats : dict
            Dictionary of statistics
        """
        values = self.data[column].dropna()
        
        stats = {
            'mean': np.mean(values),
            'median': np.median(values),
            'std': np.std(values),
            'min': np.min(values),
            'max': np.max(values),
            'range': np.max(values) - np.min(values),
            'rms': np.sqrt(np.mean(values**2)),
            'n_points': len(values)
        }
        
        return stats
    
    def detect_outliers(self, column: str = 'mag', 
                       sigma_threshold: float = 3.0) -> pd.DataFrame:
        """
        Detect outliers using sigma clipping.
        
        Parameters
        ----------
        column : str, optional
            Column to analyze (default: 'mag')
        sigma_threshold : float, optional
            Sigma threshold for outlier detection (default: 3.0)
            
        Returns
        -------
        outliers : pandas.DataFrame
            DataFrame containing outlier points
        """
        values = self.data[column]
        mean_val = np.mean(values)
        std_val = np.std(values)
        
        outlier_mask = np.abs(values - mean_val) > sigma_threshold * std_val
        
        return self.data[outlier_mask]
    
    def remove_outliers(self, column: str = 'mag', 
                       sigma_threshold: float = 3.0) -> None:
        """
        Remove outliers from the dataset.
        
        Parameters
        ----------
        column : str, optional
            Column to analyze (default: 'mag')
        sigma_threshold : float, optional
            Sigma threshold for outlier detection (default: 3.0)
        """
        values = self.data[column]
        mean_val = np.mean(values)
        std_val = np.std(values)
        
        outlier_mask = np.abs(values - mean_val) <= sigma_threshold * std_val
        self.data = self.data[outlier_mask].reset_index(drop=True)
    
    def detrend(self, column: str = 'mag', method: str = 'linear') -> None:
        """
        Remove trends from the data.
        
        Parameters
        ----------
        column : str, optional
            Column to detrend (default: 'mag')
        method : str, optional
            Detrending method: 'linear', 'polynomial', 'median' (default: 'linear')
        """
        time = self.data['time'].values
        values = self.data[column].values
        
        if method == 'linear':
            # Linear detrending
            coeffs = np.polyfit(time, values, 1)
            trend = np.polyval(coeffs, time)
            
        elif method == 'polynomial':
            # Polynomial detrending (degree 2)
            coeffs = np.polyfit(time, values, 2)
            trend = np.polyval(coeffs, time)
            
        elif method == 'median':
            # Running median detrending
            window_size = max(5, len(values) // 20)  # Adaptive window size
            trend = signal.medfilt(values, kernel_size=window_size)
            
        else:
            raise ValueError(f"Unknown detrending method: {method}")
        
        # Subtract trend
        detrended_column = f"{column}_detrended"
        self.data[detrended_column] = values - trend
        self.data[f"{column}_trend"] = trend

    def bin_timeseries(self, bin_size: int = 5, columns: Optional[List[str]] = None) -> pd.DataFrame:
        """
        Bin consecutive data points to reduce noise in timeseries.

        Parameters
        ----------
        bin_size : int, optional
            Number of consecutive points to bin together (default: 5)
        columns : list of str, optional
            Columns to bin (default: ['time', 'mag', 'flux', 'diff_mag'])

        Returns
        -------
        binned_data : pandas.DataFrame
            Binned data with reduced noise
        """
        if columns is None:
            # Auto-detect which columns to bin (base columns, not error columns)
            columns = []
            if 'time' in self.data.columns:
                columns.append('time')
            if 'mag' in self.data.columns:
                columns.append('mag')
            if 'flux' in self.data.columns:
                columns.append('flux')
            if 'diff_mag' in self.data.columns:
                columns.append('diff_mag')

        # Check for outlier column
        has_outliers = 'outlier' in self.data.columns

        # Filter out outliers for binning if present
        if has_outliers:
            data_to_bin = self.data[~self.data['outlier']].copy()
        else:
            data_to_bin = self.data.copy()

        n_bins = len(data_to_bin) // bin_size
        binned_data = []

        for i in range(n_bins):
            start_idx = i * bin_size
            end_idx = (i + 1) * bin_size
            chunk = data_to_bin.iloc[start_idx:end_idx]

            binned_row = {}
            # Bin main columns
            for col in columns:
                if col in chunk.columns:
                    binned_row[col] = np.nanmean(chunk[col])

            # Bin error columns with proper error propagation: σ_bin = σ / sqrt(N)
            for col in columns:
                err_col = f"{col}_err"
                if err_col in chunk.columns:
                    binned_row[err_col] = np.nanmean(chunk[err_col]) / np.sqrt(bin_size)

            binned_data.append(binned_row)

        binned_df = pd.DataFrame(binned_data)

        # Report statistics
        rms_before = np.nanstd(data_to_bin[columns[1]]) if len(columns) > 1 else 0
        rms_after = np.nanstd(binned_df[columns[1]]) if len(columns) > 1 and len(binned_df) > 0 else 0

        print(f"\nBinning statistics:")
        print(f"  Bin size: {bin_size} points")
        print(f"  Points before: {len(data_to_bin)}")
        print(f"  Points after: {len(binned_df)}")
        print(f"  Expected noise reduction: {np.sqrt(bin_size):.2f}×")
        if rms_before > 0:
            print(f"  RMS before: {rms_before:.4f}")
            print(f"  RMS after: {rms_after:.4f}")
            print(f"  Actual noise reduction: {rms_before/rms_after:.2f}×")

        return binned_df

    def period_search(self, column: str = 'mag', 
                     min_period: float = 0.1, 
                     max_period: float = 10.0,
                     n_periods: int = 1000) -> Tuple[np.ndarray, np.ndarray]:
        """
        Search for periodic signals using Lomb-Scargle periodogram.
        
        Parameters
        ----------
        column : str, optional
            Column to analyze (default: 'mag')
        min_period : float, optional
            Minimum period in days (default: 0.1)
        max_period : float, optional
            Maximum period in days (default: 10.0)
        n_periods : int, optional
            Number of periods to test (default: 1000)
            
        Returns
        -------
        periods : numpy.ndarray
            Array of test periods
        power : numpy.ndarray
            Lomb-Scargle power spectrum
        """
        time = self.data['time'].values
        values = self.data[column].values
        
        # Convert periods to frequencies
        frequencies = np.linspace(1/max_period, 1/min_period, n_periods)
        
        # Calculate Lomb-Scargle periodogram
        power = signal.lombscargle(time, values - np.mean(values), frequencies)
        periods = 1 / frequencies
        
        return periods, power
    
    def fold_lightcurve(self, period: float, column: str = 'mag',
                       t0: Optional[float] = None) -> pd.DataFrame:
        """
        Fold the lightcurve at a given period.
        
        Parameters
        ----------
        period : float
            Period in days
        column : str, optional
            Column to fold (default: 'mag')
        t0 : float, optional
            Reference time (default: minimum time)
            
        Returns
        -------
        folded_data : pandas.DataFrame
            Folded lightcurve data
        """
        if t0 is None:
            t0 = self.data['time'].min()
        
        # Calculate phase
        phase = ((self.data['time'] - t0) % period) / period
        
        # Create folded dataset
        folded_data = self.data.copy()
        folded_data['phase'] = phase
        folded_data = folded_data.sort_values('phase').reset_index(drop=True)
        
        return folded_data
    
    def bin_data(self, column: str = 'mag', n_bins: int = 50,
                bin_column: str = 'phase') -> pd.DataFrame:
        """
        Bin data for cleaner visualization.
        
        Parameters
        ----------
        column : str, optional
            Column to bin (default: 'mag')
        n_bins : int, optional
            Number of bins (default: 50)
        bin_column : str, optional
            Column to use for binning (default: 'phase')
            
        Returns
        -------
        binned_data : pandas.DataFrame
            Binned data
        """
        bin_edges = np.linspace(self.data[bin_column].min(), 
                               self.data[bin_column].max(), 
                               n_bins + 1)
        bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
        
        binned_values = []
        binned_errors = []
        
        for i in range(n_bins):
            mask = ((self.data[bin_column] >= bin_edges[i]) & 
                   (self.data[bin_column] < bin_edges[i+1]))
            
            if np.sum(mask) > 0:
                bin_data = self.data[mask][column]
                binned_values.append(np.mean(bin_data))
                binned_errors.append(np.std(bin_data) / np.sqrt(len(bin_data)))
            else:
                binned_values.append(np.nan)
                binned_errors.append(np.nan)
        
        return pd.DataFrame({
            bin_column: bin_centers,
            f'{column}_binned': binned_values,
            f'{column}_binned_err': binned_errors
        })


class PhotometryPlotter:
    """Plotting utilities for photometry data."""

    def __init__(self, analysis: TimeseriesAnalysis, target_name: Optional[str] = None):
        """
        Initialize with analysis object.

        Parameters
        ----------
        analysis : TimeseriesAnalysis
            Analysis object containing the data
        target_name : str, optional
            Name of the target star for plot titles (default: None)
        """
        self.analysis = analysis
        self.target_name = target_name
        
    def plot_lightcurve(self, column: str = 'mag',
                       figsize: Tuple[int, int] = (12, 6),
                       show_outliers: bool = True) -> Figure:
        """
        Plot the raw lightcurve with optional airmass overlay.

        Parameters
        ----------
        column : str, optional
            Column to plot (default: 'mag')
        figsize : tuple, optional
            Figure size (default: (12, 6))
        show_outliers : bool, optional
            Highlight outliers (default: True)

        Returns
        -------
        fig : matplotlib.figure.Figure
            Figure object
        """
        data = self.analysis.data

        # Check if airmass data is available
        has_airmass = 'airmass' in data.columns

        if has_airmass:
            fig, ax = plt.subplots(figsize=figsize)
            ax2 = ax.twinx()
        else:
            fig, ax = plt.subplots(figsize=figsize)

        # Check if outliers are already flagged (from sigma clipping)
        has_outlier_column = 'outlier' in data.columns

        if has_outlier_column:
            # Use pre-flagged outliers from sigma clipping
            good_data = data[~data['outlier']]
            outlier_data = data[data['outlier']]

            # Plot good data
            ax.errorbar(good_data['time'], good_data[column],
                       yerr=good_data.get(f'{column}_err', None),
                       fmt='o', markersize=3, alpha=0.7, label='Data')

            # Highlight outliers
            if show_outliers and len(outlier_data) > 0:
                ax.scatter(outlier_data['time'], outlier_data[column],
                          color='red', s=50, marker='x', alpha=0.8,
                          linewidths=2, label=f'Outliers ({len(outlier_data)})')
        else:
            # No pre-flagged outliers, plot all data
            ax.errorbar(data['time'], data[column],
                       yerr=data.get(f'{column}_err', None),
                       fmt='o', markersize=3, alpha=0.7, label='Data')

            # Highlight outliers if requested using built-in detection
            if show_outliers:
                outliers = self.analysis.detect_outliers(column)
                if len(outliers) > 0:
                    ax.scatter(outliers['time'], outliers[column],
                              color='red', s=20, alpha=0.8, label='Outliers')

        ax.set_xlabel('Time (JD)')
        ax.set_ylabel(column.capitalize(), color='black')
        ax.tick_params(axis='y', labelcolor='black')

        # Build title with target name if available
        if self.target_name:
            ax.set_title(f'Lightcurve - {self.target_name}')
        else:
            ax.set_title('Lightcurve')

        ax.grid(True, alpha=0.3)

        # Set Y-axis limits based on good data only (excluding outliers)
        if has_outlier_column and len(good_data) > 0:
            y_data = good_data[column]
            y_finite = y_data[np.isfinite(y_data)]
            if len(y_finite) > 0:
                y_min, y_max = np.min(y_finite), np.max(y_finite)
                y_range = y_max - y_min
                margin = 0.1 * y_range if y_range > 0 else 0.1
                ax.set_ylim(y_min - margin, y_max + margin)

        # Invert y-axis for magnitudes
        if 'mag' in column:
            ax.invert_yaxis()

        # Plot airmass on secondary axis if available
        if has_airmass:
            airmass_data = data['airmass'].dropna()
            if len(airmass_data) > 0:
                # Plot airmass as dotted line on right axis
                ax2.plot(data['time'], data['airmass'],
                        linestyle=':', color='purple', linewidth=2,
                        alpha=0.6, label='Airmass')
                ax2.set_ylabel('Airmass', color='purple')
                ax2.tick_params(axis='y', labelcolor='purple')

                # Add airmass to legend
                lines1, labels1 = ax.get_legend_handles_labels()
                lines2, labels2 = ax2.get_legend_handles_labels()
                ax.legend(lines1 + lines2, labels1 + labels2, loc='best')
        else:
            ax.legend()

        plt.tight_layout()
        return fig
    
    def plot_periodogram(self, column: str = 'mag',
                        min_period: float = 0.1,
                        max_period: float = 10.0,
                        figsize: Tuple[int, int] = (12, 6)) -> Figure:
        """
        Plot the Lomb-Scargle periodogram.
        
        Parameters
        ----------
        column : str, optional
            Column to analyze (default: 'mag')
        min_period : float, optional
            Minimum period in days (default: 0.1)
        max_period : float, optional
            Maximum period in days (default: 10.0)
        figsize : tuple, optional
            Figure size (default: (12, 6))
            
        Returns
        -------
        fig : matplotlib.figure.Figure
            Figure object
        """
        periods, power = self.analysis.period_search(column, min_period, max_period)
        
        fig, ax = plt.subplots(figsize=figsize)
        
        ax.plot(periods, power, 'b-', linewidth=1)
        ax.set_xlabel('Period (days)')
        ax.set_ylabel('Lomb-Scargle Power')

        # Build title with target name if available
        if self.target_name:
            ax.set_title(f'Periodogram - {self.target_name}')
        else:
            ax.set_title('Periodogram')

        ax.grid(True, alpha=0.3)
        ax.set_xscale('log')
        
        # Mark highest peak
        max_idx = np.argmax(power)
        best_period = periods[max_idx]
        ax.axvline(best_period, color='red', linestyle='--', 
                  label=f'Best period: {best_period:.4f} d')
        ax.legend()
        
        plt.tight_layout()
        return fig
    
    def plot_folded_lightcurve(self, period: float, column: str = 'mag',
                              figsize: Tuple[int, int] = (10, 6),
                              show_binned: bool = True) -> Figure:
        """
        Plot the phase-folded lightcurve.
        
        Parameters
        ----------
        period : float
            Period for folding (days)
        column : str, optional
            Column to plot (default: 'mag')
        figsize : tuple, optional
            Figure size (default: (10, 6))
        show_binned : bool, optional
            Show binned data overlay (default: True)
            
        Returns
        -------
        fig : matplotlib.figure.Figure
            Figure object
        """
        folded_data = self.analysis.fold_lightcurve(period, column)
        
        fig, ax = plt.subplots(figsize=figsize)
        
        # Plot individual points
        ax.errorbar(folded_data['phase'], folded_data[column],
                   yerr=folded_data.get(f'{column}_err', None),
                   fmt='o', markersize=3, alpha=0.5, label='Individual points')
        
        # Plot binned data if requested
        if show_binned:
            # Temporarily update analysis data for binning
            original_data = self.analysis.data.copy()
            self.analysis.data = folded_data
            
            binned_data = self.analysis.bin_data(column, n_bins=20, bin_column='phase')
            
            # Remove NaN values
            binned_col = pd.to_numeric(binned_data[f'{column}_binned'], errors='coerce')
            valid_mask = np.isfinite(binned_col.astype(float))
            binned_data = binned_data[valid_mask]
            
            ax.errorbar(binned_data['phase'], binned_data[f'{column}_binned'],
                       yerr=binned_data[f'{column}_binned_err'],
                       fmt='ro-', markersize=5, linewidth=2, 
                       label='Binned data')
            
            # Restore original data
            self.analysis.data = original_data
        
        ax.set_xlabel('Phase')
        ax.set_ylabel(column.capitalize())

        # Build title with target name if available
        if self.target_name:
            ax.set_title(f'Phase-folded Lightcurve - {self.target_name} (P = {period:.4f} d)')
        else:
            ax.set_title(f'Phase-folded Lightcurve (P = {period:.4f} d)')

        ax.legend()
        ax.grid(True, alpha=0.3)
        ax.set_xlim(0, 1)
        
        # Invert y-axis for magnitudes
        if 'mag' in column:
            ax.invert_yaxis()
        
        plt.tight_layout()
        return fig
    
    def plot_comparison(self, figsize: Tuple[int, int] = (15, 10)) -> Figure:
        """
        Create a comprehensive comparison plot.
        
        Parameters
        ----------
        figsize : tuple, optional
            Figure size (default: (15, 10))
            
        Returns
        -------
        fig : matplotlib.figure.Figure
            Figure object
        """
        fig, axes = plt.subplots(2, 2, figsize=figsize)
        
        data = self.analysis.data
        
        # Raw lightcurve
        axes[0,0].errorbar(data['time'], data['mag'],
                          yerr=data.get('mag_err', None),
                          fmt='o', markersize=2, alpha=0.7)
        axes[0,0].set_xlabel('Time (JD)')
        axes[0,0].set_ylabel('Magnitude')

        if self.target_name:
            axes[0,0].set_title(f'Raw Lightcurve - {self.target_name}')
        else:
            axes[0,0].set_title('Raw Lightcurve')

        axes[0,0].invert_yaxis()
        axes[0,0].grid(True, alpha=0.3)
        
        # Flux vs magnitude
        if 'flux' in data.columns:
            axes[0,1].scatter(data['mag'], data['flux'], alpha=0.6, s=10)
            axes[0,1].set_xlabel('Magnitude')
            axes[0,1].set_ylabel('Flux')
            axes[0,1].set_title('Flux vs Magnitude')
            axes[0,1].grid(True, alpha=0.3)
        
        # Error distribution
        if 'mag_err' in data.columns:
            axes[1,0].hist(data['mag_err'].dropna(), bins=30, alpha=0.7)
            axes[1,0].set_xlabel('Magnitude Error')
            axes[1,0].set_ylabel('Count')
            axes[1,0].set_title('Error Distribution')
            axes[1,0].grid(True, alpha=0.3)
        
        # Background variation
        if 'background' in data.columns:
            axes[1,1].plot(data['time'], data['background'], 'o-', markersize=2)
            axes[1,1].set_xlabel('Time (JD)')
            axes[1,1].set_ylabel('Background Level')
            axes[1,1].set_title('Background Variation')
            axes[1,1].grid(True, alpha=0.3)
        
        plt.tight_layout()
        return fig