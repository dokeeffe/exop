"""
Command line interface for EXOP photometry package.
"""

import os
import sys
from pathlib import Path
from typing import List, Optional, Tuple
import glob

import click
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord
import astropy.units as u

from .fits_io import FITSLoader
from .photometry import PhotometryPipeline
from .analysis import TimeseriesAnalysis, PhotometryPlotter


@click.group()
@click.version_option(version='0.1.0')
def main():
    """EXOP: Exoplanet Observation Photometry toolkit."""
    pass


def parse_coordinates(coord_str: str) -> SkyCoord:
    """Parse coordinate string into SkyCoord object.
    
    Supports formats:
    - 'RA,DEC' (decimal degrees): '123.456,45.789'
    - 'RA:DEC' (sexagesimal): '12:34:56.7,+45:12:34.5'
    - 'RA DEC' (space separated): '123.456 45.789'
    """
    # Handle different separators
    if ',' in coord_str:
        parts = coord_str.split(',')
    elif ' ' in coord_str.strip():
        parts = coord_str.strip().split()
    else:
        raise ValueError(f"Invalid coordinate format: {coord_str}")
    
    if len(parts) != 2:
        raise ValueError(f"Expected 2 coordinates, got {len(parts)}: {coord_str}")
    
    ra_str, dec_str = parts[0].strip(), parts[1].strip()
    
    # Check if coordinates are in sexagesimal format (contain colons)
    if ':' in ra_str or ':' in dec_str:
        # Sexagesimal format
        return SkyCoord(ra_str, dec_str, unit=(u.hourangle, u.deg), frame='icrs')
    else:
        # Decimal degrees
        try:
            ra = float(ra_str)
            dec = float(dec_str)
            return SkyCoord(ra, dec, unit=u.deg, frame='icrs')
        except ValueError:
            raise ValueError(f"Invalid decimal coordinates: {coord_str}")


@main.command()
@click.argument('files', nargs=-1, required=True)
@click.option('--target-x', type=float, help='Target X coordinate (pixels)')
@click.option('--target-y', type=float, help='Target Y coordinate (pixels)')
@click.option('--target-ra-dec', help='Target RA,DEC coordinates (degrees or sexagesimal)')
@click.option('--aperture-radius', default=None, type=float, help='Aperture radius in pixels (auto if not specified)')
@click.option('--annulus-inner', default=None, type=float, help='Inner background annulus radius (auto if not specified)')
@click.option('--annulus-outer', default=None, type=float, help='Outer background annulus radius (auto if not specified)')
@click.option('--optimize-aperture/--no-optimize-aperture', default=True, help='Automatically optimize aperture size')
@click.option('--optimize-per-image/--no-optimize-per-image', default=False, help='Optimize aperture for each image based on seeing')
@click.option('--target-type', default='point_source', type=click.Choice(['point_source', 'extended']), help='Target type for aperture optimization')
@click.option('--search-radius', default=10.0, help='Search radius for target star (pixels)')
@click.option('--bg-box-size', default=50, type=int, help='Background estimation box size in pixels (default: 50). Smaller for fine gradients, larger for smooth skies')
@click.option('--bg-filter-size', default=3, type=int, help='Background median filter size (default: 3). Larger values smooth gradients more')
@click.option('--output', '-o', help='Output CSV file')
@click.option('--plot/--no-plot', default=True, help='Generate plots')
@click.option('--show-plots/--save-plots', default=False, help='Show plots or save to files')
def photometry(files, target_x, target_y, target_ra_dec, aperture_radius, annulus_inner,
               annulus_outer, optimize_aperture, optimize_per_image, target_type, search_radius, bg_box_size, bg_filter_size, output, plot, show_plots):
    """Perform aperture photometry on a target star.
    
    Target coordinates can be specified as:
    - Pixel coordinates: --target-x 512 --target-y 384
    - RA/DEC (degrees): --target-ra-dec "123.456,45.789"
    - RA/DEC (sexagesimal): --target-ra-dec "12:34:56.7,+45:12:34.5"
    
    The --search-radius option finds the actual target star within a radius
    of the specified coordinates, useful when WCS is slightly inaccurate.
    """
    
    # Expand glob patterns
    file_list = []
    for pattern in files:
        expanded = glob.glob(pattern)
        if expanded:
            file_list.extend(expanded)
        else:
            file_list.append(pattern)
    
    if not file_list:
        click.echo("Error: No files found", err=True)
        sys.exit(1)
    
    click.echo(f"Processing {len(file_list)} FITS files...")
    
    try:
        # Load FITS files
        fits_loader = FITSLoader(file_list)

        # Initialize photometry pipeline
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        # Estimate background with custom parameters
        click.echo(f"Estimating background (box_size={bg_box_size}, filter_size={bg_filter_size})...")
        pipeline.estimate_background(box_size=bg_box_size, filter_size=bg_filter_size)

        # Parse target coordinates
        target_coords = None
        use_wcs = False
        
        if target_ra_dec:
            # Parse RA/DEC coordinates
            try:
                target_coords = parse_coordinates(target_ra_dec)
                use_wcs = True
                click.echo(f"Target coordinates: RA={target_coords.ra.deg:.6f}°, DEC={target_coords.dec.deg:.6f}°")
            except Exception as e:
                click.echo(f"Error parsing RA/DEC coordinates: {e}", err=True)
                sys.exit(1)
        elif target_x is not None and target_y is not None:
            # Use pixel coordinates
            target_coords = (target_x, target_y)
            click.echo(f"Target coordinates: X={target_x:.2f}, Y={target_y:.2f} (pixels)")
        else:
            # Auto-detect brightest source
            click.echo("Target coordinates not provided. Detecting sources...")
            catalog = pipeline.detect_sources()
            
            if len(catalog) == 0:
                click.echo("Error: No sources detected", err=True)
                sys.exit(1)
            
            # Use brightest source as target
            brightest_idx = np.argmax(catalog.segment_flux)
            target_x = catalog[brightest_idx].xcentroid
            target_y = catalog[brightest_idx].ycentroid
            target_coords = (target_x, target_y)
            
            click.echo(f"Using brightest source at ({target_x:.2f}, {target_y:.2f})")
        
        # Optimize aperture sizes if requested
        if optimize_aperture and (aperture_radius is None or annulus_inner is None or annulus_outer is None):
            click.echo("Optimizing aperture sizes based on seeing...")
            opt_aperture, opt_inner, opt_outer = pipeline.optimize_aperture_radius(
                target_coords=target_coords,
                target_type=target_type,
                use_wcs=use_wcs
            )
            
            # Use optimized values if not manually specified
            if aperture_radius is None:
                aperture_radius = opt_aperture
            if annulus_inner is None:
                annulus_inner = opt_inner
            if annulus_outer is None:
                annulus_outer = opt_outer
        else:
            # Use defaults if not optimizing and not specified
            if aperture_radius is None:
                aperture_radius = 5.0
            if annulus_inner is None:
                annulus_inner = 8.0
            if annulus_outer is None:
                annulus_outer = 12.0
        
        # Perform photometry
        click.echo("Performing aperture photometry...")
        # Only use search radius if we have RA/DEC coordinates or manual coordinates
        search_rad = search_radius if (target_ra_dec or (target_x and target_y)) else None
        
        results = pipeline.aperture_photometry_timeseries(
            target_coords,
            aperture_radius=aperture_radius,
            annulus_inner=annulus_inner,
            annulus_outer=annulus_outer,
            use_wcs=use_wcs,
            search_radius=search_rad,
            optimize_per_image=optimize_per_image,
            target_type=target_type
        )
        
        # Display basic statistics
        analysis = TimeseriesAnalysis(results)
        stats = analysis.calculate_statistics('mag')
        
        click.echo("\nPhotometry Results:")
        click.echo(f"  Number of observations: {stats['n_points']}")
        click.echo(f"  Mean magnitude: {stats['mean']:.4f}")
        click.echo(f"  RMS variation: {stats['std']:.4f} mag")
        click.echo(f"  Magnitude range: {stats['range']:.4f} mag")
        
        # Save results if requested
        if output:
            results.to_csv(output, index=False)
            click.echo(f"Results saved to {output}")
        
        # Generate plots if requested
        if plot:
            plotter = PhotometryPlotter(analysis, target_name=pipeline.target_name)

            if show_plots:
                # Show plots interactively
                fig1 = plotter.plot_lightcurve()
                fig2 = plotter.plot_comparison()
                plt.show()
            else:
                # Save plots to files
                base_name = output.replace('.csv', '') if output else 'photometry'
                
                fig1 = plotter.plot_lightcurve()
                fig1.savefig(f'{base_name}_lightcurve.png', dpi=150, bbox_inches='tight')
                click.echo(f"Lightcurve plot saved to {base_name}_lightcurve.png")
                
                fig2 = plotter.plot_comparison()
                fig2.savefig(f'{base_name}_comparison.png', dpi=150, bbox_inches='tight')
                click.echo(f"Comparison plot saved to {base_name}_comparison.png")
                
                plt.close('all')
        
    except Exception as e:
        click.echo(f"Error: {e}", err=True)
        sys.exit(1)


@main.command()
@click.argument('files', nargs=-1, required=True)
@click.option('--target-x', type=float, help='Target X coordinate (pixels)')
@click.option('--target-y', type=float, help='Target Y coordinate (pixels)')
@click.option('--target-ra-dec', help='Target RA,DEC coordinates (degrees or sexagesimal)')
@click.option('--ref-coords', multiple=True, help='Reference star coordinates (x,y or RA,DEC)')
@click.option('--ref-coords-radec', multiple=True, help='Reference star RA,DEC coordinates')
@click.option('--auto/--manual', default=False, help='Automatically select comparison stars')
@click.option('--n-comparison-stars', default=10, help='Number of comparison stars for auto mode (ignored if --optimize-n-stars)')
@click.option('--optimize-n-stars/--no-optimize-n-stars', default=False, help='Automatically optimize number of comparison stars')
@click.option('--max-comparison-pool', default=30, help='Maximum comparison star pool size for optimization')
@click.option('--aperture-radius', default=None, type=float, help='Aperture radius in pixels (auto if not specified)')
@click.option('--optimize-aperture/--no-optimize-aperture', default=True, help='Automatically optimize aperture size')
@click.option('--optimize-per-image/--no-optimize-per-image', default=False, help='Optimize aperture for each image based on seeing')
@click.option('--target-type', default='point_source', type=click.Choice(['point_source', 'extended']), help='Target type for aperture optimization')
@click.option('--search-radius', default=10.0, help='Search radius for target star (pixels)')
@click.option('--sigma-clip', default=None, type=float, help='Sigma threshold for outlier rejection (e.g., 3.0 or 5.0)')
@click.option('--use-weights/--no-use-weights', default=True, help='Use inverse variance weighting for comparison stars')
@click.option('--detrend-airmass/--no-detrend-airmass', default=False, help='Remove airmass correlation')
@click.option('--detrend-seeing/--no-detrend-seeing', default=False, help='Remove seeing/FWHM correlation')
@click.option('--bin-size', default=None, type=int, help='Bin size for visualization (e.g., 5 or 10)')
@click.option('--bg-box-size', default=50, type=int, help='Background estimation box size in pixels (default: 50). Smaller for fine gradients, larger for smooth skies')
@click.option('--bg-filter-size', default=3, type=int, help='Background median filter size (default: 3). Larger values smooth gradients more')
@click.option('--output', '-o', help='Output CSV file')
@click.option('--plot/--no-plot', default=True, help='Generate plots')
@click.option('--n-jobs', default=-1, help='Number of parallel jobs (-1 for all cores)')
def differential(files, target_x, target_y, target_ra_dec, ref_coords, ref_coords_radec, auto, n_comparison_stars, optimize_n_stars, max_comparison_pool, aperture_radius, optimize_aperture, optimize_per_image, target_type, search_radius, sigma_clip, use_weights, detrend_airmass, detrend_seeing, bin_size, bg_box_size, bg_filter_size, output, plot, n_jobs):
    """Perform differential photometry using reference stars.

    Target and reference coordinates can be specified as:
    - Pixel coordinates: --target-x 512 --target-y 384 --ref-coords "400,300"
    - RA/DEC coordinates: --target-ra-dec "12:34:56,+45:12:34" --ref-coords-radec "12:35:00,+45:10:00"
    - Automatic mode: --auto (automatically selects optimal comparison stars)
    - Optimize number: --optimize-n-stars (finds optimal number of comparison stars)

    Noise reduction features (Phase 1):
    - Weighted ensemble: --use-weights (default: enabled) gives more weight to stable comparison stars
    - Airmass detrending: --detrend-airmass removes atmospheric extinction trends
    - Seeing detrending: --detrend-seeing removes focus/seeing variations (requires --optimize-per-image)
    - Binning: --bin-size N bins N consecutive points for cleaner visualization

    The --search-radius option finds the actual target star within a radius
    of the specified coordinates, useful when WCS is slightly inaccurate.

    The --optimize-n-stars option will automatically determine the optimal number
    of comparison stars by minimizing the RMS of the differential photometry.
    """
    
    # Parse target coordinates
    target_coords = None
    use_wcs = False
    
    if target_ra_dec:
        try:
            target_coords = parse_coordinates(target_ra_dec)
            use_wcs = True
            click.echo(f"Target: RA={target_coords.ra.deg:.6f}°, DEC={target_coords.dec.deg:.6f}°")
        except Exception as e:
            click.echo(f"Error parsing target RA/DEC: {e}", err=True)
            sys.exit(1)
    elif target_x is not None and target_y is not None:
        target_coords = (target_x, target_y)
        click.echo(f"Target: X={target_x:.2f}, Y={target_y:.2f} (pixels)")
    else:
        click.echo("Error: Target coordinates required (either --target-x/--target-y or --target-ra-dec)", err=True)
        sys.exit(1)
    
    # Parse reference coordinates
    reference_coords = []
    
    # Pixel coordinates
    for coord_str in ref_coords:
        try:
            x, y = map(float, coord_str.split(','))
            reference_coords.append((x, y))
        except ValueError:
            click.echo(f"Error: Invalid pixel coordinate format '{coord_str}'. Use 'x,y' format.", err=True)
            sys.exit(1)
    
    # RA/DEC coordinates
    for coord_str in ref_coords_radec:
        try:
            sky_coord = parse_coordinates(coord_str)
            reference_coords.append(sky_coord)
            if not use_wcs:  # If target is in pixels but refs are RA/DEC, we need WCS
                use_wcs = True
        except Exception as e:
            click.echo(f"Error parsing reference RA/DEC '{coord_str}': {e}", err=True)
            sys.exit(1)
    
    # Check if using automatic or manual mode
    if auto:
        if reference_coords:
            click.echo("Warning: Ignoring manual reference coordinates in automatic mode")
        click.echo(f"Using automatic comparison star selection ({n_comparison_stars} stars)")
    else:
        if not reference_coords:
            click.echo("Error: At least one reference star coordinate required in manual mode", err=True)
            click.echo("Use --auto for automatic comparison star selection", err=True)
            sys.exit(1)
        click.echo(f"Reference stars: {len(reference_coords)} stars")
    
    # Expand glob patterns
    file_list = []
    for pattern in files:
        file_list.extend(glob.glob(pattern))
    
    click.echo(f"Processing {len(file_list)} FITS files...")

    try:
        # Load FITS files and perform differential photometry
        fits_loader = FITSLoader(file_list)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        # Estimate background with custom parameters
        click.echo(f"Estimating background (box_size={bg_box_size}, filter_size={bg_filter_size})...")
        pipeline.estimate_background(box_size=bg_box_size, filter_size=bg_filter_size)

        # Optimize aperture size if requested
        if optimize_aperture and aperture_radius is None:
            click.echo("Optimizing aperture sizes based on seeing...")
            opt_aperture, _, _ = pipeline.optimize_aperture_radius(
                target_coords=target_coords,
                target_type=target_type,
                use_wcs=use_wcs
            )
            aperture_radius = opt_aperture
        elif aperture_radius is None:
            aperture_radius = 5.0  # Default fallback
        
        if auto:
            # Use automatic comparison star selection
            results = pipeline.automatic_differential_photometry(
                target_coords=target_coords,
                n_comparison_stars=n_comparison_stars,
                aperture_radius=aperture_radius,
                use_wcs=use_wcs,
                n_jobs=n_jobs,
                search_radius=search_radius,
                optimize_n_stars=optimize_n_stars,
                max_comparison_pool=max_comparison_pool,
                optimize_per_image=optimize_per_image,
                target_type=target_type,
                sigma_clip=sigma_clip,
                use_weights=use_weights,
                detrend_airmass=detrend_airmass,
                detrend_seeing=detrend_seeing
            )
        else:
            # Use manual reference coordinates
            results = pipeline.differential_photometry(
                target_coords,
                reference_coords,
                aperture_radius=aperture_radius,
                optimize_per_image=optimize_per_image,
                target_type=target_type,
                n_jobs=n_jobs,
                sigma_clip=sigma_clip,
                use_weights=use_weights,
                detrend_airmass=detrend_airmass,
                detrend_seeing=detrend_seeing
            )
        
        # Display statistics
        analysis = TimeseriesAnalysis(results)
        diff_stats = analysis.calculate_statistics('diff_mag')
        
        click.echo("\nDifferential Photometry Results:")
        click.echo(f"  Number of observations: {diff_stats['n_points']}")
        click.echo(f"  Mean differential magnitude: {diff_stats['mean']:.4f}")
        click.echo(f"  RMS variation: {diff_stats['std']:.4f} mag")
        
        # Save results
        if output:
            results.to_csv(output, index=False)
            click.echo(f"Results saved to {output}")
        
        # Plot results
        if plot:
            # Check if outliers are flagged
            has_outliers = 'outlier' in results.columns

            if has_outliers:
                good_data = results[~results['outlier']]
                outlier_data = results[results['outlier']]
            else:
                good_data = results
                outlier_data = pd.DataFrame()

            # Apply binning if requested (for visualization only)
            if bin_size is not None and bin_size > 1:
                analysis = TimeseriesAnalysis(results)
                binned_data = analysis.bin_timeseries(bin_size=bin_size)
            else:
                binned_data = None

            fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 8))

            # Raw magnitude
            ax1.errorbar(good_data['time'], good_data['mag'],
                        yerr=good_data['mag_err'], fmt='o', markersize=3, alpha=0.5, label='Unbinned')
            if binned_data is not None and 'mag' in binned_data.columns:
                ax1.errorbar(binned_data['time'], binned_data['mag'],
                            yerr=binned_data.get('mag_err', None), fmt='s', markersize=5,
                            color='blue', label=f'Binned ({bin_size})')
            if has_outliers and len(outlier_data) > 0:
                ax1.scatter(outlier_data['time'], outlier_data['mag'],
                           color='red', s=50, marker='x', linewidths=2,
                           label=f'Outliers ({len(outlier_data)})')
            ax1.set_ylabel('Raw Magnitude')

            # Include target name in title if available
            if pipeline.target_name:
                ax1.set_title(f'Target Star Photometry - {pipeline.target_name}')
            else:
                ax1.set_title('Target Star Photometry')

            ax1.legend()
            ax1.invert_yaxis()
            ax1.grid(True, alpha=0.3)

            # Differential magnitude
            ax2.errorbar(good_data['time'], good_data['diff_mag'],
                        yerr=good_data['diff_mag_err'], fmt='o', markersize=3, alpha=0.5, label='Unbinned')
            if binned_data is not None and 'diff_mag' in binned_data.columns:
                ax2.errorbar(binned_data['time'], binned_data['diff_mag'],
                            yerr=binned_data.get('diff_mag_err', None), fmt='s', markersize=5,
                            color='blue', label=f'Binned ({bin_size})')
            if has_outliers and len(outlier_data) > 0:
                ax2.scatter(outlier_data['time'], outlier_data['diff_mag'],
                           color='red', s=50, marker='x', linewidths=2,
                           label=f'Outliers ({len(outlier_data)})')

            ax2.set_xlabel('Time (JD)')
            ax2.set_ylabel('Differential Magnitude')

            # Include target name in title if available
            if pipeline.target_name:
                ax2.set_title(f'Differential Photometry - {pipeline.target_name}')
            else:
                ax2.set_title('Differential Photometry')

            ax2.legend()
            ax2.grid(True, alpha=0.3)

            # Set Y-axis limits based on good data only (if outliers present)
            # Must be done AFTER invert_yaxis() to work correctly
            if has_outliers and len(outlier_data) > 0:
                diff_mag_good = good_data['diff_mag']
                diff_mag_finite = diff_mag_good[np.isfinite(diff_mag_good)]
                if len(diff_mag_finite) > 0:
                    y_min, y_max = np.min(diff_mag_finite), np.max(diff_mag_finite)
                    y_range = y_max - y_min
                    margin = 0.1 * y_range if y_range > 0 else 0.1
                    # For magnitudes: higher value (dimmer) at top, lower value (brighter) at bottom
                    ax2.set_ylim(y_max + margin, y_min - margin)
            else:
                # No outliers, just invert normally
                ax2.invert_yaxis()

            plt.tight_layout()

            if output:
                base_name = output.replace('.csv', '')
                plt.savefig(f'{base_name}_differential.png', dpi=150, bbox_inches='tight')
                click.echo(f"Plot saved to {base_name}_differential.png")
            else:
                plt.show()
        
    except Exception as e:
        click.echo(f"Error: {e}", err=True)
        sys.exit(1)


@main.command()
@click.argument('data_file')
@click.option('--period', type=float, help='Period for folding (days)')
@click.option('--min-period', default=0.1, help='Minimum period for search (days)')
@click.option('--max-period', default=10.0, help='Maximum period for search (days)')
@click.option('--column', default='mag', help='Column to analyze')
@click.option('--output-prefix', '-o', help='Output file prefix')
@click.option('--target-name', help='Target star name for plot titles')
def analyze(data_file, period, min_period, max_period, column, output_prefix, target_name):
    """Analyze photometry data for periodicity."""

    try:
        # Load data
        data = pd.read_csv(data_file)
        analysis = TimeseriesAnalysis(data)
        plotter = PhotometryPlotter(analysis, target_name=target_name)
        
        # Period search if no period provided
        if period is None:
            click.echo("Searching for periodic signals...")
            periods, power = analysis.period_search(column, min_period, max_period)
            
            # Find best period
            max_idx = np.argmax(power)
            best_period = periods[max_idx]
            best_power = power[max_idx]
            
            click.echo(f"Best period found: {best_period:.6f} days (power: {best_power:.4f})")
            period = best_period
            
            # Plot periodogram
            fig = plotter.plot_periodogram(column, min_period, max_period)
            if output_prefix:
                fig.savefig(f'{output_prefix}_periodogram.png', dpi=150, bbox_inches='tight')
                click.echo(f"Periodogram saved to {output_prefix}_periodogram.png")
            else:
                plt.show()
        
        # Fold lightcurve
        click.echo(f"Folding lightcurve with period {period:.6f} days...")
        folded_data = analysis.fold_lightcurve(period, column)
        
        # Calculate folded statistics
        folded_analysis = TimeseriesAnalysis(folded_data)
        folded_stats = folded_analysis.calculate_statistics(column)
        
        click.echo(f"Folded lightcurve amplitude: {folded_stats['range']:.4f} mag")
        
        # Plot folded lightcurve
        fig = plotter.plot_folded_lightcurve(period, column)
        if output_prefix:
            fig.savefig(f'{output_prefix}_folded.png', dpi=150, bbox_inches='tight')
            click.echo(f"Folded lightcurve saved to {output_prefix}_folded.png")
            
            # Save folded data
            folded_data.to_csv(f'{output_prefix}_folded.csv', index=False)
            click.echo(f"Folded data saved to {output_prefix}_folded.csv")
        else:
            plt.show()
        
    except Exception as e:
        click.echo(f"Error: {e}", err=True)
        sys.exit(1)


@main.command()
@click.argument('files', nargs=-1, required=True)
@click.option('--threshold', default=0.01, help='Variability threshold (RMS in mag)')
@click.option('--output', '-o', help='Output CSV file')
def find_variables(files, threshold, output):
    """Find variable sources in the field."""
    
    # Expand glob patterns
    file_list = []
    for pattern in files:
        file_list.extend(glob.glob(pattern))
    
    click.echo(f"Searching for variable sources in {len(file_list)} files...")
    click.echo(f"Variability threshold: {threshold} mag RMS")
    
    try:
        fits_loader = FITSLoader(file_list)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()
        
        variables = pipeline.find_variable_sources(threshold=threshold)
        
        click.echo(f"\nFound {len(variables)} variable source candidates:")
        for _, var in variables.iterrows():
            click.echo(f"  Source {var['source_id']:3d}: "
                      f"({var['x']:6.1f}, {var['y']:6.1f}) "
                      f"mag={var['mean_mag']:6.3f} "
                      f"RMS={var['rms_mag']:6.4f}")
        
        if output and len(variables) > 0:
            variables.to_csv(output, index=False)
            click.echo(f"Variable sources saved to {output}")
        
    except Exception as e:
        click.echo(f"Error: {e}", err=True)
        sys.exit(1)


@main.command()
@click.argument('files', nargs=-1, required=True)
def info(files):
    """Display information about FITS files."""
    
    # Expand glob patterns
    file_list = []
    for pattern in files:
        file_list.extend(glob.glob(pattern))
    
    try:
        fits_loader = FITSLoader(file_list)
        stats = fits_loader.get_image_stats()
        times = fits_loader.get_observation_times()
        target_name = fits_loader.get_target_name()

        click.echo(f"FITS File Information:")
        click.echo(f"  Number of files: {stats['n_files']}")

        # Target name
        if target_name:
            click.echo(f"  Target: {target_name}")

        # Image dimensions
        shapes = stats['shapes']
        if len(set(shapes)) == 1:
            click.echo(f"  Image dimensions: {shapes[0]}")
        else:
            click.echo(f"  Image dimensions: {set(shapes)} (mixed)")

        # Time span
        valid_times = [t for t in times if t is not None]
        if valid_times:
            time_span = max(valid_times).jd - min(valid_times).jd
            click.echo(f"  Time span: {time_span:.4f} days")
            click.echo(f"  First observation: {min(valid_times).iso}")
            click.echo(f"  Last observation: {max(valid_times).iso}")
        else:
            click.echo("  No timing information found")

        # Basic image statistics
        click.echo(f"  Mean pixel values: {np.mean(stats['mean_values']):.2f}")
        click.echo(f"  Mean background noise: {np.mean(stats['std_values']):.2f}")
        
    except Exception as e:
        click.echo(f"Error: {e}", err=True)
        sys.exit(1)


@main.command()
@click.argument('files', nargs=-1, required=True)
@click.option('--clean/--no-clean', default=False, help='Clean bad pixels using interpolation')
@click.option('--clean-method', default='median', type=click.Choice(['median', 'mean', 'nearest']), help='Bad pixel cleaning method')
@click.option('--output', '-o', help='Output cleaned FITS files (only with --clean)')
def quality(files, clean, clean_method, output):
    """Check data quality and optionally clean bad pixels.

    Reports on NaN/infinite values (bad pixels, cosmic rays, etc.) in FITS files.
    Optionally interpolates bad pixels using surrounding values.
    """

    # Expand glob patterns
    file_list = []
    for pattern in files:
        file_list.extend(glob.glob(pattern))

    if not file_list:
        click.echo("Error: No files found", err=True)
        sys.exit(1)

    try:
        fits_loader = FITSLoader(file_list)
        pipeline = PhotometryPipeline(fits_loader)
        pipeline.load_data()

        # Check data quality
        click.echo("Checking data quality...")
        quality_report = pipeline.check_data_quality()

        click.echo("\nData Quality Report:")
        click.echo(f"  Total bad pixels: {quality_report['n_bad_pixels']:,}")
        click.echo(f"  Percentage of data: {quality_report['pct_bad_pixels']:.3f}%")
        click.echo(f"  Images with issues: {quality_report['images_with_issues']}/{quality_report['total_images']}")
        click.echo(f"  Max bad pixels per image: {quality_report['max_bad_pixels_per_image']:,}")

        # Interpretation
        pct = quality_report['pct_bad_pixels']
        if pct < 0.1:
            click.echo("  Status: Excellent data quality")
        elif pct < 1.0:
            click.echo("  Status: Good data quality (minor issues)")
        elif pct < 5.0:
            click.echo("  Status: Acceptable data quality (moderate issues)")
        else:
            click.echo("  Status: Poor data quality (significant issues)")

        # Clean bad pixels if requested
        if clean and quality_report['n_bad_pixels'] > 0:
            click.echo(f"\nCleaning bad pixels using {clean_method} method...")
            n_cleaned = pipeline.clean_bad_pixels(method=clean_method)
            click.echo(f"Cleaned {n_cleaned:,} pixels")

            # Verify cleaning
            quality_report_after = pipeline.check_data_quality()
            click.echo(f"Bad pixels after cleaning: {quality_report_after['n_bad_pixels']:,}")

            # Save cleaned data if output specified
            if output:
                click.echo(f"Saving cleaned images to {output}...")
                # Note: This is a placeholder - proper FITS writing would require more work
                click.echo("Note: Saving cleaned FITS files requires additional implementation")

        elif clean and quality_report['n_bad_pixels'] == 0:
            click.echo("\nNo bad pixels to clean!")

    except Exception as e:
        click.echo(f"Error: {e}", err=True)
        sys.exit(1)


if __name__ == '__main__':
    main()