"""
Aperture photometry functionality for timeseries analysis.
"""

from typing import List, Tuple, Optional, Union, Dict
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from astropy.time import Time
import astropy.units as u
from concurrent.futures import ProcessPoolExecutor, as_completed
from joblib import Parallel, delayed
import warnings

from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry
from photutils.background import Background2D, MedianBackground
from photutils.segmentation import detect_sources, deblend_sources, SourceCatalog, SegmentationImage
from photutils.utils import calc_total_error

from .fits_io import FITSLoader


class PhotometryPipeline:
    """Complete photometry pipeline for timeseries analysis."""
    
    def __init__(self, fits_loader: FITSLoader):
        """
        Initialize photometry pipeline.

        Parameters
        ----------
        fits_loader : FITSLoader
            Initialized FITS loader object
        """
        self.fits_loader = fits_loader
        self.images = None
        self.headers = None
        self.times = None
        self.background_maps = []
        self._fwhm_cache = None  # Cache for per-image FWHM estimates
        self.target_name = None  # Target star name from FITS header
        
    def load_data(self) -> None:
        """Load all images and extract timing information."""
        self.images, self.headers = self.fits_loader.load_all_images()
        self.times = self.fits_loader.get_observation_times()
        self.target_name = self.fits_loader.get_target_name()

    def check_data_quality(self) -> Dict[str, Union[int, float]]:
        """
        Check data quality and report on bad pixels, cosmic rays, etc.

        Returns
        -------
        quality_report : dict
            Dictionary with quality metrics:
            - n_bad_pixels: Total number of NaN/inf pixels
            - pct_bad_pixels: Percentage of pixels that are bad
            - images_with_issues: Number of images with bad pixels
            - max_bad_pixels_per_image: Maximum bad pixels in any image
        """
        if self.images is None:
            self.load_data()

        total_bad = 0
        images_affected = 0
        max_bad_in_image = 0

        for image in self.images:
            non_finite_mask = ~np.isfinite(image)
            n_bad = np.sum(non_finite_mask)

            if n_bad > 0:
                images_affected += 1
                total_bad += n_bad
                max_bad_in_image = max(max_bad_in_image, n_bad)

        total_pixels = len(self.images) * self.images[0].size if self.images else 0
        pct_bad = 100.0 * total_bad / total_pixels if total_pixels > 0 else 0

        return {
            'n_bad_pixels': int(total_bad),
            'pct_bad_pixels': float(pct_bad),
            'images_with_issues': int(images_affected),
            'total_images': len(self.images),
            'max_bad_pixels_per_image': int(max_bad_in_image),
        }

    def clean_bad_pixels(self, method: str = 'median', window_size: int = 5) -> int:
        """
        Clean bad pixels (NaN/inf values) in images using interpolation.

        Parameters
        ----------
        method : str, optional
            Cleaning method: 'median' (default), 'mean', or 'nearest'
        window_size : int, optional
            Window size for local interpolation (default: 5)

        Returns
        -------
        n_cleaned : int
            Number of pixels that were cleaned
        """
        if self.images is None:
            self.load_data()

        from scipy.ndimage import median_filter, uniform_filter

        n_cleaned = 0

        for i, image in enumerate(self.images):
            non_finite_mask = ~np.isfinite(image)
            n_bad = np.sum(non_finite_mask)

            if n_bad == 0:
                continue  # No bad pixels in this image

            # Create a copy for cleaning
            cleaned = image.copy()

            if method == 'median':
                # Use median of surrounding pixels
                filtered = median_filter(np.nan_to_num(cleaned, nan=0.0), size=window_size)
                cleaned[non_finite_mask] = filtered[non_finite_mask]

            elif method == 'mean':
                # Use mean of surrounding pixels
                filtered = uniform_filter(np.nan_to_num(cleaned, nan=0.0), size=window_size, mode='nearest')
                cleaned[non_finite_mask] = filtered[non_finite_mask]

            elif method == 'nearest':
                # Use nearest valid neighbor
                from scipy.ndimage import distance_transform_edt
                valid_mask = np.isfinite(image)
                if np.any(valid_mask):
                    # Get indices of nearest valid pixel
                    dist, indices = distance_transform_edt(~valid_mask, return_distances=True, return_indices=True)
                    cleaned = image[tuple(indices)]

            self.images[i] = cleaned
            n_cleaned += n_bad

        return n_cleaned

    def estimate_background(self, box_size: int = 50,
                          filter_size: int = 3) -> None:
        """
        Estimate background for all images.

        Parameters
        ----------
        box_size : int, optional
            Size of background estimation boxes (default: 50)
        filter_size : int, optional
            Size of median filter (default: 3)
        """
        if self.images is None:
            self.load_data()

        self.background_maps = []
        nan_count = 0
        images_with_nans = 0

        # Suppress the photutils warning about non-finite values
        # These are expected in real astronomical data (bad pixels, cosmic rays, etc.)
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore', message='Input data contains non-finite')

            for i, image in enumerate(self.images):
                # Check for NaN/inf values
                non_finite_mask = ~np.isfinite(image)
                n_non_finite = np.sum(non_finite_mask)

                if n_non_finite > 0:
                    nan_count += n_non_finite
                    images_with_nans += 1

                bkg_estimator = MedianBackground()
                bkg = Background2D(image, box_size, filter_size=filter_size,
                                 bkg_estimator=bkg_estimator)
                self.background_maps.append(bkg)

        # Report if significant non-finite values were found
        if nan_count > 0:
            pct = 100.0 * nan_count / (len(self.images) * image.size)
            print(f"Background estimation: Found {nan_count} non-finite values in {images_with_nans}/{len(self.images)} images ({pct:.2f}% of pixels)")
            if pct > 5.0:
                print("  Note: High percentage of bad pixels. Consider checking data quality or using different calibration.")
    
    def detect_sources(self, image_idx: int = 0, threshold: float = 3.0,
                      npixels: int = 5):
        """
        Detect sources in a reference image.
        
        Parameters
        ----------
        image_idx : int, optional
            Index of image to use for source detection (default: 0)
        threshold : float, optional
            Detection threshold in sigma (default: 3.0)
        npixels : int, optional
            Minimum number of pixels for a source (default: 5)
            
        Returns
        -------
        catalog : photutils.segmentation.SourceCatalog or list
            Source catalog, or empty list if no sources found
        """
        if self.images is None:
            self.load_data()

        if not self.background_maps:
            self.estimate_background()

        image = self.images[image_idx]
        background = self.background_maps[image_idx]

        # Source detection
        threshold_map = background.background + threshold * background.background_rms
        segm = detect_sources(image, threshold_map, npixels=npixels)

        if segm is None or len(segm.labels) == 0:
            # No sources found, return empty list
            return []

        # Deblend sources (suppress harmless numpy warnings during deblending)
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore', message='invalid value encountered in multiply')
            segm_deblend = deblend_sources(image, segm, npixels=npixels,
                                         nlevels=32, contrast=0.001)

        # Create source catalog
        catalog = SourceCatalog(image - background.background, segm_deblend)

        return catalog
    
    def aperture_photometry_timeseries(self,
                                     target_coords: Union[Tuple[float, float], SkyCoord],
                                     aperture_radius: Optional[float] = 5.0,
                                     annulus_inner: Optional[float] = 8.0,
                                     annulus_outer: Optional[float] = 12.0,
                                     use_wcs: bool = True,
                                     search_radius: Optional[float] = None,
                                     optimize_per_image: bool = False,
                                     target_type: str = 'point_source',
                                     n_jobs: int = -1) -> pd.DataFrame:
        """
        Perform aperture photometry on a target across all images.

        Parameters
        ----------
        target_coords : tuple or SkyCoord
            Target coordinates (x, y pixels) or SkyCoord object
        aperture_radius : float, optional
            Aperture radius in pixels (default: 5.0, ignored if optimize_per_image=True)
        annulus_inner : float, optional
            Inner radius of background annulus (default: 8.0, ignored if optimize_per_image=True)
        annulus_outer : float, optional
            Outer radius of background annulus (default: 12.0, ignored if optimize_per_image=True)
        use_wcs : bool, optional
            Use WCS to convert sky coordinates to pixels (default: True)
        search_radius : float, optional
            Search radius for finding actual target star position (default: None)
            If provided, will search for brightest source within this radius
        optimize_per_image : bool, optional
            Optimize aperture radii for each individual image based on seeing (default: False)
        target_type : str, optional
            Target type for aperture optimization: 'point_source' or 'extended' (default: 'point_source')
        n_jobs : int, optional
            Number of parallel jobs for FWHM estimation (-1 for all cores, default: -1)

        Returns
        -------
        results : pandas.DataFrame
            Photometry results with columns: time, flux, flux_err, mag, mag_err, aperture_radius, fwhm
        """
        if self.images is None:
            self.load_data()

        # Find actual target coordinates if search radius is provided
        actual_target_coords = target_coords
        if search_radius is not None and search_radius > 0:
            try:
                actual_target_coords = self.find_target_star(
                    nominal_coords=target_coords,
                    search_radius=search_radius,
                    use_wcs=use_wcs
                )
                # From here on, work with pixel coordinates
                use_wcs = False
            except Exception as e:
                print(f"Warning: Could not find target star automatically: {e}")
                print("Using nominal coordinates")
                actual_target_coords = target_coords

        # Estimate FWHM for all images in parallel if needed and not cached
        if optimize_per_image:
            if self._fwhm_cache is None:
                self._fwhm_cache = self.estimate_seeing_all_images(n_sources=10, n_jobs=n_jobs)
            fwhm_values = self._fwhm_cache
        else:
            fwhm_values = None

        results = []

        for i, (image, header) in enumerate(zip(self.images, self.headers)):
            # Convert coordinates if needed
            if isinstance(actual_target_coords, SkyCoord) and use_wcs:
                wcs = self.fits_loader.get_wcs(self.fits_loader.file_paths[i])
                if wcs is not None:
                    x, y = wcs.world_to_pixel(actual_target_coords)
                else:
                    raise ValueError(f"No WCS available for image {i}")
            else:
                x, y = actual_target_coords

            # Optimize apertures for this specific image if requested
            if optimize_per_image:
                # Use cached FWHM value (already computed in parallel)
                fwhm = fwhm_values[i]
                ap_rad, ann_in, ann_out = self.compute_optimal_apertures(fwhm, target_type)
            else:
                ap_rad = aperture_radius
                ann_in = annulus_inner
                ann_out = annulus_outer
                fwhm = np.nan  # Not estimated

            # Create apertures
            aperture = CircularAperture((x, y), r=ap_rad)
            annulus = CircularAnnulus((x, y), r_in=ann_in, r_out=ann_out)

            # Perform photometry
            phot_table = aperture_photometry(image, [aperture, annulus])

            # Background subtraction
            bkg_mean = phot_table['aperture_sum_1'] / annulus.area
            bkg_sum = bkg_mean * aperture.area
            flux = phot_table['aperture_sum_0'] - bkg_sum

            # Error estimation (simple Poisson + readout noise)
            # This is a simplified error model - you may want to improve this
            gain = header.get('GAIN', 1.0)  # electrons/ADU
            readnoise = header.get('RDNOISE', 5.0)  # electrons

            # Avoid sqrt of negative numbers (can happen with background over-subtraction)
            variance = np.maximum(0, flux / gain) + aperture.area * (readnoise / gain)**2
            flux_err = np.sqrt(variance)

            # Convert to magnitude
            if flux > 0:
                mag = -2.5 * np.log10(flux)
                mag_err = 2.5 / np.log(10) * flux_err / flux
            else:
                mag = np.nan
                mag_err = np.nan

            # Store results - ensure all values are scalars
            result = {
                'image_idx': i,
                'time': self.times[i].jd if self.times[i] is not None else np.nan,
                'x': float(x),
                'y': float(y),
                'flux': float(np.asarray(flux).item()),
                'flux_err': float(np.asarray(flux_err).item()),
                'mag': float(mag) if np.isscalar(mag) else float(np.asarray(mag).item()),
                'mag_err': float(mag_err) if np.isscalar(mag_err) else float(np.asarray(mag_err).item()),
                'background': float(np.asarray(bkg_mean).item()),
                'aperture_radius': float(ap_rad),
                'annulus_inner': float(ann_in),
                'annulus_outer': float(ann_out),
                'fwhm': float(fwhm) if np.isfinite(fwhm) else np.nan
            }
            results.append(result)

        if optimize_per_image:
            df_results = pd.DataFrame(results)
            print(f"\nPer-image aperture optimization summary:")
            print(f"  FWHM range: {df_results['fwhm'].min():.2f} - {df_results['fwhm'].max():.2f} pixels")
            print(f"  Aperture radius range: {df_results['aperture_radius'].min():.2f} - {df_results['aperture_radius'].max():.2f} pixels")
            return df_results

        return pd.DataFrame(results)
    
    def differential_photometry(self,
                              target_coords: Union[Tuple[float, float], SkyCoord],
                              reference_coords: List[Union[Tuple[float, float], SkyCoord]],
                              aperture_radius: Optional[float] = 5.0,
                              annulus_inner: Optional[float] = 8.0,
                              annulus_outer: Optional[float] = 12.0,
                              optimize_per_image: bool = False,
                              target_type: str = 'point_source',
                              n_jobs: int = -1,
                              sigma_clip: Optional[float] = None,
                              use_weights: bool = True,
                              detrend_airmass: bool = False,
                              detrend_seeing: bool = False) -> pd.DataFrame:
        """
        Perform differential photometry using reference stars.

        Parameters
        ----------
        target_coords : tuple or SkyCoord
            Target coordinates
        reference_coords : list
            List of reference star coordinates
        aperture_radius : float, optional
            Aperture radius in pixels (default: 5.0, ignored if optimize_per_image=True)
        annulus_inner : float, optional
            Inner radius of background annulus (default: 8.0, ignored if optimize_per_image=True)
        annulus_outer : float, optional
            Outer radius of background annulus (default: 12.0, ignored if optimize_per_image=True)
        optimize_per_image : bool, optional
            Optimize aperture radii for each individual image based on seeing (default: False)
        target_type : str, optional
            Target type for aperture optimization: 'point_source' or 'extended' (default: 'point_source')
        n_jobs : int, optional
            Number of parallel jobs for FWHM estimation (-1 for all cores, default: -1)
        sigma_clip : float, optional
            Sigma threshold for outlier rejection (e.g., 3.0 or 5.0). If None, no clipping (default: None)
        use_weights : bool, optional
            Use inverse variance weighting for ensemble reference (default: True)
        detrend_airmass : bool, optional
            Remove airmass correlation from differential magnitude (default: False)
        detrend_seeing : bool, optional
            Remove FWHM/seeing correlation from differential magnitude (default: False)

        Returns
        -------
        results : pandas.DataFrame
            Differential photometry results with 'outlier' column if sigma_clip is set
        """
        # Determine if we need WCS (if any coordinate is a SkyCoord)
        use_wcs = (isinstance(target_coords, SkyCoord) or
                  any(isinstance(coord, SkyCoord) for coord in reference_coords))

        # Get target photometry (this will compute and cache FWHM if optimize_per_image=True)
        target_phot = self.aperture_photometry_timeseries(
            target_coords, aperture_radius, annulus_inner, annulus_outer,
            use_wcs=use_wcs, optimize_per_image=optimize_per_image, target_type=target_type, n_jobs=n_jobs)

        # Get reference star photometry (will reuse cached FWHM)
        # Note: Using sequential processing here (not parallel) to avoid additional
        # serialization overhead. The main parallelization happens in find_comparison_stars
        # and optimize_n_comparison_stars, which dominate the runtime.
        ref_mags = []
        ref_mag_errs = []
        for ref_coord in reference_coords:
            ref_phot = self.aperture_photometry_timeseries(
                ref_coord, aperture_radius, annulus_inner, annulus_outer,
                use_wcs=use_wcs, optimize_per_image=optimize_per_image, target_type=target_type, n_jobs=n_jobs)
            ref_mags.append(ref_phot['mag'].values)
            ref_mag_errs.append(ref_phot['mag_err'].values)

        # Calculate ensemble reference magnitude
        ref_mags = np.array(ref_mags)
        ref_mag_errs = np.array(ref_mag_errs)

        if use_weights:
            # Inverse variance weighting: weight_i = 1 / sigma_i^2
            # Calculate RMS for each comparison star (measure of stability)
            ref_rms = np.nanstd(ref_mags, axis=1)

            # Avoid division by zero
            ref_rms = np.where(ref_rms == 0, np.nanmin(ref_rms[ref_rms > 0]) if np.any(ref_rms > 0) else 1.0, ref_rms)

            # Weights based on inverse variance (1/RMS^2)
            weights = 1.0 / (ref_rms**2)
            weights = weights / np.sum(weights)  # Normalize

            # Weighted average across comparison stars
            ensemble_ref = np.nansum(ref_mags * weights[:, np.newaxis], axis=0)

            print(f"\nWeighted ensemble statistics:")
            print(f"  Comparison star RMS range: {np.min(ref_rms):.4f} - {np.max(ref_rms):.4f} mag")
            print(f"  Weight range: {np.min(weights):.4f} - {np.max(weights):.4f}")
            print(f"  Most stable star (highest weight): {np.argmax(weights)} (weight={np.max(weights):.4f}, RMS={ref_rms[np.argmax(weights)]:.4f})")
            print(f"  Least stable star (lowest weight): {np.argmin(weights)} (weight={np.min(weights):.4f}, RMS={ref_rms[np.argmin(weights)]:.4f})")
        else:
            # Equal weighting (original behavior)
            ensemble_ref = np.nanmean(ref_mags, axis=0)
        
        # Calculate differential magnitude
        diff_mag = target_phot['mag'] - ensemble_ref

        # Add differential photometry columns
        target_phot['ref_mag'] = ensemble_ref
        target_phot['diff_mag'] = diff_mag
        target_phot['diff_mag_err'] = target_phot['mag_err']  # Simplified error

        # Apply sigma clipping if requested
        if sigma_clip is not None:
            valid_diff = diff_mag[np.isfinite(diff_mag)]
            if len(valid_diff) > 0:
                median = np.median(valid_diff)
                std = np.std(valid_diff)

                # Mark outliers
                outlier_mask = np.abs(diff_mag - median) > (sigma_clip * std)
                target_phot['outlier'] = outlier_mask

                n_outliers = np.sum(outlier_mask)
                if n_outliers > 0:
                    print(f"\nOutlier detection (sigma_clip={sigma_clip}):")
                    print(f"  Median diff_mag: {median:.4f}")
                    print(f"  Std dev: {std:.4f}")
                    print(f"  Threshold: ±{sigma_clip * std:.4f} mag")
                    print(f"  Flagged {n_outliers} outliers ({100*n_outliers/len(diff_mag):.1f}%)")

                    # Show outlier details
                    outlier_indices = np.where(outlier_mask)[0]
                    if len(outlier_indices) <= 10:  # Show all if few outliers
                        for idx in outlier_indices:
                            print(f"    Image {idx}: diff_mag={diff_mag.iloc[idx]:.4f} (deviation: {abs(diff_mag.iloc[idx] - median):.4f})")
                    else:
                        print(f"    (showing first 5)")
                        for idx in outlier_indices[:5]:
                            print(f"    Image {idx}: diff_mag={diff_mag.iloc[idx]:.4f} (deviation: {abs(diff_mag.iloc[idx] - median):.4f})")
            else:
                target_phot['outlier'] = False

        # Apply detrending if requested
        if detrend_airmass or detrend_seeing:
            diff_mag_detrended = diff_mag.copy()

            # Extract airmass if needed
            if detrend_airmass:
                airmass = self._extract_airmass()
                if airmass is not None:
                    diff_mag_detrended = self._detrend_polynomial(diff_mag_detrended, airmass,
                                                                  degree=2, param_name='airmass',
                                                                  mask_outliers=sigma_clip is not None)
                    target_phot['airmass'] = airmass
                else:
                    print("Warning: Could not extract airmass from FITS headers, skipping airmass detrending")

            # Extract seeing if needed
            if detrend_seeing:
                if self._fwhm_cache is not None:
                    fwhm = self._fwhm_cache
                    diff_mag_detrended = self._detrend_polynomial(diff_mag_detrended, fwhm,
                                                                  degree=2, param_name='FWHM',
                                                                  mask_outliers=sigma_clip is not None)
                    if 'fwhm' not in target_phot.columns:
                        target_phot['fwhm'] = fwhm
                elif 'fwhm' in target_phot.columns:
                    fwhm = target_phot['fwhm'].values
                    diff_mag_detrended = self._detrend_polynomial(diff_mag_detrended, fwhm,
                                                                  degree=2, param_name='FWHM',
                                                                  mask_outliers=sigma_clip is not None)
                else:
                    print("Warning: FWHM data not available, skipping seeing detrending")
                    print("  Hint: Use --optimize-per-image to enable FWHM estimation")

            # Update differential magnitude with detrended values
            target_phot['diff_mag'] = diff_mag_detrended

        return target_phot

    def _extract_airmass(self) -> Optional[np.ndarray]:
        """
        Extract airmass from FITS headers.

        Returns
        -------
        airmass : np.ndarray or None
            Airmass values for each image, or None if not available
        """
        airmass_values = []

        for i, hdr in enumerate(self.headers):
            # Try common airmass header keywords
            airmass = None
            for key in ['AIRMASS', 'SECZ', 'AIRMASS']:
                if key in hdr:
                    airmass = float(hdr[key])
                    break

            if airmass is None:
                # If no airmass in header, try to compute from coordinates and time
                # This requires RA, DEC, observation time, and observatory location
                # For now, return None if not in header
                return None

            airmass_values.append(airmass)

        return np.array(airmass_values)

    def _detrend_polynomial(self, mag: pd.Series, param: np.ndarray, degree: int = 2,
                           param_name: str = 'parameter', mask_outliers: bool = False) -> pd.Series:
        """
        Remove polynomial trend from magnitude data.

        Parameters
        ----------
        mag : pd.Series
            Magnitude values to detrend
        param : np.ndarray
            Parameter to fit against (e.g., airmass, FWHM)
        degree : int, optional
            Polynomial degree (default: 2)
        param_name : str, optional
            Name of parameter for logging (default: 'parameter')
        mask_outliers : bool, optional
            Exclude outliers from fit (default: False)

        Returns
        -------
        detrended_mag : pd.Series
            Detrended magnitude values
        """
        # Create mask for valid data
        valid_mask = np.isfinite(mag) & np.isfinite(param)

        # Optionally exclude outliers from fit
        if mask_outliers and 'outlier' in mag.index:
            valid_mask = valid_mask & ~mag.index.get_level_values('outlier')

        if np.sum(valid_mask) < degree + 2:
            print(f"Warning: Not enough valid points for {param_name} detrending")
            return mag

        # Fit polynomial
        coeffs = np.polyfit(param[valid_mask], mag[valid_mask], degree)
        trend = np.polyval(coeffs, param)

        # Subtract trend (keeping mean magnitude)
        mean_mag = np.nanmean(mag[valid_mask])
        detrended = mag - trend + mean_mag

        # Report statistics
        rms_before = np.nanstd(mag[valid_mask])
        rms_after = np.nanstd(detrended[valid_mask])
        improvement = (rms_before - rms_after) / rms_before * 100

        print(f"\n{param_name} detrending (degree {degree}):")
        print(f"  {param_name} range: {np.min(param):.3f} - {np.max(param):.3f}")
        print(f"  RMS before: {rms_before:.4f} mag")
        print(f"  RMS after: {rms_after:.4f} mag")
        print(f"  Improvement: {improvement:.1f}%")

        return detrended

    def find_variable_sources(self, threshold: float = 0.01) -> pd.DataFrame:
        """
        Find potentially variable sources in the field.
        
        Parameters
        ----------
        threshold : float, optional
            Variability threshold (RMS in magnitudes, default: 0.01)
            
        Returns
        -------
        variables : pandas.DataFrame
            Table of variable source candidates
        """
        # Detect sources in first image
        catalog = self.detect_sources()
        
        variable_sources = []
        
        for source in catalog:
            # Get photometry for this source
            coords = (source.xcentroid, source.ycentroid)
            
            try:
                phot = self.aperture_photometry_timeseries(coords, use_wcs=False)
                
                # Calculate variability metrics
                mags = phot['mag'].dropna()
                if len(mags) > 3:  # Need minimum observations
                    rms = np.std(mags)
                    mean_mag = np.mean(mags)
                    
                    if rms > threshold:
                        variable_sources.append({
                            'source_id': source.label,
                            'x': source.xcentroid,
                            'y': source.ycentroid,
                            'mean_mag': mean_mag,
                            'rms_mag': rms,
                            'n_obs': len(mags)
                        })
            except Exception:
                # Skip sources that cause errors
                continue
        
        return pd.DataFrame(variable_sources)
    
    def _single_star_photometry(self, coords: Tuple[float, float], 
                               aperture_radius: float = 5.0,
                               annulus_inner: float = 8.0,
                               annulus_outer: float = 12.0) -> pd.DataFrame:
        """
        Helper function for parallel photometry of a single star.
        
        Parameters
        ----------
        coords : tuple
            Star coordinates (x, y)
        aperture_radius : float, optional
            Aperture radius in pixels (default: 5.0)
        annulus_inner : float, optional
            Inner radius of background annulus (default: 8.0)  
        annulus_outer : float, optional
            Outer radius of background annulus (default: 12.0)
            
        Returns
        -------
        results : pandas.DataFrame
            Photometry results for this star
        """
        try:
            return self.aperture_photometry_timeseries(
                coords, aperture_radius, annulus_inner, annulus_outer, use_wcs=False)
        except Exception as e:
            # Return empty DataFrame on error
            return pd.DataFrame()
    
    def find_comparison_stars(self, 
                            target_coords: Union[Tuple[float, float], SkyCoord],
                            n_stars: int = 10,
                            brightness_tolerance: float = 2.0,
                            edge_buffer: int = 50,
                            aperture_radius: float = 5.0,
                            max_variability: float = 0.05,
                            min_separation: float = 20.0,
                            use_wcs: bool = True,
                            n_jobs: int = -1) -> List[Tuple[float, float]]:
        """
        Automatically find optimal comparison stars for differential photometry.
        
        Parameters
        ----------
        target_coords : tuple or SkyCoord
            Target star coordinates
        n_stars : int, optional
            Number of comparison stars to select (default: 10)
        brightness_tolerance : float, optional
            Magnitude range for comparison star selection (default: 2.0)
        edge_buffer : int, optional
            Minimum distance from image edges in pixels (default: 50)
        aperture_radius : float, optional
            Aperture radius for photometry (default: 5.0)
        max_variability : float, optional
            Maximum allowed RMS variability for comparison stars (default: 0.05)
        min_separation : float, optional
            Minimum separation between stars in pixels (default: 20.0)
        use_wcs : bool, optional
            Use WCS for coordinate conversion (default: True)
        n_jobs : int, optional
            Number of parallel jobs (-1 for all cores, default: -1)
            
        Returns
        -------
        comparison_coords : list
            List of (x, y) coordinates for selected comparison stars
        """
        if self.images is None:
            self.load_data()
            
        # Get target photometry to determine brightness
        target_phot = self.aperture_photometry_timeseries(
            target_coords, aperture_radius=aperture_radius, use_wcs=use_wcs)
        target_mag = np.median(target_phot['mag'].dropna())
        
        if not np.isfinite(target_mag):
            raise ValueError("Could not determine target star brightness")
        
        # Convert target coordinates to pixels if needed
        if isinstance(target_coords, SkyCoord) and use_wcs:
            wcs = self.fits_loader.get_wcs(self.fits_loader.file_paths[0])
            if wcs is not None:
                target_x, target_y = wcs.world_to_pixel(target_coords)
            else:
                raise ValueError("No WCS available for coordinate conversion")
        else:
            target_x, target_y = target_coords
        
        # Detect sources in reference image
        print("Detecting sources in reference image...")
        catalog = self.detect_sources()

        # Handle case where no sources are detected
        if not catalog or len(catalog) == 0:
            raise ValueError("No sources detected in reference image")

        # Filter sources by position (avoid edges)
        image_shape = self.images[0].shape
        position_mask = (
            (catalog.xcentroid > edge_buffer) &
            (catalog.xcentroid < image_shape[1] - edge_buffer) &
            (catalog.ycentroid > edge_buffer) &
            (catalog.ycentroid < image_shape[0] - edge_buffer)
        )

        # Filter by separation from target
        separations = np.sqrt((catalog.xcentroid - target_x)**2 +
                            (catalog.ycentroid - target_y)**2)
        separation_mask = separations > min_separation

        # Combine masks
        valid_mask = position_mask & separation_mask
        valid_sources = [catalog[i] for i in range(len(catalog)) if valid_mask[i]]
        
        if len(valid_sources) < n_stars:
            warnings.warn(f"Only {len(valid_sources)} valid sources found, "
                         f"requested {n_stars}")
            n_stars = len(valid_sources)
        
        print(f"Found {len(valid_sources)} potential comparison stars")
        
        # Get photometry for all potential comparison stars in parallel
        print("Performing parallel photometry for comparison star candidates...")
        candidate_coords = [(src.xcentroid, src.ycentroid) for src in valid_sources]
        
        # Use joblib for parallel processing
        photometry_results = Parallel(n_jobs=n_jobs, verbose=1)(
            delayed(self._single_star_photometry)(
                coords, aperture_radius) 
            for coords in candidate_coords
        )
        
        # Analyze variability and brightness of each candidate
        candidates = []
        for i, (coords, phot_result) in enumerate(zip(candidate_coords, photometry_results)):
            if len(phot_result) == 0:  # Skip failed photometry
                continue
                
            mags = phot_result['mag'].dropna()
            if len(mags) < 3:  # Need minimum observations
                continue
                
            mean_mag = np.mean(mags)
            rms_mag = np.std(mags)
            
            # Filter by brightness (similar to target)
            if abs(mean_mag - target_mag) <= brightness_tolerance:
                candidates.append({
                    'coords': coords,
                    'mean_mag': mean_mag,
                    'rms_mag': rms_mag,
                    'n_obs': len(mags),
                    'source_idx': i
                })
        
        if len(candidates) == 0:
            raise ValueError("No suitable comparison stars found")
        
        # Sort by variability (most stable first)
        candidates = sorted(candidates, key=lambda x: x['rms_mag'])
        
        # Filter by maximum variability
        stable_candidates = [c for c in candidates if c['rms_mag'] <= max_variability]
        
        if len(stable_candidates) < n_stars:
            warnings.warn(f"Only {len(stable_candidates)} stars meet variability criteria "
                         f"(RMS < {max_variability}), selecting {min(n_stars, len(candidates))} "
                         f"least variable stars")
            stable_candidates = candidates[:n_stars]
        
        # Select the best n_stars
        selected = stable_candidates[:n_stars]
        
        print(f"Selected {len(selected)} comparison stars:")
        for i, star in enumerate(selected):
            print(f"  Star {i+1}: ({star['coords'][0]:.1f}, {star['coords'][1]:.1f}) "
                  f"mag={star['mean_mag']:.3f} RMS={star['rms_mag']:.4f}")
        
        return [star['coords'] for star in selected]
    
    def find_target_star(self, 
                        nominal_coords: Union[Tuple[float, float], SkyCoord],
                        search_radius: float = 10.0,
                        use_wcs: bool = True,
                        image_idx: int = 0) -> Tuple[float, float]:
        """
        Find the actual target star position within a search radius of nominal coordinates.
        
        This is useful when WCS coordinates are slightly off and you need to find
        the brightest source near the expected position.
        
        Parameters
        ----------
        nominal_coords : tuple or SkyCoord
            Nominal target coordinates
        search_radius : float, optional
            Search radius in pixels (default: 10.0)
        use_wcs : bool, optional
            Use WCS for coordinate conversion (default: True)
        image_idx : int, optional
            Image index to use for source detection (default: 0)
            
        Returns
        -------
        actual_coords : tuple
            Actual (x, y) pixel coordinates of brightest source in search area
        """
        if self.images is None:
            self.load_data()
            
        # Convert nominal coordinates to pixels if needed
        if isinstance(nominal_coords, SkyCoord) and use_wcs:
            wcs = self.fits_loader.get_wcs(self.fits_loader.file_paths[image_idx])
            if wcs is not None:
                nominal_x, nominal_y = wcs.world_to_pixel(nominal_coords)
            else:
                raise ValueError("No WCS available for coordinate conversion")
        else:
            nominal_x, nominal_y = nominal_coords
        
        print(f"Searching for target star near ({nominal_x:.1f}, {nominal_y:.1f}) "
              f"within {search_radius} pixels...")
        
        # Detect sources in the image
        catalog = self.detect_sources(image_idx=image_idx)
        
        if len(catalog) == 0:
            raise ValueError("No sources detected in image")
        
        # Calculate distances from nominal position
        distances = np.sqrt((catalog.xcentroid - nominal_x)**2 + 
                           (catalog.ycentroid - nominal_y)**2)
        
        # Find sources within search radius
        within_radius_mask = distances <= search_radius
        nearby_sources = [catalog[i] for i in range(len(catalog)) if within_radius_mask[i]]
        nearby_distances = distances[within_radius_mask]
        
        if len(nearby_sources) == 0:
            print(f"Warning: No sources found within {search_radius} pixels of nominal position")
            print(f"Using nominal coordinates ({nominal_x:.2f}, {nominal_y:.2f})")
            return (float(nominal_x), float(nominal_y))
        
        # Find the brightest source within the search radius
        # Use segment_flux as a proxy for brightness
        fluxes = np.array([src.segment_flux for src in nearby_sources])
        brightest_idx = np.argmax(fluxes)
        brightest_source = nearby_sources[brightest_idx]
        
        actual_x = float(brightest_source.xcentroid)
        actual_y = float(brightest_source.ycentroid)
        offset_distance = float(nearby_distances[brightest_idx])
        
        print(f"Found target star at ({actual_x:.2f}, {actual_y:.2f}) "
              f"(offset: {offset_distance:.1f} pixels)")
        
        return (actual_x, actual_y)
    
    def estimate_seeing_single_image(self, image: np.ndarray, image_idx: int = 0,
                                     n_sources: int = 10, verbose: bool = True) -> float:
        """
        Estimate seeing (FWHM) from bright, isolated sources in a single image.

        Parameters
        ----------
        image : np.ndarray
            Image array to analyze
        image_idx : int, optional
            Image index for background estimation (default: 0)
        n_sources : int, optional
            Number of sources to use for estimation (default: 10)
        verbose : bool, optional
            Print seeing estimate (default: True)

        Returns
        -------
        fwhm : float
            Estimated FWHM in pixels
        """
        if self.images is None:
            self.load_data()

        # Detect sources in this specific image
        catalog = self.detect_sources(image_idx=image_idx)

        if len(catalog) < 3:
            if verbose:
                print(f"Warning: Too few sources for seeing estimation (image {image_idx}), using default FWHM=3.0")
            return 3.0

        # Sort by flux and select brightest isolated sources
        fluxes = np.array([src.segment_flux for src in catalog])
        flux_order = np.argsort(fluxes)[::-1]  # Brightest first

        fwhm_estimates = []

        for i in flux_order[:n_sources * 2]:  # Check more sources than needed
            source = catalog[i]

            # Check if source is isolated (no neighbors within 20 pixels)
            x, y = source.xcentroid, source.ycentroid
            separations = np.sqrt((catalog.xcentroid - x)**2 + (catalog.ycentroid - y)**2)
            n_neighbors = np.sum((separations > 0) & (separations < 20))

            if n_neighbors == 0:  # Isolated source
                # Use source moments to estimate FWHM
                # FWHM ≈ 2.355 * sigma for Gaussian profile
                try:
                    # Estimate from source moments (approximate)
                    fwhm_x = 2.355 * np.sqrt(source.moments_central[2, 0] / source.moments_central[0, 0])
                    fwhm_y = 2.355 * np.sqrt(source.moments_central[0, 2] / source.moments_central[0, 0])
                    fwhm = np.mean([fwhm_x, fwhm_y])

                    if 1.0 < fwhm < 20.0:  # Reasonable range
                        fwhm_estimates.append(fwhm)

                except (AttributeError, RuntimeError, ZeroDivisionError):
                    continue

            if len(fwhm_estimates) >= n_sources:
                break

        if len(fwhm_estimates) < 3:
            if verbose:
                print(f"Warning: Could not estimate seeing reliably (image {image_idx}), using default FWHM=3.0")
            return 3.0

        # Use median to avoid outliers
        median_fwhm = np.median(fwhm_estimates)
        if verbose:
            print(f"Image {image_idx}: Estimated seeing = {median_fwhm:.2f} pixels FWHM")

        return median_fwhm

    def estimate_seeing(self, image_idx: int = 0, n_sources: int = 10) -> float:
        """
        Estimate seeing (FWHM) from bright, isolated sources.

        Parameters
        ----------
        image_idx : int, optional
            Image index to analyze (default: 0)
        n_sources : int, optional
            Number of sources to use for estimation (default: 10)

        Returns
        -------
        fwhm : float
            Estimated FWHM in pixels
        """
        if self.images is None:
            self.load_data()

        return self.estimate_seeing_single_image(
            self.images[image_idx], image_idx, n_sources, verbose=True)

    def estimate_seeing_all_images(self, n_sources: int = 10, n_jobs: int = -1) -> np.ndarray:
        """
        Estimate seeing (FWHM) for all images in parallel.

        Parameters
        ----------
        n_sources : int, optional
            Number of sources to use for estimation per image (default: 10)
        n_jobs : int, optional
            Number of parallel jobs (-1 for all cores, default: -1)

        Returns
        -------
        fwhm_array : np.ndarray
            Array of FWHM estimates for each image (pixels)
        """
        if self.images is None:
            self.load_data()

        print(f"Estimating seeing for {len(self.images)} images in parallel...")

        # Estimate FWHM for all images in parallel
        fwhm_values = Parallel(n_jobs=n_jobs, verbose=1)(
            delayed(self.estimate_seeing_single_image)(
                self.images[i], i, n_sources, verbose=False)
            for i in range(len(self.images))
        )

        fwhm_array = np.array(fwhm_values)

        print(f"Seeing estimation complete:")
        print(f"  FWHM range: {np.min(fwhm_array):.2f} - {np.max(fwhm_array):.2f} pixels")
        print(f"  Mean FWHM: {np.mean(fwhm_array):.2f} pixels")

        # Cache the results
        self._fwhm_cache = fwhm_array

        return fwhm_array
    
    def compute_optimal_apertures(self, fwhm: float, target_type: str = 'point_source') -> Tuple[float, float, float]:
        """
        Compute optimal aperture and annulus radii based on FWHM and target type.

        Parameters
        ----------
        fwhm : float
            Seeing FWHM in pixels
        target_type : str, optional
            Type of target: 'point_source' or 'extended' (default: 'point_source')

        Returns
        -------
        aperture_radius : float
            Optimized aperture radius
        annulus_inner : float
            Optimized inner annulus radius
        annulus_outer : float
            Optimized outer annulus radius
        """
        # Optimize based on target type
        if target_type == 'point_source':
            # For point sources: 1.2-1.5 × FWHM gives ~90% flux capture with good SNR
            aperture_radius = 1.3 * fwhm
        elif target_type == 'extended':
            # For extended sources: larger aperture for flux completeness
            aperture_radius = 2.0 * fwhm
        else:
            raise ValueError("target_type must be 'point_source' or 'extended'")

        # Background annulus: start at 1.5× aperture radius
        annulus_inner = max(aperture_radius * 1.5, aperture_radius + 2.0)
        annulus_outer = annulus_inner + max(fwhm * 2.0, 4.0)  # Width of ~2×FWHM

        return aperture_radius, annulus_inner, annulus_outer

    def optimize_aperture_radius(self,
                                target_coords: Union[Tuple[float, float], SkyCoord],
                                fwhm: Optional[float] = None,
                                target_type: str = 'point_source',
                                use_wcs: bool = True) -> Tuple[float, float, float]:
        """
        Optimize aperture and annulus radii based on seeing and target properties.

        Parameters
        ----------
        target_coords : tuple or SkyCoord
            Target coordinates
        fwhm : float, optional
            Seeing FWHM in pixels. If None, will be estimated automatically
        target_type : str, optional
            Type of target: 'point_source' or 'extended' (default: 'point_source')
        use_wcs : bool, optional
            Use WCS for coordinate conversion (default: True)

        Returns
        -------
        aperture_radius : float
            Optimized aperture radius
        annulus_inner : float
            Optimized inner annulus radius
        annulus_outer : float
            Optimized outer annulus radius
        """
        if fwhm is None:
            fwhm = self.estimate_seeing()

        aperture_radius, annulus_inner, annulus_outer = self.compute_optimal_apertures(fwhm, target_type)

        print(f"Optimized apertures: radius={aperture_radius:.1f}, "
              f"annulus={annulus_inner:.1f}-{annulus_outer:.1f} pixels")

        return aperture_radius, annulus_inner, annulus_outer
    
    def optimize_n_comparison_stars(self,
                                    target_coords: Union[Tuple[float, float], SkyCoord],
                                    comparison_coords_pool: List[Tuple[float, float]],
                                    aperture_radius: float = 5.0,
                                    annulus_inner: float = 8.0,
                                    annulus_outer: float = 12.0,
                                    min_stars: int = 3,
                                    max_stars: Optional[int] = None) -> int:
        """
        Optimize the number of comparison stars by minimizing the RMS of differential photometry.

        Parameters
        ----------
        target_coords : tuple or SkyCoord
            Target star coordinates (pixel coordinates expected)
        comparison_coords_pool : list
            Pool of candidate comparison star coordinates (sorted by quality)
        aperture_radius : float, optional
            Aperture radius in pixels (default: 5.0)
        annulus_inner : float, optional
            Inner radius of background annulus (default: 8.0)
        annulus_outer : float, optional
            Outer radius of background annulus (default: 12.0)
        min_stars : int, optional
            Minimum number of comparison stars to test (default: 3)
        max_stars : int, optional
            Maximum number of comparison stars to test (default: all available)

        Returns
        -------
        optimal_n : int
            Optimal number of comparison stars
        """
        if max_stars is None:
            max_stars = len(comparison_coords_pool)

        max_stars = min(max_stars, len(comparison_coords_pool))
        min_stars = max(min_stars, 1)

        if max_stars < min_stars:
            raise ValueError(f"Not enough comparison stars: have {len(comparison_coords_pool)}, need at least {min_stars}")

        print(f"\nOptimizing number of comparison stars ({min_stars}-{max_stars})...")

        # Get target photometry once
        target_phot = self.aperture_photometry_timeseries(
            target_coords, aperture_radius, annulus_inner, annulus_outer, use_wcs=False)
        target_mag = target_phot['mag'].values

        # Get photometry for all comparison stars once
        print("Computing photometry for all comparison star candidates...")
        comparison_phot_list = []
        for i, ref_coord in enumerate(comparison_coords_pool[:max_stars]):
            ref_phot = self.aperture_photometry_timeseries(
                ref_coord, aperture_radius, annulus_inner, annulus_outer, use_wcs=False)
            comparison_phot_list.append(ref_phot['mag'].values)

        comparison_mags = np.array(comparison_phot_list)

        # Test different numbers of comparison stars
        n_stars_range = range(min_stars, max_stars + 1)
        rms_values = []
        stability_scores = []

        for n_stars in n_stars_range:
            # Use the first n_stars (already sorted by quality)
            ensemble_ref = np.nanmean(comparison_mags[:n_stars], axis=0)
            diff_mag = target_mag - ensemble_ref

            # Calculate RMS of differential magnitude (primary metric)
            valid_diff = diff_mag[np.isfinite(diff_mag)]
            if len(valid_diff) < 3:
                rms_values.append(np.inf)
                stability_scores.append(np.inf)
                continue

            rms = np.std(valid_diff)
            rms_values.append(rms)

            # Calculate stability score: split data in half and compare RMS
            # This helps detect if we're adding unstable comparison stars
            mid = len(valid_diff) // 2
            rms_first_half = np.std(valid_diff[:mid])
            rms_second_half = np.std(valid_diff[mid:])
            stability = abs(rms_first_half - rms_second_half) / rms
            stability_scores.append(stability)

        # Convert to arrays
        rms_values = np.array(rms_values)
        stability_scores = np.array(stability_scores)

        # Normalize metrics for combined score
        # We want: low RMS, low stability score (consistent across time)
        normalized_rms = (rms_values - np.min(rms_values)) / (np.max(rms_values) - np.min(rms_values) + 1e-10)
        normalized_stability = (stability_scores - np.min(stability_scores)) / (np.max(stability_scores) - np.min(stability_scores) + 1e-10)

        # Combined loss function: weighted sum
        # RMS is more important (weight=0.8), stability secondary (weight=0.2)
        loss = 0.8 * normalized_rms + 0.2 * normalized_stability

        # Find optimal number
        optimal_idx = np.argmin(loss)
        optimal_n = n_stars_range[optimal_idx]

        # Display results
        print("\nComparison star optimization results:")
        print(f"{'N Stars':<10} {'RMS (mag)':<12} {'Stability':<12} {'Loss':<10}")
        print("-" * 50)
        for i, n_stars in enumerate(n_stars_range):
            marker = " <-- OPTIMAL" if n_stars == optimal_n else ""
            print(f"{n_stars:<10} {rms_values[i]:<12.5f} {stability_scores[i]:<12.5f} {loss[i]:<10.5f}{marker}")

        print(f"\nOptimal number of comparison stars: {optimal_n}")
        print(f"  RMS with {optimal_n} stars: {rms_values[optimal_idx]:.5f} mag")

        return optimal_n

    def automatic_differential_photometry(self,
                                        target_coords: Union[Tuple[float, float], SkyCoord],
                                        n_comparison_stars: int = 10,
                                        aperture_radius: Optional[float] = 5.0,
                                        annulus_inner: Optional[float] = 8.0,
                                        annulus_outer: Optional[float] = 12.0,
                                        use_wcs: bool = True,
                                        n_jobs: int = -1,
                                        search_radius: float = 10.0,
                                        optimize_n_stars: bool = False,
                                        max_comparison_pool: int = 30,
                                        optimize_per_image: bool = False,
                                        target_type: str = 'point_source',
                                        sigma_clip: Optional[float] = None,
                                        use_weights: bool = True,
                                        detrend_airmass: bool = False,
                                        detrend_seeing: bool = False) -> pd.DataFrame:
        """
        Perform automatic differential photometry with optimal comparison star selection.

        Parameters
        ----------
        target_coords : tuple or SkyCoord
            Target star coordinates
        n_comparison_stars : int, optional
            Number of comparison stars to use (default: 10). Ignored if optimize_n_stars=True.
        aperture_radius : float, optional
            Aperture radius in pixels (default: 5.0, ignored if optimize_per_image=True)
        annulus_inner : float, optional
            Inner radius of background annulus (default: 8.0, ignored if optimize_per_image=True)
        annulus_outer : float, optional
            Outer radius of background annulus (default: 12.0, ignored if optimize_per_image=True)
        use_wcs : bool, optional
            Use WCS for coordinate conversion (default: True)
        n_jobs : int, optional
            Number of parallel jobs (-1 for all cores, default: -1)
        search_radius : float, optional
            Search radius for finding actual target star position (default: 10.0)
        optimize_n_stars : bool, optional
            Automatically optimize the number of comparison stars (default: False)
        max_comparison_pool : int, optional
            Maximum size of comparison star pool for optimization (default: 30)
        optimize_per_image : bool, optional
            Optimize aperture radii for each individual image based on seeing (default: False)
        target_type : str, optional
            Target type for aperture optimization: 'point_source' or 'extended' (default: 'point_source')
        sigma_clip : float, optional
            Sigma threshold for outlier rejection (e.g., 3.0 or 5.0). If None, no clipping (default: None)

        Returns
        -------
        results : pandas.DataFrame
            Differential photometry results with 'outlier' column if sigma_clip is set
        """
        # Pre-compute background maps once (caching optimization)
        # This avoids recomputing background for each photometry call
        if not self.background_maps:
            self.estimate_background()

        # First, find the actual target star position if using WCS
        if use_wcs and isinstance(target_coords, (SkyCoord, tuple)):
            try:
                actual_target_coords = self.find_target_star(
                    nominal_coords=target_coords,
                    search_radius=search_radius,
                    use_wcs=use_wcs
                )
                print(f"Using corrected target coordinates: ({actual_target_coords[0]:.2f}, {actual_target_coords[1]:.2f})")
            except Exception as e:
                print(f"Warning: Could not find target star automatically: {e}")
                print("Using nominal coordinates")
                actual_target_coords = target_coords
        else:
            actual_target_coords = target_coords

        # Determine how many comparison stars to find
        # If optimizing, we need a larger pool to test different combinations
        if optimize_n_stars:
            pool_size = max_comparison_pool
            print(f"Finding comparison star pool (up to {pool_size} stars) for optimization...")
        else:
            pool_size = n_comparison_stars
            print(f"Finding {n_comparison_stars} optimal comparison stars...")

        comparison_coords_pool = self.find_comparison_stars(
            target_coords=actual_target_coords,
            n_stars=pool_size,
            aperture_radius=aperture_radius,
            use_wcs=False,  # Use pixel coordinates from here on
            n_jobs=n_jobs
        )

        # Optimize number of comparison stars if requested
        if optimize_n_stars:
            optimal_n = self.optimize_n_comparison_stars(
                target_coords=actual_target_coords,
                comparison_coords_pool=comparison_coords_pool,
                aperture_radius=aperture_radius,
                annulus_inner=annulus_inner,
                annulus_outer=annulus_outer,
                min_stars=3,
                max_stars=min(25, len(comparison_coords_pool))  # Cap at 25 for efficiency
            )
            comparison_coords = comparison_coords_pool[:optimal_n]
        else:
            comparison_coords = comparison_coords_pool

        print(f"Performing differential photometry with {len(comparison_coords)} comparison stars...")
        return self.differential_photometry(
            target_coords=actual_target_coords,
            reference_coords=comparison_coords,
            aperture_radius=aperture_radius,
            annulus_inner=annulus_inner,
            annulus_outer=annulus_outer,
            optimize_per_image=optimize_per_image,
            target_type=target_type,
            n_jobs=n_jobs,
            sigma_clip=sigma_clip,
            use_weights=use_weights,
            detrend_airmass=detrend_airmass,
            detrend_seeing=detrend_seeing
        )