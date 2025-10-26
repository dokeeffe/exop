"""
FITS file I/O and validation utilities.
"""

import os
from pathlib import Path
from typing import List, Union, Optional, Tuple
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
import astropy.units as u


class FITSLoader:
    """Load and validate FITS files for photometry analysis."""
    
    def __init__(self, file_paths: List[Union[str, Path]]):
        """
        Initialize with list of FITS file paths.
        
        Parameters
        ----------
        file_paths : list
            List of paths to FITS files
        """
        self.file_paths = [Path(p) for p in file_paths]
        self.validate_files()
        
    def validate_files(self) -> None:
        """Validate that all files exist and are readable FITS files."""
        for file_path in self.file_paths:
            if not file_path.exists():
                raise FileNotFoundError(f"File not found: {file_path}")
            
            try:
                with fits.open(file_path) as hdul:
                    if len(hdul) == 0:
                        raise ValueError(f"Empty FITS file: {file_path}")
            except Exception as e:
                raise ValueError(f"Invalid FITS file {file_path}: {e}")
    
    def load_image_data(self, file_path: Union[str, Path], 
                       extension: int = 0) -> Tuple[np.ndarray, fits.Header]:
        """
        Load image data and header from a FITS file.
        
        Parameters
        ----------
        file_path : str or Path
            Path to FITS file
        extension : int, optional
            FITS extension to load (default: 0)
            
        Returns
        -------
        data : numpy.ndarray
            Image data array
        header : astropy.io.fits.Header
            FITS header
        """
        with fits.open(file_path) as hdul:
            data = hdul[extension].data
            header = hdul[extension].header
            
        if data is None:
            raise ValueError(f"No image data in extension {extension} of {file_path}")
            
        return data.astype(np.float64), header
    
    def get_target_name(self) -> Optional[str]:
        """
        Extract target star name from FITS headers.

        Looks for common target name keywords in the first FITS header.
        Returns None if no target name is found.

        Returns
        -------
        target_name : str or None
            Target star name if found, None otherwise
        """
        if not self.file_paths:
            return None

        try:
            _, header = self.load_image_data(self.file_paths[0])

            # Try common target name keywords
            target_keywords = ['TARGET', 'OBJECT', 'TARGNAME', 'TARG_NAME', 'NAME']

            for keyword in target_keywords:
                if keyword in header:
                    target_name = header[keyword].strip()
                    if target_name and target_name.upper() not in ['UNKNOWN', 'NONE', '']:
                        return target_name

            return None
        except Exception:
            return None

    def get_observation_times(self) -> List[Time]:
        """
        Extract observation times from FITS headers.

        Returns
        -------
        times : list of astropy.time.Time
            Observation times for each file
        """
        times = []

        for file_path in self.file_paths:
            _, header = self.load_image_data(file_path)

            # Try common time keywords
            time_keywords = ['DATE-OBS', 'MJD-OBS', 'JD', 'BJD', 'HJD']
            time_found = False
            
            for keyword in time_keywords:
                if keyword in header:
                    if keyword == 'DATE-OBS':
                        time_obj = Time(header[keyword], format='isot')
                    elif keyword == 'MJD-OBS':
                        time_obj = Time(header[keyword], format='mjd')
                    else:  # JD, BJD, HJD
                        time_obj = Time(header[keyword], format='jd')
                    
                    times.append(time_obj)
                    time_found = True
                    break
            
            if not time_found:
                warnings.warn(f"No time information found in {file_path}")
                times.append(None)
                
        return times
    
    def get_wcs(self, file_path: Union[str, Path], 
                extension: int = 0) -> Optional[WCS]:
        """
        Extract WCS information from FITS header.
        
        Parameters
        ----------
        file_path : str or Path
            Path to FITS file
        extension : int, optional
            FITS extension (default: 0)
            
        Returns
        -------
        wcs : astropy.wcs.WCS or None
            WCS object if available
        """
        _, header = self.load_image_data(file_path, extension)
        
        try:
            wcs = WCS(header)
            return wcs
        except Exception:
            warnings.warn(f"Could not parse WCS from {file_path}")
            return None
    
    def load_all_images(self) -> Tuple[List[np.ndarray], List[fits.Header]]:
        """
        Load all images and headers.
        
        Returns
        -------
        images : list of numpy.ndarray
            List of image data arrays
        headers : list of astropy.io.fits.Header
            List of FITS headers
        """
        images = []
        headers = []
        
        for file_path in self.file_paths:
            data, header = self.load_image_data(file_path)
            images.append(data)
            headers.append(header)
            
        return images, headers
    
    def get_image_stats(self) -> dict:
        """
        Get basic statistics for all images.
        
        Returns
        -------
        stats : dict
            Dictionary with image statistics
        """
        stats = {
            'n_files': len(self.file_paths),
            'shapes': [],
            'mean_values': [],
            'std_values': [],
            'min_values': [],
            'max_values': []
        }
        
        for file_path in self.file_paths:
            data, _ = self.load_image_data(file_path)
            
            stats['shapes'].append(data.shape)
            stats['mean_values'].append(np.mean(data))
            stats['std_values'].append(np.std(data))
            stats['min_values'].append(np.min(data))
            stats['max_values'].append(np.max(data))
        
        return stats