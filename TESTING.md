# EXOP Testing Guide

## Overview

EXOP includes a comprehensive test suite with unit tests for all major components. The tests use **pytest** as the testing framework with support for fixtures, mocking, and coverage reporting.

## Test Structure

```
tests/
├── __init__.py                    # Package marker
├── conftest.py                    # Shared fixtures and test configuration
├── test_fits_io.py               # FITS file I/O tests
├── test_photometry.py            # Photometry pipeline tests
├── test_analysis.py              # Timeseries analysis tests
└── test_cli.py                   # CLI command tests
```

## Installation

### Install Test Dependencies

```bash
pip install pytest pytest-cov pytest-mock
```

Or use the included requirements:

```bash
pip install -r requirements.txt
```

## Running Tests

### Run All Tests

```bash
pytest tests/
```

### Run with Verbose Output

```bash
pytest tests/ -v
```

### Run Specific Test File

```bash
pytest tests/test_fits_io.py
```

### Run Specific Test Class

```bash
pytest tests/test_fits_io.py::TestFITSLoaderBasic
```

### Run Specific Test Method

```bash
pytest tests/test_fits_io.py::TestFITSLoaderBasic::test_init_with_valid_files
```

### Run with Coverage Report

```bash
pytest tests/ --cov=exop --cov-report=html
```

This creates an HTML coverage report in `htmlcov/index.html`

### Run Tests Matching a Pattern

```bash
pytest tests/ -k "binning"
```

### Run Tests with Markers

```bash
pytest tests/ -m "not slow"
```

## Test Coverage Status

Current test statistics:
- **Total Tests**: 75
- **Passing**: 48+
- **Coverage Areas**: FITS I/O, Photometry, Analysis, CLI

### Test Categories

#### FITS I/O Tests (test_fits_io.py)
- ✅ File loading and validation
- ✅ Image data extraction
- ✅ Target name extraction
- ✅ Observation time extraction
- ✅ WCS coordinate handling
- ✅ Error handling and edge cases

#### Photometry Tests (test_photometry.py)
- ✅ Pipeline initialization
- ✅ Background estimation
- ✅ Source detection
- ✅ Aperture photometry
- ✅ Aperture optimization
- ✅ FWHM estimation
- ✅ Per-image optimization
- ✅ Differential photometry with manual references

#### Analysis Tests (test_analysis.py)
- ✅ Data cleaning
- ✅ Statistical calculations
- ✅ Binning with error propagation
- ✅ Period search (Lomb-Scargle)
- ✅ Lightcurve folding
- ✅ Data visualization

#### CLI Tests (test_cli.py)
- ✅ Photometry command
- ✅ Differential photometry command
- ✅ Analysis command
- ✅ Various options and parameters
- ✅ Error handling

## Test Fixtures

### Common Fixtures (conftest.py)

#### `temp_fits_dir`
Temporary directory for FITS files
```python
def test_something(temp_fits_dir):
    # temp_fits_dir is a Path object
    output_file = temp_fits_dir / 'output.fits'
```

#### `sample_fits_files`
Creates 5 test FITS files with realistic data
```python
def test_fits_loading(sample_fits_files):
    assert len(sample_fits_files) == 5
    # Each file is a full path to a FITS file
```

#### `sample_photometry_data`
Creates sample photometry data with a transit signal
```python
def test_analysis(sample_photometry_data):
    assert len(sample_photometry_data) == 100
    # Includes time, flux, mag, diff_mag columns
```

#### `sample_photometry_data_with_flags`
Sample data with outlier flags
```python
def test_outliers(sample_photometry_data_with_flags):
    # Data has 'outlier' column with True/False values
```

#### `sample_per_image_data`
Sample data with per-image optimization columns
```python
def test_per_image(sample_per_image_data):
    assert 'fwhm' in sample_per_image_data.columns
    assert 'aperture_radius' in sample_per_image_data.columns
```

## Example Tests

### Testing FITS Loading

```python
def test_load_fits(sample_fits_files):
    """Test loading FITS files."""
    from exop.fits_io import FITSLoader

    loader = FITSLoader(sample_fits_files)
    images, headers = loader.load_all_images()

    assert len(images) == len(sample_fits_files)
    assert all(img.shape == (100, 100) for img in images)
```

### Testing Photometry Pipeline

```python
def test_photometry(sample_fits_files):
    """Test photometry pipeline."""
    from exop.fits_io import FITSLoader
    from exop.photometry import PhotometryPipeline

    loader = FITSLoader(sample_fits_files)
    pipeline = PhotometryPipeline(loader)
    pipeline.load_data()

    results = pipeline.aperture_photometry_timeseries(
        target_coords=(50, 50),
        aperture_radius=5.0,
        use_wcs=False
    )

    assert 'mag' in results.columns
    assert len(results) == len(sample_fits_files)
```

### Testing Binning with Error Propagation

```python
def test_binning(sample_photometry_data):
    """Test binning with error propagation."""
    from exop.analysis import TimeseriesAnalysis

    analysis = TimeseriesAnalysis(sample_photometry_data)
    binned = analysis.bin_timeseries(bin_size=5)

    # Error should be reduced by sqrt(bin_size)
    expected_err = 0.01 / np.sqrt(5)
    assert np.isclose(binned['mag_err'].iloc[0], expected_err, rtol=0.01)
```

## Troubleshooting

### Tests Fail with FITS Time Format Error

If you see: `ValueError: Time ... does not match isot format`

**Solution**: The FITS header DATE-OBS must be in ISO 8601 format with 'T' separator:
```python
from astropy.time import Time
t = Time('2023-01-01T00:00:00', format='isot')
header['DATE-OBS'] = t.isot  # Use .isot, not .iso
```

### Mock Object Errors

If plotting tests fail with mock-related errors:

**Solution**: Ensure matplotlib mocking is properly configured:
```python
from unittest.mock import patch

@patch('matplotlib.pyplot.subplots')
def test_plot(mock_subplots, sample_data):
    mock_fig = mock_subplots.return_value[0]
    mock_ax = mock_subplots.return_value[1]
    # test code
```

### Import Errors

If you get `ImportError` when running tests:

**Solution**: Ensure EXOP is installed in development mode:
```bash
pip install -e .
```

## Performance Tips

### Run Fast Tests Only

```bash
pytest tests/ -m "not slow"
```

### Run Tests in Parallel

Install pytest-xdist:
```bash
pip install pytest-xdist
```

Then run:
```bash
pytest tests/ -n auto
```

### Run Only Failed Tests

```bash
pytest tests/ --lf
```

### Run Only Previously Failed Tests

```bash
pytest tests/ --ff
```

## Writing New Tests

### Test Naming Conventions

- Test files: `test_*.py`
- Test classes: `Test*`
- Test functions: `test_*`

### Good Test Practices

1. **One assertion per test** (when possible)
2. **Use descriptive names**: `test_binning_includes_error_columns` not `test_bin`
3. **Use fixtures** instead of setup/teardown
4. **Mock external dependencies** (plotting, file I/O)
5. **Document what you're testing** with docstrings

### Example Test Template

```python
def test_feature_works(sample_photometry_data):
    """Test that feature X works correctly.

    This test verifies that:
    - Feature X produces expected output
    - Error handling is correct
    - Edge cases are handled
    """
    from exop.module import Feature

    feature = Feature(sample_photometry_data)
    result = feature.do_something()

    assert result is not None
    assert len(result) == len(sample_photometry_data)
    assert 'required_column' in result.columns
```

## Continuous Integration

Tests can be run automatically with CI/CD tools:

### GitHub Actions Example

```yaml
name: Tests
on: [push, pull_request]
jobs:
  test:
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@v2
      - uses: actions/setup-python@v2
        with:
          python-version: '3.9'
      - run: pip install -r requirements.txt
      - run: pytest tests/ --cov=exop
```

## Coverage Goals

Target coverage for different modules:

| Module | Target |
|--------|--------|
| fits_io.py | 90%+ |
| photometry.py | 85%+ |
| analysis.py | 85%+ |
| cli.py | 80%+ |

Current coverage can be viewed in `htmlcov/index.html` after running:
```bash
pytest tests/ --cov=exop --cov-report=html
```

## Resources

- [pytest Documentation](https://docs.pytest.org/)
- [pytest-cov Documentation](https://pytest-cov.readthedocs.io/)
- [pytest-mock Documentation](https://github.com/pytest-dev/pytest-mock)
- [Testing Best Practices](https://docs.python-guide.org/writing/tests/)
