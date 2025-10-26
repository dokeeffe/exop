# Background Gradient Handling in EXOP

## Overview

EXOP uses **photutils.background.Background2D** with **MedianBackground** estimation to handle sky backgrounds, including gradients and variable conditions commonly encountered in non-ideal observing locations.

## How Background Handling Works

### The Algorithm

1. **Divide image into boxes**: The image is divided into a grid of boxes (default: 50×50 pixels)
2. **Estimate background per box**: Each box's background is estimated using the median value
3. **Apply median filter**: A median filter (default: 3×3) is applied across box values
4. **Interpolate**: The result is interpolated to create a smooth 2D background map

### Why This Handles Gradients

- **Per-box estimation**: Each region is estimated independently, allowing it to adapt to local background variations
- **Median filter**: Smooths between box values, creating gradients that match sky variations
- **Interpolation**: Creates a continuous gradient across the entire image
- **Robust to outliers**: Median is resistant to stars and noise

## Customizing Background Estimation

### CLI Options

Both `exop photometry` and `exop differential` commands now support background customization:

```bash
--bg-box-size SIZE       # Background estimation box size (default: 50 pixels)
--bg-filter-size SIZE    # Median filter size for smoothing (default: 3)
```

### Parameters

#### `--bg-box-size` (default: 50)

Controls the size of each background estimation box in pixels.

**Smaller values (e.g., 20-30)**:
- Better for fine gradients
- Adapts more to local variations
- Slower computation
- Use when: You have fine sky gradients or cloud patterns

**Larger values (e.g., 80-100)**:
- Better for smooth skies
- Reduces noise in background estimate
- Faster computation
- Use when: Sky is relatively uniform

**Recommended range**: 30-100 pixels depending on gradient complexity

#### `--bg-filter-size` (default: 3)

Controls the median filter size applied to box estimates (must be odd).

**Smaller values (e.g., 1)**:
- Preserves box-to-box variations
- More responsive to local changes
- Use with smaller box sizes

**Larger values (e.g., 5-7)**:
- Smooths more between boxes
- Creates smoother gradients
- Use with larger box sizes

**Recommended range**: 1-5 (must be odd)

## Use Cases and Recommendations

### Case 1: Light Pollution Gradient (Typical Urban Observing)
```bash
exop differential data/*.fits --target-ra-dec "..." --auto \
  --bg-box-size 40 \
  --bg-filter-size 3
```
**Reasoning**: Moderate gradients from horizon, standard 3×3 filter works well

### Case 2: Passing Clouds / Variable Sky
```bash
exop differential data/*.fits --target-ra-dec "..." --auto \
  --bg-box-size 30 \
  --bg-filter-size 3
```
**Reasoning**: Smaller boxes adapt better to cloud structures. Note: clouds between exposures are handled naturally (each image gets its own background map)

### Case 3: Poor Urban Location with Strong Gradients
```bash
exop differential data/*.fits --target-ra-dec "..." --auto \
  --bg-box-size 25 \
  --bg-filter-size 1
```
**Reasoning**: Very fine-grained gradient handling, minimal smoothing

### Case 4: Good Dark Sky Site
```bash
exop differential data/*.fits --target-ra-dec "..." --auto \
  --bg-box-size 80 \
  --bg-filter-size 5
```
**Reasoning**: Large boxes because sky is smooth, heavy smoothing reduces noise

## How It Handles Clouds

EXOP handles transient clouds well because:

1. **Per-image background**: Each image gets its own background map
2. **Median-based**: Median is robust to outliers (stars, clouds)
3. **Local adaptation**: Box-by-box estimation adapts to local cloud presence
4. **Independent estimates**: Each exposure is processed independently

**Example**: If a cloud passes over the field between two exposures, each exposure gets appropriate background subtraction based on its own sky conditions.

## Differential Photometry & Backgrounds

The background estimation is particularly important for differential photometry because:

1. **Source detection**: Backgrounds are used to set detection thresholds
2. **Aperture subtraction**: Background counts are subtracted from aperture sums
3. **Comparison stars**: Same background removal is applied to all sources

This means **background gradients affect all sources equally**, so they largely cancel in differential photometry. However, accurate background estimation still improves:
- Source detection reliability
- Flux measurement accuracy
- Signal-to-noise ratio

## Advanced: Understanding Background2D Parameters

For advanced users, the underlying photutils.Background2D parameters are:

- **box_size**: Size of estimation boxes (default: 50)
- **filter_size**: Median filter kernel size (default: 3)
- **bkg_estimator**: MedianBackground (robust to outliers)
- **exclude_percentile**: Not currently used (could be customized)

## Troubleshooting

### Problem: Backgrounds seem too smooth/blocky
**Solution**: Reduce `--bg-box-size` to adapt better to local variations

### Problem: Background estimation is noisy
**Solution**: Increase `--bg-box-size` to smooth background, or increase `--bg-filter-size`

### Problem: Stars appear in background map
**Solution**: The median estimator should handle this, but try smaller box sizes if problematic

### Problem: Gradients not being followed
**Solution**: Reduce `--bg-box-size` and `--bg-filter-size` for finer gradient tracking

## Performance Impact

Background estimation time depends on box size:

- Default (50×50): ~96ms per image (133 images ≈ 12.7 seconds)
- Smaller boxes (30×30): ~150ms per image
- Larger boxes (80×80): ~70ms per image

With 133 images:
- Smaller boxes: ~20 seconds total
- Default: ~13 seconds total
- Larger boxes: ~9 seconds total

## Example: Optimizing for Your Location

If your observing location has:
- Strong light pollution gradient
- Passing clouds
- Variable conditions

Try this command:
```bash
exop differential data/*.fits --target-ra-dec "17:52:07,+37:32:46" \
  --auto \
  --optimize-n-stars \
  --optimize-per-image \
  --detrend-airmass \
  --detrend-seeing \
  --sigma-clip 3.0 \
  --bg-box-size 30 \
  --bg-filter-size 3 \
  --output curve.csv
```

This balances:
- Fine gradient handling (box_size=30)
- Standard smoothing (filter_size=3)
- All optimization features
- Robust outlier handling (sigma_clip=3.0)

## References

- **photutils Documentation**: https://photutils.readthedocs.io/en/latest/background.html
- **Background2D**: https://photutils.readthedocs.io/en/latest/api/photutils.background.Background2D.html
- **MedianBackground**: https://photutils.readthedocs.io/en/latest/api/photutils.background.MedianBackground.html
