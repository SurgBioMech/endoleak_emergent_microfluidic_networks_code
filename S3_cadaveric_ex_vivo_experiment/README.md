# S3: Cadaveric Ex Vivo Experiment

**Supplementary Information S3 (Cadaveric Ex Vivo Experiment; Fig. 1B, Fig. 2B-II)**

A self-expanding stent was deployed in a cadaveric iliac artery (~25% oversizing)
in a pulsatile benchtop flow loop, and the endoleak channel between the stent and
the arterial wall was imaged with pulsed-wave Doppler ultrasound. This folder
covers the **data extraction and analysis** of S3.2: turning the Doppler tracing
into the representative experimental velocity waveform of Fig. 1B.

## What the script does

`experimental_waveform.py` reproduces the S3.2 procedure:

1. Three pump cycles of the pulsed-wave Doppler tracing were digitized from the
   ultrasound image with WebPlotDigitizer, giving `replicate_1/2/3.csv`
   (x_pixel, y_pixel).
2. `velocity.csv` provides the y-pixel to velocity (cm/s) calibration.
3. The script converts each trace to velocity, stretches each cycle onto a
   common evenly-spaced time grid, and averages the three point-by-point to
   produce a single representative waveform (mean +/- 1 SD).

The pixel y-axis runs top-down, so the script auto-detects and applies a flip so
higher velocity reads as a larger value.

> Calibration note: the digitized CSVs are read with a header row (the first row
> becomes column names), matching the original digitization workflow. For these
> headerless exports that drops the first row; it is preserved here so the result
> matches the published waveform exactly.

## Relationship to Fig. 1B

Fig. 1B overlays three velocity waveforms: this **experimental** trace (blue),
the **CFD** ensemble (black), and the **clinical / patient** Doppler trace
(red, S4). This folder contains only the self-contained experimental waveform;
the CFD and patient traces are produced from their own data.

## Inputs (in `data/`)

| File | Description |
|------|-------------|
| `replicate_1.csv`, `replicate_2.csv`, `replicate_3.csv` | Digitized Doppler traces over three pump cycles (x_pixel, y_pixel). |
| `velocity.csv` | y-pixel to velocity (cm/s) calibration points. |
| `image_for_data.png` | Source ultrasound spectral-Doppler image, for reference. |

## Dependencies

```
pip install numpy pandas matplotlib
```

## Usage

```
python experimental_waveform.py
```

## Outputs (generated)

| File | Description |
|------|-------------|
| `experimental_waveform_mean.csv` | `time_s, mean_velocity_cm_s, std_velocity_cm_s`. |
| `experimental_waveform.png` | The representative mean +/- SD waveform. |

The representative trace peaks near 2.3 cm/s in systole and relaxes to a ~1 cm/s
diastolic baseline.
