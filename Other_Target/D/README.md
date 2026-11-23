# Target D experimental data

This folder contains 31 MAT files for the letter-shaped target **D**.

## Files

| Files | Contents | Main variable and size |
| --- | --- | --- |
| `<direction>deg_<phase>_<channel>.mat` (18 files) | Two-channel structured-illumination measurements for three directions and three phases. | `data`, `16384 x 1`, double |
| `1.mat`-`9.mat` | Nine spatial spectra for spectral separation and super-resolution reconstruction. | `O_Image_FFT_shift`, `64 x 64`, complex double |
| `Fourier_SPI_1.mat`, `Fourier_SPI_2.mat` | Fourier single-pixel imaging (FSI) comparison measurements. | `data`, `6146 x 1`, double |
| `STEP_1.mat`, `STEP_2.mat` | STEP comparison measurements. | `data`, `16384 x 1`, double |

The measurement files contain raw sequences, not reconstructed images.
Additional fields record acquisition settings and provenance.

## Naming and spectrum order

- Directions: `0deg`, `120deg`, and `240deg`.
- Phases: `0pi`, `2over3pi`, and `4over3pi` denote 0, 2*pi/3, and 4*pi/3.
- Channel suffixes: `_1` and `_2`.

| Spectrum files | Direction | Phase order |
| --- | --- | --- |
| `1.mat`, `2.mat`, `3.mat` | 0 deg | 0, 2*pi/3, 4*pi/3 |
| `4.mat`, `5.mat`, `6.mat` | 120 deg | 0, 2*pi/3, 4*pi/3 |
| `7.mat`, `8.mat`, `9.mat` | 240 deg | 0, 2*pi/3, 4*pi/3 |

## MATLAB example

```matlab
measurement = load('0deg_0pi_1.mat');
sequence = measurement.data;
spectrum = load('1.mat');
O_Image_FFT_shift = spectrum.O_Image_FFT_shift;
```

For super-resolution reconstruction, set `dataDirectory` in
`SPI_SR_Reconstruction.m` to this target folder. Ready-to-view FSI, STEP,
and proposed-method reconstruction images are provided in `E_M_D_Figures`
in the repository root.
