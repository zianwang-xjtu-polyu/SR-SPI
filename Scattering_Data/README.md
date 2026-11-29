# Scattering data

This folder contains camera images of illumination patterns and single-pixel
measurements under different scattering conditions.

## Pattern_32: illumination-pattern images

| Files | Contents |
| --- | --- |
| `00032.png` | Designed illumination pattern, `768 x 768` pixels. |
| `32.jpg` | Camera image of the projected pattern without the scattering medium. |
| `32_1.jpg`-`32_4.jpg` | Camera images of the same pattern under scattering at four successive time points. |

The camera images are `1936 x 1216` pixels. The analysis script
`SPI_Pattern_Scattering_Analysis.m` in the repository root reads these images
and performs cropping, region selection, and temporal analysis.

## SPI_Comparison: single-pixel measurements

Each condition has two MAT files, with `_1` and `_2` identifying acquisition
channels 1 and 2.

| Condition | Files | Scattering location |
| --- | --- | --- |
| Free | `Free_1.mat`, `Free_2.mat` | No added scattering |
| Before | `Before_1.mat`, `Before_2.mat` | Illumination path, before the target |
| After | `After_1.mat`, `After_2.mat` | Detection path, after the target |
| Both | `Both_1.mat`, `Both_2.mat` | Both illumination and detection paths |

Each MAT file contains `data`, a `16384 x 1` double column vector of raw
measurements, together with acquisition metadata. These are measurement
sequences, not reconstructed images.

`SPI_Scattering_Comparison.m` in the repository root loads these MAT files,
uses `SPI_Encoding.mat` for decoding, and compares the four conditions.
