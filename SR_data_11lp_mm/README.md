# 11 lp/mm experimental data

Measurements and reconstruction data for the 11 lp/mm resolution target
(line-pair period: approximately 90.9 um).

## Files

| Files | Contents |
| --- | --- |
| `<orientation>deg_<phase>_<channel>.mat` (18 files) | Original two-channel measurements for nine structured-illumination settings: three orientations and three phases. Variable: `data`, `16384 x 1`. |
| `1.mat`-`9.mat` | Nine `64 x 64` spatial spectra for super-resolution reconstruction. Variable: `O_Image_FFT_shift`. These are spectra, not raw measurement sequences. |
| `Random_SPI_1.mat`, `Random_SPI_2.mat` | Previously supplied random-frequency SPI measurements without super-resolution. |
| `Fourier_SPI_1.mat`, `Fourier_SPI_2.mat` | Original two-channel Fourier single-pixel imaging (FSI) comparison measurements. Variable: `data`, `6146 x 1`. |
| `STEP_1.mat`, `STEP_2.mat` | Original two-channel STEP comparison measurements. Variable: `data`, `16384 x 1`. |
| `Imaging_Result_FSI.mat`, `Imaging_Result_STEP.mat` | FSI and STEP reconstructed images under the same scattering conditions, provided for direct visual comparison. Variable in each file: `restored_image2`, `224 x 224`. |

## Naming and data format

- Orientations: `0deg`, `120deg`, and `240deg`.
- Phases: `0pi`, `2over3pi`, and `4over3pi` denote 0, 2*pi/3, and 4*pi/3.
- Suffixes `_1` and `_2` identify acquisition channels 1 and 2.
- Raw sequences are double column vectors named `data`, with metadata such
  as `source_file` and `channel`.

## MATLAB examples

Load the measurements without super-resolution:

```matlab
ch1 = load('Random_SPI_1.mat');
ch2 = load('Random_SPI_2.mat');
I1 = ch1.data;
I2 = ch2.data;
```

View the supplied comparison images without rerunning reconstruction:

```matlab
fsi = load('Imaging_Result_FSI.mat');
step = load('Imaging_Result_STEP.mat');
figure;
subplot(1,2,1);
imagesc(fsi.restored_image2);
axis image off;
title('FSI');
subplot(1,2,2);
imagesc(step.restored_image2);
axis image off;
title('STEP');
colormap gray;
```

Run these examples with this folder as the MATLAB current folder, or supply
its path when loading the files. For super-resolution reconstruction from
`1.mat`-`9.mat`, run `SPI_SR_Reconstruction.m` from the parent folder.

## Parameter tuning

When using a different super-resolution dataset, fine-tune the post-processing enhancement parameters as needed to optimize reconstruction quality. The same parameter settings may not be optimal for all datasets.
