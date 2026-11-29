# SR-SPI

MATLAB code and experimental data for super-resolution single-pixel imaging. The following guide lists the datasets used in the manuscript figures and table.

## Data for each figure and table

| Figure / table | Data location | Contents |
| --- | --- | --- |
| Fig. 3 | [SR_data_11lp_mm](SR_data_11lp_mm/) | `240deg_4over3pi_1.mat` and `240deg_4over3pi_2.mat`: the original two-channel measurements used in this figure. |
| Fig. 4 | [SR_data_11lp_mm](SR_data_11lp_mm/) | Structured-illumination measurements and the associated spectra. |
| Fig. 5 | [SR_data_11lp_mm](SR_data_11lp_mm/) | Structured-illumination measurements and `1.mat`-`9.mat` for super-resolution reconstruction. `Random_SPI_1.mat` and `Random_SPI_2.mat` provide the measurements without super-resolution. |
| Fig. 6 | [SR_data_11lp_mm](SR_data_11lp_mm/) | `Fourier_SPI_1.mat`, `Fourier_SPI_2.mat`, `STEP_1.mat`, and `STEP_2.mat`: measurements for the Fourier SPI and STEP comparisons. |
| Fig. 7 and Table 1 | [Other_Target](Other_Target/) and [E_M_D_Figures](E_M_D_Figures/) | Original measurements and spectra for the E, M, and D targets are in `Other_Target/E`, `Other_Target/M`, and `Other_Target/D`. Reconstructed images from Fourier SPI, STEP, and the proposed method are in `E_M_D_Figures`. |
| Fig. A2 | [Scattering_Data/Pattern_32](Scattering_Data/Pattern_32/) | The designed illumination pattern and camera images recorded with and without scattering. |
| Fig. A3 | [Scattering_Data/SPI_Comparison](Scattering_Data/SPI_Comparison/) | Two-channel measurements under four conditions: no added scattering, scattering before the target, after the target, and in both paths. |
| Figs. C1 and C2 | [SR_data_11lp_mm](SR_data_11lp_mm/) | The same dataset used for Fig. 5, with analysis based on its reconstruction results. |

In the measurement filenames, `_1` and `_2` identify the two acquisition channels. The numbered files `1.mat`-`9.mat` contain spatial spectra for reconstruction, rather than raw measurement sequences. Further details are provided in the dataset folders.

Fig. 5(c), Fig. C1(e), and the second-row, third-column image in Fig. C2(a) show the same reconstruction (λ = 5 × 10⁻⁴, ω = 2.5 pixels). This shared reference reconstruction is intentionally shown for different purposes: illustrating the super-resolution result, the final processing stage, and the reference case for parameter-sensitivity analysis, respectively, rather than representing three independent results.

## MATLAB scripts

| Script | Purpose |
| --- | --- |
| `SPI_Exp_Analysis.m` | Analyze experimental signals, decode the image, and display its spectrum. |
| `SPI_SR_Reconstruction.m` | Super-resolution reconstruction from the nine measured spectra. |
| `SPI_Pattern_Scattering_Analysis.m` | Analyze the recorded illumination-pattern images under scattering. |
| `SPI_Scattering_Comparison.m` | Compare measurements and reconstructed images under different scattering conditions. |
| `SPI_PSF_TV_Sensitivity.m` | Examine sensitivity to the PSF width and TV regularization weight. |
| `SPI_PSF_TV_BM3D_Sensitivity.m` | Parameter-sensitivity analysis including SVD preprocessing and BM3D denoising. |
| `SR_STencoding_Simulation.m` | Simulate temporally encoded structured illumination and super-resolution reconstruction. |

`SPI_RL_TV.m` is a reconstruction helper function. `SPI_Encoding.mat` provides the experimental encoding order.

## Running the code

The MAT files are stored with Git LFS. After cloning the repository, retrieve the MATLAB data from the repository root:

```sh
git lfs install
git lfs pull --include="*.mat"
```

Use MATLAB with Image Processing Toolbox. Set the MATLAB current folder to the repository root, then run the script of interest, for example:

```matlab
SPI_Exp_Analysis
SPI_SR_Reconstruction
```

`SPI_SR_Reconstruction.m` and `SPI_PSF_TV_BM3D_Sensitivity.m` also require the external BM3D package, which is not included. Place it in a `BM3D` folder at the repository root or add it to the MATLAB path.

## Illumination patterns

The original temporally encoded illumination patterns and the 0-degree, zero-phase patterns are provided in [Illumination_Patterns](Illumination_Patterns/). See that folder's README for download and archive-restoration instructions. These large archives are not required to run the supplied MATLAB analysis scripts.
