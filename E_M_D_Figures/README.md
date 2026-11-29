# E, M, and D reconstruction images

This folder contains reconstructed images of the **E**, **M**, and **D**
targets obtained with three methods: Fourier single-pixel imaging (FSI),
STEP, and the proposed super-resolution method. The images are provided
for direct visual comparison without rerunning reconstruction.

| Target | FSI | STEP | Proposed super-resolution |
| --- | --- | --- | --- |
| E (Target 1) | `DS_FSI_Targe1.mat` | `DS_STEP_Targe1.mat` | `DS_Proposed_SR_Target1.mat` |
| M (Target 2) | `DS_FSI_Targe2.mat` | `DS_STEP_Targe2.mat` | `DS_Proposed_SR_Target2.mat` |
| D (Target 3) | `DS_FSI_Targe3.mat` | `DS_STEP_Targe3.mat` | `DS_Proposed_SR_Target3.mat` |

Each MAT file contains a `224 x 224` double image:

- FSI and STEP: `restored_image2`.
- Proposed super-resolution: `Or`.

Example (with this folder as the MATLAB current folder):

```matlab
result = load('DS_Proposed_SR_Target1.mat');
imagesc(result.Or);
axis image off;
colormap gray;
```
