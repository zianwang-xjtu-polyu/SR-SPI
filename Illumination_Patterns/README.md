# Illumination patterns

This folder contains the illumination patterns used in the experiments.

| Archive | Pattern set | Images |
| --- | --- | --- |
| `Random_SPI.zip` | Original temporally encoded illumination patterns. | 16,384 PNGs |
| `0deg_0pi.zip` | Illumination patterns at 0-degree orientation and 0 phase. | 16,384 PNGs |

Each archive is stored with Git LFS as nine parts, up to 512 MiB per part.
The PNG images and folder names inside the original archives are unchanged.

## Download

With Git LFS installed, run the following from the repository root:

```sh
git lfs install
git lfs pull --include="Illumination_Patterns/**"
```

Use Git LFS rather than GitHub's **Download ZIP** to download the pattern data.
The two datasets total about 8.23 GiB.

## Restore the ZIP archives

Requires Python 3.8 or later. From the repository root, run:

```sh
python Illumination_Patterns/restore_archives.py
```

The restored files are saved to `Illumination_Patterns/Restored_Archives/`.
Allow about 8.3 GiB of additional free space for both ZIP files.

To restore only the 0-degree, 0-phase patterns:

```sh
python Illumination_Patterns/restore_archives.py --archive 0deg_0pi.zip
```
