# Illumination pattern archives

This folder provides the two supplied illumination-pattern ZIP archives as
**byte-exact binary parts stored with Git LFS**. Splitting does not decompress,
recompress, rename, or modify any PNG inside the original archives.

| Original archive | Pattern set | PNG images | Binary parts |
| --- | --- | --- | --- |
| `Random_SPI.zip` | Original temporally encoded illumination patterns (without the 0-degree, 0-phase fringe modulation). | 16384 | 9 |
| `0deg_0pi.zip` | Illumination patterns for the 0-degree orientation and 0 phase structured-illumination setting. | 16384 | 9 |

Each archive contains 16,384 PNG images. Original ZIP-internal folder names are
preserved (`Proposed_i12` in `Random_SPI.zip`, and `0_0_i12_0375` in
`0deg_0pi.zip`); the internal folder names were not renamed.

## Why the ZIP archives are split

Each original ZIP is larger than 4 GiB. Each part is at most 512 MiB, below
the individual LFS-file limit. The ordered part names, byte sizes, SHA-256
checksums, and complete original ZIP checksums are recorded in `manifest.json`.
The `.part001`, `.part002`, ... files are binary segments, not standalone ZIPs.

## Download the actual parts

Install Git LFS before downloading these datasets. From the repository root:

```sh
git lfs install
git lfs pull --include="Illumination_Patterns/**"
```

Do not use the repository's ordinary ZIP download as a substitute for fetching
the LFS content: you need the actual binary parts, not small pointer files.
The two datasets together contain 8,834,226,849 original ZIP bytes (about
8.23 GiB). Downloading them consumes your GitHub LFS transfer allowance.

## Restore the original ZIP files

Requires Python 3.8 or later and only Python's standard library. From the
repository root, restore both archives with:

```sh
python Illumination_Patterns/restore_archives.py
```

This writes `Random_SPI.zip` and `0deg_0pi.zip` into
`Illumination_Patterns/Restored_Archives/`. It checks every part's SHA-256,
then verifies the concatenated ZIP's full SHA-256 before finalizing each file.
Existing outputs are never overwritten. Failed restorations retain a `.partial`
output so that no user file is silently deleted.

To restore just one archive:

```sh
python Illumination_Patterns/restore_archives.py --archive 0deg_0pi.zip
```

To verify all parts and the full ZIP checksums without creating ZIP files:

```sh
python Illumination_Patterns/restore_archives.py --verify-only
```

Restoring both ZIPs needs about 8.23 GiB of additional free disk space beyond
the downloaded parts. The local Git LFS object cache also occupies disk space.
The `Restored_Archives/` directory is ignored by Git to avoid accidentally
committing duplicate oversized ZIP files. The supplied ZIP files in the
original Downloads directories were not modified.

## Complete original ZIP SHA-256 checksums

- `Random_SPI.zip`: `622e7cd95880c7ff8205f25b098f264aa7ae3757fd05ec193e1af0e93e779a3b`
- `0deg_0pi.zip`: `4b5e5a48cfbefed7c7f91a86ee4fbacbea4239acaaacd9853959b06b84430a7e`
