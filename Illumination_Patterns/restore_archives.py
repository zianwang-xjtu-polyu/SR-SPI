"""Restore the original ZIP archives from their byte-exact Git LFS parts.

Requires Python 3.8+ and the actual LFS files (not Git LFS pointer text).
"""
import argparse
import hashlib
import json
from pathlib import Path

BUFFER_BYTES = 8 * 1024 * 1024


def process_archive(root, archive, output_dir=None):
    output = None
    temporary = None
    original_hash = hashlib.sha256()
    original_size = 0
    destination = None
    if output_dir is not None:
        output_dir.mkdir(parents=True, exist_ok=True)
        destination = output_dir / archive['archive_name']
        if destination.exists():
            raise FileExistsError('Will not overwrite existing archive: ' + str(destination))
        temporary = destination.with_name(destination.name + '.partial')
        output = temporary.open('xb')
    try:
        for part in archive['parts']:
            path = root / part['path']
            if not path.is_file():
                raise FileNotFoundError('Missing part: ' + str(path))
            if path.stat().st_size != part['bytes']:
                raise ValueError('Wrong part size (run git lfs pull if this is a pointer): ' + str(path))
            part_hash = hashlib.sha256()
            part_size = 0
            with path.open('rb') as stream:
                while True:
                    block = stream.read(BUFFER_BYTES)
                    if not block:
                        break
                    part_hash.update(block)
                    original_hash.update(block)
                    part_size += len(block)
                    original_size += len(block)
                    if output is not None:
                        output.write(block)
            if part_size != part['bytes'] or part_hash.hexdigest() != part['sha256']:
                raise ValueError('Part SHA-256 mismatch: ' + str(path))
        if original_size != archive['original_bytes'] or original_hash.hexdigest() != archive['sha256']:
            raise ValueError('Restored archive SHA-256 mismatch: ' + archive['archive_name'])
        if output is not None:
            output.close()
            output = None
            # On Windows, rename fails rather than overwriting an existing file.
            if destination.exists():
                raise FileExistsError('Output appeared during restoration: ' + str(destination))
            temporary.rename(destination)
            temporary = None
    finally:
        if output is not None:
            output.close()
        # A partial output is deliberately retained on failure; no source part is modified.
    return destination


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify-only', action='store_true', help='Verify all parts and original ZIP hashes without writing ZIP files.')
    parser.add_argument('--archive', action='append', help='Restore only this archive name; may be repeated.')
    parser.add_argument('--output-dir', type=Path, help='Output directory; defaults to Restored_Archives beside this script.')
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    manifest = json.loads((root / 'manifest.json').read_text(encoding='utf-8'))
    if manifest.get('format_version') != 1:
        parser.error('Unsupported manifest format.')
    wanted = set(args.archive or [])
    archives = [a for a in manifest['archives'] if not wanted or a['archive_name'] in wanted]
    unknown = wanted.difference(a['archive_name'] for a in archives)
    if unknown:
        parser.error('Unknown archive name(s): ' + ', '.join(sorted(unknown)))
    out = None if args.verify_only else (args.output_dir or root / 'Restored_Archives')
    for archive in archives:
        destination = process_archive(root, archive, out)
        print(('VERIFIED: ' if destination is None else 'RESTORED: ') + archive['archive_name'], flush=True)
        print('SHA-256: ' + archive['sha256'], flush=True)
        if destination is not None:
            print('Output: ' + str(destination), flush=True)


if __name__ == '__main__':
    main()
