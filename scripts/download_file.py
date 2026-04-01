#!/usr/bin/env python3
import sys
import urllib.request
import shutil
import gzip
from pathlib import Path


def download(url: str, dest: Path, decompress: bool = True):
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    try:
        with urllib.request.urlopen(url) as r, open(tmp, 'wb') as out:
            shutil.copyfileobj(r, out)
        # If decompress requested, and source likely gzipped, write decompressed to dest
        if decompress and (str(url).endswith('.gz') or str(tmp).endswith('.gz')):
            with gzip.open(tmp, 'rb') as inp, open(dest, 'wb') as out:
                shutil.copyfileobj(inp, out)
            tmp.unlink(missing_ok=True)
        else:
            tmp.replace(dest)
    except Exception:
        if tmp.exists():
            tmp.unlink(missing_ok=True)
        raise


if __name__ == '__main__':
    if len(sys.argv) < 3:
        sys.stderr.write('Usage: download_file.py <url> <dest_path> [decompress:true|false]\n')
        sys.exit(1)
    url = sys.argv[1]
    dest = Path(sys.argv[2])
    decomp = True
    if len(sys.argv) >= 4:
        decomp = sys.argv[3].lower() in ('1', 'true', 'yes', 'y')
    download(url, dest, decomp)

