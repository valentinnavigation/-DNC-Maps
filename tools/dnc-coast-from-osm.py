#!/usr/bin/env python3
"""Build and audit a regional DNC coast pair from a pinned, local OSM ZIP.
No network, no Apple SDK. Geometry is not hydrographic survey data.
"""
import argparse
import datetime
import hashlib
import importlib.util
import json
from pathlib import Path, PurePosixPath
import re
import shutil
import stat
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent
ATTRIBUTION = '© OpenStreetMap contributors · ODbL 1.0 · https://www.openstreetmap.org/copyright'
MAX_UNPACKED = 8 * 1024**3


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / (name + '.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def sha256(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def extract_source(archive, stage):
    """Extract only fixed shapefile components, with no arbitrary ZIP paths."""
    required = {'.shp', '.shx', '.dbf', '.prj'}
    optional = {'.cpg', '.qix'}
    files = {}
    with zipfile.ZipFile(archive) as z:
        if len(z.infolist()) > 128:
            raise ValueError('unexpected archive entry count')
        for item in z.infolist():
            name = PurePosixPath(item.filename)
            if name.stem != 'land_polygons' or name.suffix not in required | optional:
                continue
            if (name.is_absolute() or '..' in name.parts or '\\' in item.filename or
                    item.is_dir() or stat.S_ISLNK(item.external_attr >> 16) or
                    name.suffix in files or item.file_size <= 0):
                raise ValueError('invalid shapefile ZIP member')
            files[name.suffix] = item
        if not required <= files.keys() or len({PurePosixPath(i.filename).parent for i in files.values()}) != 1:
            raise ValueError('missing or mixed shapefile components')
        if sum(i.file_size for i in files.values()) > MAX_UNPACKED:
            raise ValueError('source extraction exceeds budget')
        for suffix, item in files.items():
            with z.open(item) as src, (stage / ('land_polygons' + suffix)).open('xb') as dst:
                shutil.copyfileobj(src, dst, 1024*1024)
    return stage / 'land_polygons.shp'


def build(archive, expected_sha, date, coverage, bounds, destination):
    if not re.fullmatch(r'[0-9a-f]{64}', expected_sha):
        raise ValueError('expected lowercase SHA-256 required')
    if datetime.date.fromisoformat(date).isoformat() != date:
        raise ValueError('source date must use YYYY-MM-DD')
    if destination.exists() or destination.is_symlink():
        raise FileExistsError(destination)
    # Copy to a private staging directory before verification, avoiding a
    # change of source between the digest check and extraction.
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.dnc-osm-', dir=destination.parent) as temp:
        stage = Path(temp)
        local = stage/'source.zip'
        shutil.copyfile(archive, local)
        if sha256(local) != expected_sha:
            raise ValueError('source ZIP SHA-256 mismatch')
        source = extract_source(local, stage)
        source_id = 'OSM land-polygons-split-4326 / '+date+' / sha256:'+expected_sha
        pack = stage/'pack'
        local_coverage = stage/'coverage.json'
        shutil.copyfile(coverage, local_coverage)
        load('dnc-coast-pack').build(source, local_coverage, bounds, pack, source_id, ATTRIBUTION)
        result = load('dnc-coast-audit').audit(pack, bounds, source_id, sha256(local_coverage))
        pack.rename(destination)
        return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive', type=Path, help='local full-resolution WGS84 split-land ZIP')
    p.add_argument('coverage', type=Path, help='independently approved complete coverage geometry')
    p.add_argument('destination', type=Path)
    p.add_argument('--sha256', required=True)
    p.add_argument('--source-date', required=True, help='verified dataset date, not download date')
    p.add_argument('--bounds', type=int, nargs=4, required=True)
    a = p.parse_args()
    try:
        print(json.dumps(build(a.archive, a.sha256, a.source_date, a.coverage, a.bounds, a.destination), indent=2))
    except (OSError, ValueError, KeyError, TypeError, zipfile.BadZipFile) as exc:
        p.exit(1, f'COAST BUILD FAIL: {exc}\n')


if __name__ == '__main__':
    main()
