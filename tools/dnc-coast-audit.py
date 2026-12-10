#!/usr/bin/env python3
"""Offline audit of a DNC paired coast pack. Integrity is not nautical safety."""
import argparse
import hashlib
import json
from pathlib import Path
import struct

from shapely.geometry import Polygon, box, shape

SCALE = 10_000_000


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_file(path, limit):
    require(path.is_file() and not path.is_symlink(), f"missing or unsafe file: {path}")
    with path.open('rb') as stream:
        data = stream.read(limit + 1)
    require(len(data) <= limit, f"file exceeds limit: {path}")
    return data


def digest(data):
    return hashlib.sha256(data).hexdigest()


def decode(data, x, y):
    pos = 0

    def take(fmt):
        nonlocal pos
        size = struct.calcsize(fmt)
        require(pos + size <= len(data), 'truncated DNCC')
        result = struct.unpack_from(fmt, data, pos)
        pos += size
        return result

    magic, version, flags, count, *bounds = take('<4sHHI4i')
    require((magic, version, flags) == (b'DNCC', 1, 0), 'invalid DNCC header')
    require(bounds == [x*SCALE, y*SCALE, (x+1)*SCALE, (y+1)*SCALE], 'wrong tile bounds')
    require(count <= 4096, 'polygon limit')
    result = []
    for _ in range(count):
        n, = take('<I')
        require(1 <= n <= 4096, 'ring limit')
        rings = []
        for i in range(n):
            role, length = take('<BI')
            require(role == int(i != 0) and 4 <= length <= 500_000, 'invalid ring')
            require(length*8 <= len(data)-pos, 'truncated vertices')
            ring = [take('<ii') for _ in range(length)]
            require(ring[0] == ring[-1] and all(a != b for a,b in zip(ring, ring[1:])), 'invalid ring closure')
            rings.append([(a/SCALE,b/SCALE) for a,b in ring])
        poly = Polygon(rings[0], rings[1:])
        require(poly.is_valid and not poly.is_empty and box(x,y,x+1,y+1).covers(poly), 'invalid DNCC polygon')
        result.append(poly)
    require(pos == len(data), 'trailing DNCC bytes')
    return result


def audit(root, bounds, source_id, coverage_sha):
    m = json.loads(read_file(root/'coast-manifest.json', 128*1024))
    require(m['format'] == 'DNC-COAST-PAIR-1' and m['scale'] == SCALE and m['bathymetry'] is False, 'invalid manifest format')
    require(m['source_id'] == source_id and 'test-only' not in source_id.lower() and bool(source_id.strip()), 'source identity mismatch or test fixture')
    require(bool(m['attribution'].strip()) and m['coverage_sha256'] == coverage_sha and len(coverage_sha) == 64 and all(c in '0123456789abcdef' for c in coverage_sha), 'invalid attribution or coverage digest')
    w,s,e,n = bounds
    require(-180 <= w < e <= 180 and -85 <= s < n <= 85 and (e-w)*(n-s) <= 128 and m['bounds'] == list(bounds), 'unexpected coverage bounds')
    expected = {f'{d}/{x}_{y}.{ext}' for x in range(w,e) for y in range(s,n) for d,ext in [('coast','dncc'),('plan-land','geojson')]}
    require(set(m['tiles']) == expected, 'missing or unexpected manifest tiles')
    for folder in ('coast','plan-land'):
        directory = root/folder
        require(directory.is_dir() and not directory.is_symlink(), 'unsafe tile directory')
        require({f'{folder}/{p.name}' for p in directory.iterdir()} == {p for p in expected if p.startswith(folder+'/')}, 'missing or unexpected on-disk tiles')
    total = polygons = 0
    for x in range(w,e):
        for y in range(s,n):
            a,b = f'coast/{x}_{y}.dncc',f'plan-land/{x}_{y}.geojson'
            raw,plan = read_file(root/a,8*1024*1024),read_file(root/b,32*1024*1024)
            total += len(raw)+len(plan)
            require(total <= 512*1024*1024, 'pack exceeds size budget')
            require(digest(raw)==m['tiles'][a] and digest(plan)==m['tiles'][b], f'hash mismatch: {x}_{y}')
            native = decode(raw,x,y)
            vector = json.loads(plan)
            require(vector['type']=='FeatureCollection' and len(vector['features'])==len(native), 'plan polygon count mismatch')
            for p,f in zip(native,vector['features']):
                q=shape(f['geometry'])
                require(f['type']=='Feature' and q.geom_type=='Polygon' and q.is_valid and not q.has_z and p.equals_exact(q,0), f'plan/DNCC vertex mismatch: {x}_{y}')
            polygons += len(native)
    return {'tile_pairs':len(expected)//2,'polygons':polygons,'bytes':total,'source_id':source_id,'status':'integrity PASS; geographic and nautical acceptance still required'}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('pack',type=Path)
    p.add_argument('--bounds',nargs=4,type=int,required=True)
    p.add_argument('--source-id',required=True)
    p.add_argument('--coverage-file',type=Path,required=True,help='independently approved original coverage geometry')
    a=p.parse_args()
    try:
        coverage=read_file(a.coverage_file,32*1024*1024)
        geom=shape(json.loads(coverage))
        require(geom.geom_type in ('Polygon','MultiPolygon') and geom.is_valid and not geom.has_z and geom.covers(box(*a.bounds)), 'approved coverage does not contain requested region')
        print(json.dumps(audit(a.pack,a.bounds,a.source_id,digest(coverage)),indent=2))
    except (ValueError,TypeError,KeyError,OSError,struct.error) as error:
        p.exit(1,f'AUDIT FAIL: {error}\n')


if __name__=='__main__':
    main()
