#!/usr/bin/env python3
"""Build matching DNCC v1 and vector-plan land tiles from one complete source.
Offline packaging only. Coverage is an explicit supplier/operator assertion,
not inferred from an empty spatial query. No bathymetry is produced.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import struct
import tempfile

import fiona
from shapely.geometry import box, mapping, shape, Polygon
from shapely.ops import unary_union

SCALE = 10_000_000
MAX_BYTES = 8 * 1024 * 1024
MAX_PLAN_BYTES = 32 * 1024 * 1024
MAX_PACK_BYTES = 512 * 1024 * 1024
MAX_MANIFEST_BYTES = 128 * 1024


def polygons(geom):
    if geom.is_empty:
        return
    if geom.geom_type == "Polygon":
        yield geom
    elif geom.geom_type in ("MultiPolygon", "GeometryCollection"):
        for part in geom.geoms:
            yield from polygons(part)
    elif geom.geom_type not in ("Point", "MultiPoint", "LineString", "MultiLineString"):
        raise ValueError("unsupported clipping result")


def check_polygonal(geom):
    if geom.is_empty or not geom.is_valid or geom.geom_type not in ("Polygon", "MultiPolygon"):
        raise ValueError("invalid or non-polygonal input")
    if geom.has_z or not all(math.isfinite(v) for v in geom.bounds):
        raise ValueError("expected finite two-dimensional WGS84 geometry")
    west, south, east, north = geom.bounds
    if not (-180 <= west <= east <= 180 and -90 <= south <= north <= 90):
        raise ValueError("coordinates outside WGS84")
    return geom


def quant_ring(ring):
    points = []
    for x, y in ring.coords:
        p = (round(x * SCALE), round(y * SCALE))
        if not points or p != points[-1]:
            points.append(p)
    if not 4 <= len(points) <= 500_000 or points[0] != points[-1]:
        raise ValueError("ring collapsed or exceeds DNCC v1 bounds")
    return points


def encode_tile(x, y, clipped):
    result = []
    data = bytearray(struct.pack("<4sHHI4i", b"DNCC", 1, 0, 0,
                                 x*SCALE, y*SCALE, (x+1)*SCALE, (y+1)*SCALE))
    for poly in polygons(clipped):
        rings = [quant_ring(poly.exterior)] + [quant_ring(r) for r in poly.interiors]
        if len(rings) > 4096 or len(result) >= 4096:
            raise ValueError("too many rings or polygons; no simplification permitted")
        geo = Polygon([(a/SCALE, b/SCALE) for a, b in rings[0]],
                      holes=[[(a/SCALE, b/SCALE) for a, b in r] for r in rings[1:]])
        check_polygonal(geo)
        if not box(x, y, x+1, y+1).covers(geo):
            raise ValueError("quantized land outside tile")
        data += struct.pack("<I", len(rings))
        for role, ring in enumerate(rings):
            if len(data) + 5 + len(ring)*8 > MAX_BYTES:
                raise ValueError("DNCC tile exceeds 8 MiB; no lossy fallback")
            data += struct.pack("<BI", int(role != 0), len(ring))
            for point in ring:
                data += struct.pack("<ii", *point)
        result.append(geo)
    struct.pack_into("<I", data, 8, len(result))
    # The plan is exactly the same quantized polygons, not a second geometry.
    plan = {"type": "FeatureCollection", "features": [
        {"type": "Feature", "geometry": mapping(p), "properties": {}} for p in result]}
    return bytes(data), (json.dumps(plan, separators=(",", ":"), allow_nan=False)+"\n").encode()


def build(source, coverage_file, bounds, destination, source_id, attribution, layer=None):
    if len(bounds) != 4 or any(type(v) is not int for v in bounds):
        raise ValueError("four integer tile bounds required")
    west, south, east, north = bounds
    if not (-180 <= west < east <= 180 and -85 <= south < north <= 85):
        raise ValueError("integer tile bounds required; split dateline regions")
    if (east-west)*(north-south) > 128:
        raise ValueError("limit 128 one-degree tiles per pack")
    if source.suffix.lower() not in (".gpkg", ".geojson", ".json", ".shp"):
        raise ValueError("use full-resolution WGS84 GeoPackage, GeoJSON or Shapefile")
    if (not source_id.strip() or not attribution.strip() or
            len(source_id.encode("utf-8")) > 1024 or len(attribution.encode("utf-8")) > 2048):
        raise ValueError("source/version and attribution required within iOS manifest limits")
    raw_coverage = coverage_file.read_bytes()
    coverage = check_polygonal(shape(json.loads(raw_coverage)))
    if not coverage.covers(box(west, south, east, north)):
        raise ValueError("complete declared coverage required; never create unknown sea tiles")
    if destination.exists() or destination.is_symlink():
        raise FileExistsError(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=".dnc-coast-", dir=destination.parent))
    try:
        (stage/"coast").mkdir()
        (stage/"plan-land").mkdir()
        manifest = {"format": "DNC-COAST-PAIR-1", "source_id": source_id,
                    "attribution": attribution, "bounds": bounds, "scale": SCALE,
                    "coverage_sha256": hashlib.sha256(raw_coverage).hexdigest(),
                    "bathymetry": False, "tiles": {}}
        total_bytes = 0
        with fiona.open(source, layer=layer) as src:
            if not src.crs or src.crs.to_epsg() != 4326:
                raise ValueError("source must be EPSG:4326, lon/lat coordinates")
            for y in range(south, north):
                for x in range(west, east):
                    cell = box(x, y, x+1, y+1)
                    parts = []
                    for feature in src.filter(bbox=cell.bounds):
                        land = check_polygonal(shape(feature.geometry))
                        parts.extend(polygons(land.intersection(cell)))
                    merged = unary_union(parts)
                    if not merged.is_empty and not merged.is_valid:
                        raise ValueError("invalid clipped land union")
                    binary, vector = encode_tile(x, y, merged)
                    if len(vector) > MAX_PLAN_BYTES:
                        raise ValueError("plan tile exceeds iOS 32 MiB limit")
                    total_bytes += len(binary) + len(vector)
                    if total_bytes > MAX_PACK_BYTES:
                        raise ValueError("coast/plan pack exceeds iOS 512 MiB limit; split region")
                    key = f"{x}_{y}"
                    for name, blob in [(f"coast/{key}.dncc", binary), (f"plan-land/{key}.geojson", vector)]:
                        (stage/name).write_bytes(blob)
                        manifest["tiles"][name] = hashlib.sha256(blob).hexdigest()
        manifest_bytes = (json.dumps(manifest, indent=2)+"\n").encode("utf-8")
        if len(manifest_bytes) > MAX_MANIFEST_BYTES:
            raise ValueError("manifest exceeds iOS 128 KiB limit")
        (stage/"coast-manifest.json").write_bytes(manifest_bytes)
        stage.rename(destination)
    finally:
        if stage.exists():
            shutil.rmtree(stage)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("coverage", type=Path, help="explicit complete coverage Polygon/MultiPolygon GeoJSON geometry")
    p.add_argument("destination", type=Path)
    p.add_argument("--bounds", type=int, nargs=4, required=True, metavar=("W", "S", "E", "N"))
    p.add_argument("--source-id", required=True, help="authoritative dataset version and origin")
    p.add_argument("--attribution", required=True)
    p.add_argument("--layer")
    a = p.parse_args()
    build(a.source, a.coverage, a.bounds, a.destination, a.source_id, a.attribution, a.layer)


if __name__ == "__main__":
    main()
