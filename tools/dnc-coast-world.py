#!/usr/bin/env python3
"""Build a signed, resumable HD coastline atlas from one pinned OSM source.

Run on the data-production host, not on iOS or during IPA compilation.
Every block contains identical DNCC and plan-land geometry. No unknown
coverage is represented as sea. No network or private key in the repository.
"""
import argparse
import datetime
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import fiona
from shapely.geometry import box, shape

# Reuse the same encoder/auditor as the validated Balearic pack.
import importlib.util
def load(name):
    path = Path(__file__).resolve().with_name(name + ".py")
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

OSM = load("dnc-coast-from-osm")
PACK = load("dnc-coast-pack")
AUDIT = load("dnc-coast-audit")
BLOCK = 4

def require(condition, message):
    if not condition:
        raise ValueError(message)

def blocks(bounds):
    w, s, e, n = bounds
    require(-180 <= w < e <= 180 and -85 <= s < n <= 85,
            "invalid atlas bounds; split antimeridian requests")
    # Fixed world grid, not a grid relative to the requested rectangle.
    for y in range(((s + 85)//BLOCK)*BLOCK - 85, n, BLOCK):
        for x in range(((w + 180)//BLOCK)*BLOCK - 180, e, BLOCK):
            yield (x, y, min(x+BLOCK, 180), min(y+BLOCK, 85))

def openssl(*args):
    subprocess.run(["openssl", *map(str, args)], check=True,
                   stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL)

def verify_signature(directory, public_key):
    signature = directory/"coast-manifest.ed25519"
    require(signature.is_file() and not signature.is_symlink() and
            signature.stat().st_size == 64, "invalid Ed25519 signature")
    openssl("pkeyutl", "-verify", "-pubin", "-inkey", public_key,
            "-rawin", "-in", directory/"coast-manifest.json",
            "-sigfile", signature)

def build(archive, expected_sha, date, coverage, coverage_sha,
          destination, signing_key, bounds):
    require(bool(re.fullmatch(r"[0-9a-f]{64}", expected_sha)), "invalid source SHA-256")
    require(bool(re.fullmatch(r"[0-9a-f]{64}", coverage_sha)), "invalid coverage SHA-256")
    require(datetime.date.fromisoformat(date).isoformat() == date, "invalid source date")
    require(archive.is_file() and not archive.is_symlink(), "invalid source archive")
    require(coverage.is_file() and not coverage.is_symlink(), "invalid coverage file")
    require(signing_key.is_file() and not signing_key.is_symlink(), "invalid signing key")
    require(not destination.is_symlink(), "unsafe atlas directory")
    destination.mkdir(parents=True, exist_ok=True)
    identity = f"OSM land-polygons-split-4326 / {date} / sha256:{expected_sha}"
    attribution = OSM.ATTRIBUTION
    with tempfile.TemporaryDirectory(prefix=".dnc-world-", dir=destination) as tmp:
        work = Path(tmp)
        local_archive, local_coverage = work/"source.zip", work/"coverage.json"
        shutil.copyfile(archive, local_archive)
        shutil.copyfile(coverage, local_coverage)
        require(OSM.sha256(local_archive) == expected_sha, "source SHA-256 mismatch")
        require(OSM.sha256(local_coverage) == coverage_sha, "coverage SHA-256 mismatch")
        region = PACK.check_polygonal(shape(json.loads(local_coverage.read_text())))
        public_key = work/"public.pem"
        openssl("pkey", "-in", signing_key, "-pubout", "-out", public_key)
        source = OSM.extract_source(local_archive, work)
        with fiona.open(source) as dataset:
            require(dataset.crs and dataset.crs.to_epsg() == 4326,
                    "source must be full-resolution WGS84")
        # A caller must explicitly attest coverage of every complete block.
        requested = list(blocks(bounds))
        require(all(region.covers(box(*b)) for b in requested),
                "approved source coverage does not contain every requested block")
        for b in requested:
            name = f"{b[0]}_{b[1]}"
            target = destination/name
            if target.exists() or target.is_symlink():
                require(target.is_dir() and not target.is_symlink(), "unsafe block")
                AUDIT.audit(target, b, identity, coverage_sha)
                verify_signature(target, public_key)
                print(f"REUSE {name}", flush=True)
                continue
            staged = work/"block"
            PACK.build(source, local_coverage, list(b), staged, identity, attribution)
            AUDIT.audit(staged, b, identity, coverage_sha)
            signature = staged/"coast-manifest.ed25519"
            openssl("pkeyutl", "-sign", "-inkey", signing_key, "-rawin",
                    "-in", staged/"coast-manifest.json", "-out", signature)
            verify_signature(staged, public_key)
            staged.rename(target)
            print(f"PUBLISHABLE {name}", flush=True)
    print("Blocks generated and audited; distribution and nautical validation are separate.")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("coverage", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--sha256", required=True)
    parser.add_argument("--coverage-sha256", required=True)
    parser.add_argument("--source-date", required=True)
    parser.add_argument("--signing-key", type=Path, required=True,
                        help="producer-only Ed25519 private key")
    parser.add_argument("--bounds", type=int, nargs=4,
                        default=[-180, -85, 180, 85], metavar=("W","S","E","N"))
    args = parser.parse_args()
    build(args.archive, args.sha256, args.source_date, args.coverage,
          args.coverage_sha256, args.destination, args.signing_key, args.bounds)

if __name__ == "__main__":
    main()
