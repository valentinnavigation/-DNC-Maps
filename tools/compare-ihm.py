#!/usr/bin/env python3
"""Measure OSM versus IHM high-water coastline; diagnostic, never navigation approval."""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import zipfile

import fiona
import numpy as np
from pyproj import Transformer
from shapely.geometry import box, shape
from shapely.ops import transform, unary_union
from shapely.prepared import prep
from shapely.validation import make_valid, explain_validity
from collections import Counter, defaultdict
import math
from shapely.strtree import STRtree

BOUNDS=(0,38,5,41)
CANDIDATE_SHA='6175da6d442d9dae6dc18f79a51177f27b2bfece8b51f34c253f970e28fe329b'
PROJECT=Transformer.from_crs(4326,32631,always_xy=True).transform
UNPROJECT=Transformer.from_crs(32631,4326,always_xy=True).transform

def lines(g):
    if g.is_empty:
        return
    if g.geom_type in ('LineString','LinearRing'):
        if g.length>0: yield g
    elif g.geom_type in ('MultiLineString','GeometryCollection'):
        for sub in g.geoms: yield from lines(sub)
    else:
        raise ValueError('unexpected reference geometry: '+g.geom_type)

def points_and_stats(source,target,structure_tree=None,osm_land=None):
    # Weight by approximate coastline length rather than vertex density.
    tree=STRtree(target)
    result=[]
    cells=defaultdict(list)
    zones=defaultdict(list)
    outliers=defaultdict(Counter)
    samples=0
    for line in source:
        count=max(1,int(np.ceil(line.length/50)))
        samples+=count
        if samples>250000: raise ValueError('sample budget exceeded')
        pts=[line.interpolate(line.length*(i+0.5)/count) for i in range(count)]
        indices,dist=tree.query_nearest(pts,all_matches=False,return_distance=True)
        if len(dist)!=len(pts) or set(indices[0].tolist())!=set(range(len(pts))):
            raise ValueError('missing or duplicate nearest distances')
        result.extend(dist.tolist())
        for idx,distance in zip(indices[0],dist):
            if not np.isfinite(distance): raise ValueError('nonfinite distance')
            p=pts[int(idx)]
            lon,lat=UNPROJECT(p.x,p.y)
            cell=(math.floor(lon*10),math.floor(lat*10))
            cells[cell].append(float(distance))
            # Separate the archipelago from continental coverage without
            # dropping any point from the full regional comparison.
            zone=('baleares' if 1.1<=lon<=4.6 and 38.5<=lat<=40.25 else 'outside_baleares')
            zones[zone].append(float(distance))
            if distance>100 and structure_tree is not None and osm_land is not None:
                # A proximity label is not a causal explanation, or a hazard classification.
                nearest=structure_tree.nearest(p)
                structure_distance=p.distance(structure_tree.geometries[nearest])
                side='inside_osm_land' if osm_land.covers(p) else 'outside_osm_land'
                near='within_25m_of_structure' if structure_distance<=25 else 'farther_than_25m_from_structure'
                outliers[zone][side+'__'+near]+=1
    if not result: raise ValueError('empty comparison')
    d=np.array(result)
    regional=[]
    for (x,y),values in cells.items():
        a=np.array(values)
        regional.append({'bounds':[x/10,y/10,(x+1)/10,(y+1)/10],
                         'samples':len(a),'over_100m':int((a>100).sum()),
                         'over_500m':int((a>500).sum()),'max_m':round(float(a.max()),2),
                         'p95_m':round(float(np.quantile(a,.95)),2)})
    regional.sort(key=lambda c:(-c['over_100m'],-c['max_m'],c['bounds']))
    if sum(c['samples'] for c in regional)!=len(d) or sum(map(len,zones.values()))!=len(d):
        raise ValueError('regional sample count mismatch')
    def summarize(values):
        a=np.array(values)
        if not len(a):raise ValueError('missing regional samples')
        return {'samples':len(a),'p50_m':float(np.quantile(a,.5)),'p90_m':float(np.quantile(a,.9)),
                'p95_m':float(np.quantile(a,.95)),'p99_m':float(np.quantile(a,.99)),
                'max_m':float(a.max()),'over_50m':int((a>50).sum()),'over_100m':int((a>100).sum())}
    def island_cell(c):
        w,s,e,n=c['bounds']
        return w>=1.1 and e<=4.6 and s>=38.5 and n<=40.25
    by_zone={name:summarize(values) for name,values in zones.items()}
    if set(by_zone)!={'baleares','outside_baleares'}:raise ValueError('missing diagnostic zone')
    if structure_tree is not None:
        for zone,values in by_zone.items():
            if sum(outliers[zone].values())!=values['over_100m']:
                raise ValueError('outlier diagnostic accounting mismatch')
    return {'samples':len(d),'p50_m':float(np.quantile(d,.5)),'p90_m':float(np.quantile(d,.9)),
            'p95_m':float(np.quantile(d,.95)),'p99_m':float(np.quantile(d,.99)),
            'max_m':float(d.max()),'over_50m':int((d>50).sum()),'over_100m':int((d>100).sum()),
            'worst_cells':regional[:20],
            'cell_resolution_degrees':0.1,
            'baleares_envelope':[1.1,38.5,4.6,40.25],
            'zones':by_zone,
            'outlier_context_100m':{k:dict(v) for k,v in outliers.items()},
            'baleares_worst_cells':[c for c in regional if island_cell(c)][:15]}

def main(candidate,reference,report,structures):
    if hashlib.sha256(candidate.read_bytes()).hexdigest()!=CANDIDATE_SHA: raise ValueError('candidate digest mismatch')
    prefix='DNC-Coast-Baleares-candidate/plan-land/'
    with zipfile.ZipFile(candidate) as z:
        land=unary_union([shape(f['geometry']) for name in z.namelist() if name.startswith(prefix) and name.endswith('.geojson')
                          for f in json.loads(z.read(name))['features']])
    if not land.is_valid or land.is_empty: raise ValueError('invalid OSM union')
    # Clip after taking the boundary; suppress artificial outer tile-domain edges.
    interior=transform(PROJECT,box(*BOUNDS)).buffer(-2000)
    osm=list(lines(transform(PROJECT,land.boundary).intersection(interior)))
    ref=[]
    audit=Counter()
    issues=Counter()
    def linear_parts(g):
        if g.is_empty:
            return
        if g.geom_type in ('LineString','LinearRing'):
            if g.length>0: yield g
        elif g.geom_type in ('MultiLineString','GeometryCollection'):
            for sub in g.geoms: yield from linear_parts(sub)
        else:
            audit['non_linear_parts_excluded']+=1
    with fiona.open(reference) as ds:
        if not ds.crs: raise ValueError('missing reference CRS')
        convert=Transformer.from_crs(ds.crs,32631,always_xy=True).transform
        for feat in ds:
            audit['features_received']+=1
            if feat.geometry is None:
                audit['null_geometry']+=1
                continue
            g=transform(convert,shape(feat.geometry))
            if not g.is_valid:
                audit['invalid_geometry']+=1
                issues[explain_validity(g).split('[')[0]]+=1
                g=make_valid(g)
                if not g.is_valid: raise ValueError('unrepairable IHM geometry')
            parts=list(linear_parts(g))
            if not parts:
                audit['no_linear_geometry']+=1
                continue
            audit['linear_features']+=1
            for part in parts:
                ref.extend(linear_parts(part.intersection(interior)))
    if not ref or not osm: raise ValueError('empty geographic comparison')
    structures_audit=Counter()
    structure_geometries=[]
    with fiona.open(structures) as ds:
        if not ds.crs: raise ValueError('missing construction layer CRS')
        convert=Transformer.from_crs(ds.crs,32631,always_xy=True).transform
        for feat in ds:
            structures_audit['features_received']+=1
            if feat.geometry is None:
                structures_audit['null_geometry']+=1
                continue
            g=transform(convert,shape(feat.geometry))
            if not g.is_valid:
                structures_audit['invalid_geometry']+=1
                g=make_valid(g)
                if not g.is_valid: raise ValueError('unrepairable construction geometry')
            if g.is_empty:
                structures_audit['empty_geometry']+=1
                continue
            g=g.intersection(interior)
            if not g.is_empty:
                structure_geometries.append(g)
                structures_audit['features_in_study']+=1
    if not structure_geometries:raise ValueError('missing coastal construction reference')
    structure_tree=STRtree(structure_geometries)
    osm_land=prep(transform(PROJECT,land))
    a=sum(x.length for x in osm);b=sum(x.length for x in ref)
    if min(a,b)<100000: raise ValueError('implausibly short regional coverage')
    out={'status':'diagnostic only; no hydrographic or navigational approval',
         'candidate_sha256':CANDIDATE_SHA,'reference':'IHM WFS HY.PhysicalWaters.LandWaterBoundary',
         'reference_attribution':'Instituto Hidrografico de la Marina (IHM), Spain',
         'bounds':BOUNDS,'projection':'EPSG:32631','outer_edge_exclusion_m':2000,
         'sample_spacing_m':50,'osm_length_m':a,'ihm_length_m':b,
         'reference_geometry_audit':dict(audit),'reference_invalid_reasons':dict(issues),
         'construction_reference':'IHM WFS HY.PhysicalWaters.ManMadeObject',
         'construction_reference_audit':dict(structures_audit),
         'outlier_context_note':'Proximity to construction and OSM land membership are diagnostics only, not causation or navigation approval.',
         'osm_to_ihm':points_and_stats(osm,ref),'ihm_to_osm':points_and_stats(ref,osm,structure_tree,osm_land)}
    report.write_text(json.dumps(out,indent=2)+'\n')
    print(report.read_text())

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('candidate',type=Path);p.add_argument('reference',type=Path);p.add_argument('report',type=Path)
    p.add_argument('--structures',required=True,type=Path)
    a=p.parse_args();main(a.candidate,a.reference,a.report,a.structures)
