#!/usr/bin/env python3
"""Audit competing sampled band extrema using fixed electron-count indexing.

Run without arguments to reproduce tables from the bundled frontier cache.
Use --repo PATH to rebuild the cache from canonical, declared band files only.
All reported energy differences compare states within one geometry; they do not
assume vacuum-level alignment between separate strain calculations.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
KTOL=1e-6
ETOL=1e-8

def write_csv(path,rows):
    with path.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

def endpoint_definitions(system):
    if system=='sheet':
        return {'Gamma':np.array([0.,0.,0.]),'X':np.array([.5,0.,0.]),
                'S':np.array([.5,.5,0.]),'Y':np.array([0.,.5,0.])}
    z=np.zeros(3);z[1 if system=='ribbons' else 2]=.5
    return {'Gamma':np.zeros(3),'Z':z}

def k_string(k):return ' '.join(f'{x:.7f}' for x in k)

def k_location(k,system):
    for name,point in endpoint_definitions(system).items():
        if np.linalg.norm(k-point)<KTOL:return name
    if system!='sheet':return 'interior:Gamma-Z'
    if abs(k[1])<KTOL:return 'interior:Gamma-X'
    if abs(k[0]-.5)<KTOL:return 'interior:X-S'
    if abs(k[1]-.5)<KTOL:return 'interior:S-Y'
    if abs(k[0])<KTOL:return 'interior:Y-Gamma'
    return 'unclassified'

def unique_locations(k,energies,value,system):
    selected=np.flatnonzero(abs(energies-value)<=ETOL)
    return ';'.join(dict.fromkeys(k_location(k[i],system) for i in selected))

def analyze(k,en,segments,source_rows,system,occupied,band_indices):
    vi=list(band_indices).index(occupied);ci=list(band_indices).index(occupied+1)
    v=en[:,vi];c=en[:,ci];iv=int(np.argmax(v));ic=int(np.argmin(c));im=int(np.argmin(c-v))
    vmax=float(v[iv]);cmin=float(c[ic]);signed=cmin-vmax;direct=float(c[im]-v[im])
    if signed < -ETOL:phase='sampled_band_overlap'
    elif abs(signed)<=ETOL:phase='sampled_zero_separation'
    elif abs(direct-signed)<=ETOL:phase='positive_direct_on_sampled_path'
    else:phase='positive_indirect_on_sampled_path'
    endpoint_data={}
    for name,point in endpoint_definitions(system).items():
        indices=np.flatnonzero(np.linalg.norm(k-point,axis=1)<KTOL)
        assert len(indices)>0,(system,name)
        endpoint_data[name]={'v':float(v[indices].max()),'c':float(c[indices].min()),
            'direct':float((c-v)[indices].min()),'repeats':len(indices),
            'v_spread':float(np.ptp(v[indices])),'c_spread':float(np.ptp(c[indices])),
            'k':point}
    gamma=endpoint_data['Gamma'];ends=[]
    for name,d in endpoint_data.items():
        ends.append(dict(endpoint=name,k_fractional=k_string(d['k']),
            valence_minus_path_VBM_eV=d['v']-vmax,conduction_minus_path_VBM_eV=d['c']-vmax,
            valence_minus_Gamma_valence_eV=d['v']-gamma['v'],
            conduction_minus_Gamma_conduction_eV=d['c']-gamma['c'],
            conduction_minus_Gamma_valence_eV=d['c']-gamma['v'],
            endpoint_direct_gap_eV=d['direct'],repeated_endpoint_samples=d['repeats'],
            repeated_valence_spread_eV=d['v_spread'],repeated_conduction_spread_eV=d['c_spread']))
    summary=dict(signed_path_gap_eV=signed,min_direct_gap_eV=direct,
        direct_minus_indirect_separation_eV=direct-signed,
        sampled_classification=phase,near_touching_abs_separation_le_0p01_eV=abs(signed)<=.01,
        vbm_location=k_location(k[iv],system),cbm_location=k_location(k[ic],system),
        vbm_tied_locations=unique_locations(k,v,vmax,system),
        cbm_tied_locations=unique_locations(k,c,cmin,system),
        vbm_k_fractional=k_string(k[iv]),cbm_k_fractional=k_string(k[ic]),
        vbm_segment=int(segments[iv]),cbm_segment=int(segments[ic]),
        vbm_source_row=int(source_rows[iv]),cbm_source_row=int(source_rows[ic]),
        min_direct_location=k_location(k[im],system),min_direct_k_fractional=k_string(k[im]),
        extrema_same_sample_k=bool(np.linalg.norm(k[iv]-k[ic])<KTOL),
        Gamma_direct_gap_eV=gamma['direct'],
        path_VBM_minus_Gamma_valence_eV=vmax-gamma['v'],
        path_CBM_minus_Gamma_conduction_eV=cmin-gamma['c'])
    segment_table=[];local_extrema=[]
    for segment in np.unique(segments):
        ids=np.flatnonzero(segments==segment);vs=v[ids];cs=c[ids]
        jv=int(ids[np.argmax(vs)]);jc=int(ids[np.argmin(cs)])
        segment_table.append(dict(segment=int(segment),
            start_label=k_location(k[ids[0]],system),end_label=k_location(k[ids[-1]],system),
            start_k_fractional=k_string(k[ids[0]]),end_k_fractional=k_string(k[ids[-1]]),
            valence_max_minus_path_VBM_eV=float(v[jv]-vmax),
            conduction_min_minus_path_VBM_eV=float(c[jc]-vmax),
            segment_signed_separation_eV=float(c[jc]-v[jv]),
            segment_min_direct_gap_eV=float((cs-vs).min()),
            valence_max_k_fractional=k_string(k[jv]),conduction_min_k_fractional=k_string(k[jc])))
        for frontier,values,kind in [('n',vs,'local_maximum'),('n+1',cs,'local_minimum')]:
            for j in range(1,len(ids)-1):
                neighbors=values[[j-1,j+1]]
                criterion=(np.all(values[j]>=neighbors-ETOL) and np.any(values[j]>neighbors+ETOL)) if frontier=='n' else (np.all(values[j]<=neighbors+ETOL) and np.any(values[j]<neighbors-ETOL))
                if not criterion:continue
                i=int(ids[j]);local_extrema.append(dict(frontier_band=frontier,kind=kind,segment=int(segment),
                    source_row=int(source_rows[i]),k_fractional=k_string(k[i]),location=k_location(k[i],system),
                    energy_minus_path_VBM_eV=float(values[j]-vmax),
                    energy_minus_same_band_global_extremum_eV=float(values[j]-(vmax if frontier=='n' else cmin))))
    return summary,ends,segment_table,local_extrema

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--repo',type=Path,help='Reimport exact canonical declared band files from this repository.')
    ap.add_argument('--canonical',type=Path,default=ROOT/'data'/'canonical_band_runs.csv')
    ap.add_argument('--output-dir',type=Path,default=ROOT/'data')
    args=ap.parse_args();out=args.output_dir;out.mkdir(parents=True,exist_ok=True)
    rows=list(csv.DictReader(args.canonical.open()))
    shape_path=ROOT/'data'/'shape_geometry.csv'
    flags={r['path']:r for r in csv.DictReader(shape_path.open())} if shape_path.exists() else {}
    cache_path=out/'band_competition_frontier.npz';manifest_path=out/'band_competition_manifest.json'
    if args.repo is None:
        assert cache_path.exists() and manifest_path.exists(),'First run requires --repo PATH to create the bundled cache.'
        archive=np.load(cache_path,allow_pickle=False)
        old_manifest=json.loads(manifest_path.read_text())
        old_entries={r['path']:r for r in old_manifest['runs']}
    cache={};manifest=[];summary_rows=[];endpoint_rows=[];segment_rows=[];local_rows=[]
    max_e_error=0.;max_gauge_error=0.;max_duplicate_spread=0.;stale_files=0
    for rix,row in enumerate(rows):
        key=f'r{rix:03d}';n=int(row['occupied_bands']);start=n-3;stop=n+3
        band_indices=list(range(start+1,stop+1));nfrontier=len(band_indices)
        if args.repo is not None:
            blocks=[];segment_ids=[];source_rows=[];sources=[];combined=hashlib.sha256()
            count=int(row['declared_band_segments'])
            # The canonical audit has already recovered the executed path directives.
            # FHI-aims numbers spin-1 segments consecutively; do not glob stale files.
            for segment in range(1,count+1):
                name=f'band1{segment:03d}.out';path=args.repo/row['path']/name
                text=path.read_text();combined.update(text.encode())
                usecols=[0,1,2,3]+[4+2*b for b in range(start,stop)]+[5+2*b for b in range(start,stop)]
                a=np.atleast_2d(np.loadtxt(io.StringIO(text),usecols=usecols))
                blocks.append(a);segment_ids.extend([segment]*len(a));source_rows.extend(a[:,0].astype(int))
                sources.append({'file':name,'sha256':hashlib.sha256(text.encode()).hexdigest(),
                    'samples':len(a),'start_k_fractional':a[0,1:4].tolist(),'end_k_fractional':a[-1,1:4].tolist()})
            assert combined.hexdigest()==row['band_sha256'],('source hash mismatch',row['path'])
            a=np.concatenate(blocks);k=a[:,1:4];occ=a[:,4:4+nfrontier];en=a[:,4+nfrontier:]
            segments=np.asarray(segment_ids,dtype=np.int16);source_rows=np.asarray(source_rows,dtype=np.int32)
            assert len(k)==int(row['k_samples'])
            entry=dict(key=key,path=row['path'],band_indices_one_based=band_indices,
                canonical_band_sha256=row['band_sha256'],declared_band_segments=count,
                band_directive_source=row['band_directive_source'],excluded_stale_band_files=row['excluded_stale_band_files'],
                sources=sources)
        else:
            entry=dict(old_entries[row['path']]);oldkey=entry['key']
            k=archive[oldkey+'_k'];en=archive[oldkey+'_energy_eV'];occ=archive[oldkey+'_occupation']
            segments=archive[oldkey+'_segment'];source_rows=archive[oldkey+'_source_row']
            assert entry['canonical_band_sha256']==row['band_sha256']
            band_indices=entry['band_indices_one_based'];entry['key']=key
        for suffix,array in [('k',k),('energy_eV',en),('occupation',occ),('segment',segments),('source_row',source_rows)]:
            cache[key+'_'+suffix]=array
        metadata={x:row[x] for x in ['path','system','orientation','mode','magnitude_pct','signed_strain_pct','actual_strain_pct']}
        for flag in ('precursor_geometry_provisional','reference_geometry_provisional'):
            metadata[flag]=flags.get(row['path'],{}).get(flag,'')
        metadata['cache_key']=key
        summaries,endpoints,segtab,loctab=analyze(k,en,segments,source_rows,row['system'],n,band_indices)
        for name in ('signed_path_gap_eV','min_direct_gap_eV'):
            error=abs(summaries[name]-float(row[name]));max_e_error=max(max_e_error,error)
            assert error<ETOL,(row['path'],name,error)
        reconstructed=summaries['Gamma_direct_gap_eV']-summaries['path_VBM_minus_Gamma_valence_eV']+summaries['path_CBM_minus_Gamma_conduction_eV']
        assert abs(reconstructed-summaries['signed_path_gap_eV'])<1e-12
        assert summaries['vbm_k_fractional']==row['vbm_k'] and summaries['cbm_k_fractional']==row['cbm_k']
        shifted=analyze(k,en+17.123456789,segments,source_rows,row['system'],n,band_indices)
        for original,shift in zip([summaries]+endpoints+segtab+loctab,[shifted[0]]+shifted[1]+shifted[2]+shifted[3]):
            for name,value in original.items():
                if name.endswith('_eV'):
                    error=abs(value-shift[name]);max_gauge_error=max(max_gauge_error,error)
                    assert error<1e-11
        for ep in endpoints:max_duplicate_spread=max(max_duplicate_spread,ep['repeated_valence_spread_eV'],ep['repeated_conduction_spread_eV'])
        stale_files+=len([x for x in row['excluded_stale_band_files'].split(';') if x])
        summary_rows.append(dict(metadata,**summaries))
        endpoint_rows.extend(dict(metadata,**x) for x in endpoints)
        segment_rows.extend(dict(metadata,**x) for x in segtab)
        local_rows.extend(dict(metadata,**x) for x in loctab)
        manifest.append(entry)
    # Preserve float64 source precision; no interpolation, smoothing or energy rounding.
    np.savez_compressed(cache_path,**cache)
    write_csv(out/'band_competition_summary.csv',summary_rows)
    write_csv(out/'band_competition_endpoints.csv',endpoint_rows)
    write_csv(out/'band_competition_segments.csv',segment_rows)
    write_csv(out/'band_competition_local_extrema.csv',local_rows)
    switches=[]
    groups=sorted(set((r['system'],r['orientation'],r['mode']) for r in summary_rows))
    for group in groups:
        group_rows=sorted([r for r in summary_rows if (r['system'],r['orientation'],r['mode'])==group],key=lambda r:float(r['magnitude_pct']))
        for previous,current in zip(group_rows,group_rows[1:]):
            changed=[key for key in ('vbm_location','cbm_location','sampled_classification','min_direct_location') if previous[key]!=current[key]]
            if not changed:continue
            switches.append(dict(system=group[0],orientation=group[1],mode=group[2],
                previous_magnitude_pct=previous['magnitude_pct'],current_magnitude_pct=current['magnitude_pct'],
                previous_actual_strain_pct=previous['actual_strain_pct'],current_actual_strain_pct=current['actual_strain_pct'],
                changes=';'.join(changed),previous_vbm_location=previous['vbm_location'],current_vbm_location=current['vbm_location'],
                previous_cbm_location=previous['cbm_location'],current_cbm_location=current['cbm_location'],
                previous_classification=previous['sampled_classification'],current_classification=current['sampled_classification'],
                previous_signed_separation_eV=previous['signed_path_gap_eV'],current_signed_separation_eV=current['signed_path_gap_eV'],
                reference_geometry_provisional=current['reference_geometry_provisional'],
                resolution='bracketed by adjacent archived samples; no interpolated critical strain'))
    write_csv(out/'band_competition_switches.csv',switches)
    info={'scope':'Fixed electron-count frontier bands n and n+1 on the exact archived declared paths; cache contains n-2 through n+3.',
      'canonical_source':args.canonical.name,'canonical_sha256':hashlib.sha256(args.canonical.read_bytes()).hexdigest(),
      'definitions':{
        'indexing':'Neutral, non-spin-polarized all-electron systems: n=Ne/2. Band n is tracked as the valence frontier and n+1 as the conduction frontier even in overlapping partially occupied systems.',
        'one_dimensional_Z':'Generic axial Brillouin-zone endpoint k_axial=0.5, with other reduced components zero. It is y-directed in ribbon input cells and z-directed in tube input cells, regardless of historical plotting labels.',
        'energy_gauge':'All table energy quantities are within-geometry differences. No absolute band alignment, cross-geometry Fermi-reference shift or deformation potential is inferred. Cached raw energies preserve source values, originally referenced to each run Fermi energy.',
        'endpoint_labels':'Endpoint labels identify sampled k positions; calling an endpoint a competing valley does not assert that it is a local minimum.',
        'same_k':'Reduced k coordinates match within 1e-6; no continuum interpolation is used.',
        'sampled_classification':'Negative signed separation is overlap. Positive separation is sampled-direct only when the minimum same-k separation equals the global sampled separation within1e-8eV, otherwise sampled-indirect. Near-zero flags use an explicit0.01eV descriptive threshold, not an uncertainty model.',
        'ties':'Extrema values tied within1e-8eV retain all endpoint/segment location labels. Primary k matches the first extremum in canonical segment order.',
        'local_extrema':'Interior sampled maxima of band n and minima of band n+1 relative to adjacent points on the same segment. No parabola fit, valley tracking by wavefunction overlap, orbital identity or effective mass is inferred.',
        'repeated_endpoints':'Repeated copies of the same path vertex are checked. Endpoint valence takes their maximum and conduction their minimum; any spread is recorded.',
        'decomposition':'Delta_path = Delta_Gamma - [max_k E_n(k)-E_n(Gamma)] + [min_k E_(n+1)(k)-E_(n+1)(Gamma)]. Every term is a within-geometry energy difference; this identity is checked for all252 states.',
        'geometric_flags':'Precursor and reference provisional flags are inherited from shape_geometry.csv; all final SCF runs converge.'},
      'validation':{'runs':len(rows),'max_canonical_energy_error_eV':max_e_error,
        'canonical_vbm_cbm_k_match_all':True,'gauge_shift_test_all_runs':True,
        'Gamma_reference_decomposition_identity_all_runs':True,
        'max_gauge_shift_difference_eV':max_gauge_error,'max_repeated_endpoint_spread_eV':max_duplicate_spread,
        'undeclared_stale_files_excluded':stale_files,'cache_size_bytes':cache_path.stat().st_size},
      'runs':manifest}
    manifest_path.write_text(json.dumps(info,indent=2)+'\n')
    print(json.dumps(info['validation'],indent=2))
    for system,orientation,mode,low in [('sheet','x','strain',7),('ribbons','armchair','strain',5),('ribbons','zigzag','compression',4)]:
        selected=sorted([r for r in summary_rows if (r['system'],r['orientation'],r['mode'])==(system,orientation,mode) and low<=float(r['magnitude_pct'])<=14],key=lambda r:float(r['magnitude_pct']))
        print(system,orientation,mode)
        for r in selected:print(r['magnitude_pct'],r['signed_path_gap_eV'],r['vbm_location'],r['cbm_location'],r['Gamma_direct_gap_eV'],r['sampled_classification'])

if __name__=='__main__':main()
