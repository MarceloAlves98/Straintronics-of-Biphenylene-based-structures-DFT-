#!/usr/bin/env python3
"""Audit archived FHI-aims bands without running electronic-structure calculations.

For spin-unpolarized neutral cells, n=N_e/2. The signed path gap is
min_k E_(n+1)(k)-max_k E_n(k). Negative values establish band overlap;
positive values establish only a gap on the archived k path, not a full-BZ gap.
Reads git HEAD files missing in an incomplete checkout. No source files modified.
"""
from pathlib import Path
import argparse, subprocess, json, re, io, csv, hashlib
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import numpy as np

Z={'H':1,'C':6}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('repo',type=Path);ap.add_argument('--out',type=Path,default=Path(__file__).resolve().parent);args=ap.parse_args()
    root=args.repo.resolve();args.out.mkdir(parents=True,exist_ok=True)
    files=subprocess.check_output(['git','ls-tree','-rz','--name-only','HEAD'],cwd=root).decode().split('\0');files=[f for f in files if f];fset=set(files)
    dirs=sorted({str(Path(p).parent) for p in files if Path(p).name=='band1001.out'})
    def read(p):
        if (root/p).exists():return (root/p).read_text(errors='replace')
        if p in fset:return subprocess.check_output(['git','show','HEAD:'+p],cwd=root).decode(errors='replace')
        return ''
    def extract(d):
        row={'path':d};ctrl=read(d+'/control.in');geo=read(d+'/geometry.in');aim=read(d+'/aims.out')
        tokens=[l.split('#')[0].split() for l in ctrl.splitlines()];opts={t[0]:' '.join(t[1:]) for t in tokens if t}
        atoms=[l.split() for l in geo.splitlines() if l.strip().startswith(('atom ','atom_frac '))]
        counts=Counter(a[4] for a in atoms);lats=np.array([list(map(float,l.split()[1:4])) for l in geo.splitlines() if l.strip().startswith('lattice_vector')])
        ne=sum(Z.get(k,0)*v for k,v in counts.items())-float(opts.get('charge','0'))
        row.update(natoms=len(atoms),nC=counts.get('C',0),nH=counts.get('H',0),electrons=ne,occupied_bands=int(ne/2),xc=opts.get('xc',''),spin=opts.get('spin','none'),k_grid=opts.get('k_grid',''),relax_geometry=opts.get('relax_geometry',''),normal_completion='Have a nice day.' in aim,scf_converged='Self-consistency cycle converged.' in aim,geometry_converged='Geometry optimization: Attempting to predict improved coordinates.' in aim and 'Present geometry is converged.' in aim)
        for i in range(3):row[f'lattice_{i+1}_A']=float(np.linalg.norm(lats[i])) if len(lats)>i else ''
        for key,pat in [('fermi_eV',r'Chemical potential \(Fermi level\):\s*([-+.\dEe]+)'),('scf_gap_eV',r'ESTIMATED overall HOMO-LUMO gap:\s*([-+.\dEe]+)'),('total_energy_eV',r'Total energy uncorrected\s*:\s*([-+.\dEe]+)'),('printed_path_gap_eV',r'"Band gap" of total set of bands:.*?Energy difference\s*:\s*([-+.\dEe]+)')]:
            m=re.findall(pat,aim,re.S if key=='printed_path_gap_eV' else 0);row[key]=float(m[-1]) if m else ''
        all_bands=sorted([p for p in files if str(Path(p).parent)==d and re.fullmatch(r'band\d{4}\.out',Path(p).name)])
        declared_current=[t for t in tokens if len(t)>2 and t[:2]==['output','band']]
        declared_executed=[['output','band']+m.split() for m in re.findall(r'^\s*output\s+band\s+([^\n#]+)',aim,re.M)]
        declared=declared_executed or declared_current
        row['band_directive_source']='aims.out echoed executed input' if declared_executed else 'control.in fallback'
        row['edited_control_metadata']=(declared_executed!=declared_current) if declared_executed else False
        bands=[d+f'/band1{i+1:03d}.out' for i in range(len(declared))]
        row['excluded_stale_band_files']=';'.join(str(Path(p).name) for p in all_bands if p not in bands)
        row['declared_band_segments']=len(declared)
        row['segment_validation_errors']=''
        if not bands:row['extraction_error']='no declared band paths';return row
        arrays=[];positions=[];hasher=hashlib.sha256()
        for b in bands:
            txt=read(b);hasher.update(txt.encode());a=np.loadtxt(io.StringIO(txt));a=np.atleast_2d(a)
            definition=declared[len(arrays)]
            start=np.array(list(map(float,definition[2:5])));end=np.array(list(map(float,definition[5:8])));nk=int(definition[8])
            if len(a)!=nk or not np.allclose(a[0,1:4],start,atol=1e-6) or not np.allclose(a[-1,1:4],end,atol=1e-6):row['segment_validation_errors']+=Path(b).name+';'
            arrays.append(a);positions.extend([(Path(b).name,int(i)) for i in a[:,0]])
        # No spin-resolved series occur in the canonical archived sweep. Refuse to merge if they do.
        if any(Path(b).name[4]!='1' for b in bands):row['extraction_error']='spin-resolved output requires separate handling';return row
        a=np.concatenate(arrays);occ=a[:,4::2];en=a[:,5::2];n=int(ne/2)
        row.update(band_files=len(bands),k_samples=len(a),n_states=en.shape[1],band_sha256=hasher.hexdigest())
        if ne%2 or n==0 or en.shape[1]<=n:row['extraction_error']='non-even electron count or insufficient states';return row
        v=en[:,n-1];c=en[:,n];iv=int(np.argmax(v));ic=int(np.argmin(c));idirect=int(np.argmin(c-v));signed=float(c[ic]-v[iv])
        row.update(signed_path_gap_eV=signed,path_gap_eV=max(0.,signed),overlap_eV=max(0.,-signed),min_direct_gap_eV=float((c-v)[idirect]),vbm_relative_Ef_eV=float(v[iv]),cbm_relative_Ef_eV=float(c[ic]),vbm_k=' '.join(f'{x:.7f}' for x in a[iv,1:4]),cbm_k=' '.join(f'{x:.7f}' for x in a[ic,1:4]),min_direct_k=' '.join(f'{x:.7f}' for x in a[idirect,1:4]),vbm_file=positions[iv][0],vbm_row=positions[iv][1],cbm_file=positions[ic][0],cbm_row=positions[ic][1],same_extrema_k=bool(np.linalg.norm(a[iv,1:4]-a[ic,1:4])<1e-6),fractional_occupations=int(np.sum((occ>1e-4)&(occ<2-1e-4))),min_filled_band_occupation=float(occ[:,n-1].min()),max_empty_band_occupation=float(occ[:,n].max()))
        can=re.fullmatch(r'AIMS-run/(?:((?:strain/Strain|compress/Compress)-[xy])|(nanotubes|ribbons)/(armchair|zigzag)/(strain|compression))/(\d+\.\d+)%/input_files_HSE06_(tight|inter)/input_files',d)
        row['canonical']=bool(can)
        if can:
            sheet,kind,chiral,mode,mag,basis=can.groups()
            if sheet:kind='sheet';chiral=sheet[-1];mode='strain' if sheet.startswith('strain') else 'compression'
            row.update(system=kind,orientation=chiral,mode=mode,magnitude_pct=float(mag),signed_strain_pct=float(mag)*(1 if mode=='strain' else -1),basis=basis)
            axial=(0 if chiral=='x' else 1) if kind=='sheet' else int(np.argmax([int(v) for v in opts['k_grid'].split()]))
            row['axial_lattice_index']=axial+1
            row['axial_lattice_A']=row[f'lattice_{axial+1}_A']
        else:row['canonical']=False
        return row
    def safe(d):
        try:return extract(d)
        except Exception as e:return {'path':d,'extraction_error':str(e)}
    with ThreadPoolExecutor(max_workers=4) as pool:rows=list(pool.map(safe,dirs))
    for r in rows:
        if r.get('canonical'):
            zero=next(z for z in rows if z.get('canonical') and z['system']==r['system'] and z['orientation']==r['orientation'] and z['mode']==r['mode'] and z['magnitude_pct']==0)
            r['baseline_axial_lattice_A']=zero['axial_lattice_A']
            r['actual_strain_pct']=100*(r['axial_lattice_A']/zero['axial_lattice_A']-1)
    keys=list(dict.fromkeys(k for r in rows for k in r))
    for name,data in [('all_band_runs.csv',rows),('canonical_band_runs.csv',[r for r in rows if r.get('canonical')])]:
        with (args.out/name).open('w') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(data)
    (args.out/'band_runs.json').write_text(json.dumps(rows,indent=2))
    print(f'Extracted {len(rows)} runs; canonical {sum(bool(r.get("canonical")) for r in rows)}; errors {[r for r in rows if "extraction_error" in r]}')
    for kind in ['sheet','nanotubes','ribbons']:
        for ori in (['x','y'] if kind=='sheet' else ['armchair','zigzag']):
            for mode in ['compression','strain']:
                rs=sorted([r for r in rows if r.get('canonical') and r['system']==kind and r['orientation']==ori and r['mode']==mode],key=lambda r:r['magnitude_pct'])
                print(kind,ori,mode,[(int(r['magnitude_pct']),round(r['signed_path_gap_eV'],5),r['normal_completion']) for r in rs])
if __name__=='__main__':main()
