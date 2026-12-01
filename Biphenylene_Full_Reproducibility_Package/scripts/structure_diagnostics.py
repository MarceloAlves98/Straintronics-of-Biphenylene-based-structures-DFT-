#!/usr/bin/env python3
"""Geometric diagnostics only: distance cutoff does not establish chemical bonding."""
from pathlib import Path
import json,csv,argparse
import numpy as np
p=argparse.ArgumentParser();p.add_argument('repo',type=Path);p.add_argument('--analysis',type=Path,default=Path(__file__).resolve().parent);a=p.parse_args()
rs=json.loads((a.analysis/'band_runs.json').read_text());out=[]
for r in rs:
 if not r.get('canonical'):continue
 ls=(a.repo/r['path']/'geometry.in').read_text().splitlines();lat=np.array([list(map(float,x.split()[1:4])) for x in ls if x.strip().startswith('lattice_vector')]);ats=[x.split() for x in ls if x.strip().startswith(('atom ','atom_frac '))];coords=np.array([list(map(float,x[1:4])) for x in ats if x[4]=='C']);coords=coords@lat if ats[0][0]=='atom_frac' else coords
 f=coords@np.linalg.inv(lat);df=f[:,None]-f[None,:];df-=np.round(df);dist=np.linalg.norm(df@lat,axis=-1);np.fill_diagonal(dist,np.inf);deg=(dist<1.85).sum(1)
 o={k:r[k] for k in ['path','system','orientation','mode','magnitude_pct','actual_strain_pct','signed_path_gap_eV']};o.update(cc_min_A=float(dist.min()),max_third_C_neighbor_A=float(np.sort(dist,axis=1)[:,2].max()),nC_degree2_cutoff1p85A=int(np.sum(deg==2)),nC_degree3_cutoff1p85A=int(np.sum(deg==3)),nC_degree4_cutoff1p85A=int(np.sum(deg==4)))
 for i in range(3):o[f'carbon_span_{"xyz"[i]}_A']=float(np.ptp(coords[:,i]))
 out.append(o)
with (a.analysis/'structure_diagnostics.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
