#!/usr/bin/env python3
from pathlib import Path
import pandas as pd
base=Path(__file__).resolve().parents[1]
x=pd.read_csv(base/'data/canonical_band_runs.csv')
out=[]
for kind,ori,title in [('sheet','x','Sheet: x loading'),('sheet','y','Sheet: y loading'),('nanotubes','armchair','Armchair nanotube'),('nanotubes','zigzag','Zigzag nanotube'),('ribbons','armchair','Armchair ribbon'),('ribbons','zigzag','Zigzag ribbon')]:
 out += [r'\clearpage',r'\begin{table}[ht]',r'\centering\small',r'\caption{\textbf{'+title+r'.} Complete signed sampled separations. Nominal magnitude is the directory label; the actual strains use the corresponding branch zero-input period. Negative separations mean overlap. The zero-label calculation is repeated in each branch as archived. A dagger marks an unverified precursor force convergence; an asterisk marks an unmatched relaxation endpoint.}',r'\begin{tabular}{rrrrr}',r'\toprule',r'Nominal & \multicolumn{2}{c}{Compression} & \multicolumn{2}{c}{Tension}\\',r'magnitude (\%) & Actual (\%) & $\Delta_{\mathcal K}$ (eV) & Actual (\%) & $\Delta_{\mathcal K}$ (eV)\\\midrule']
 for n in range(21):
  a=x[(x.system==kind)&(x.orientation==ori)&(x['mode']=='compression')&(x.magnitude_pct==n)].iloc[0]
  b=x[(x.system==kind)&(x.orientation==ori)&(x['mode']=='strain')&(x.magnitude_pct==n)].iloc[0]
  note=r'$^{\dagger}$' if kind=='ribbons' and ori=='zigzag' and n in [0,1,3,4] else ''
  if kind=='ribbons' and ori=='zigzag' and n==1:note=r'$^{\dagger *}$'
  out.append(f'{n} & {a.actual_strain_pct:.4f} & {a.signed_path_gap_eV:.5f} & {b.actual_strain_pct:.4f} & {b.signed_path_gap_eV:.5f}'+note+r'\\')
 out += [r'\bottomrule\end{tabular}',r'\end{table}']
(base/'data/full_sweep_tables.tex').write_text('\n'.join(out)+'\n')
