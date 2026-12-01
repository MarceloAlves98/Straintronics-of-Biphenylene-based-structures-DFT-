#!/usr/bin/env python3
"""Pair path-extremum competition with disjoint Mulliken site populations.

Uses audited CSVs, not interpolated eigenvalues or inferred orbital identities.
Run from any directory after analyze_band_competition.py and
analyze_frontier_mulliken.py. Negative signed populations are never clipped.
"""
from pathlib import Path
import io
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
NAVY, TEAL, ORANGE, GRAY = '#12263F', '#087F8C', '#C16C31', '#526277'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,
    'axes.spines.top':False,'axes.spines.right':False,
    'pdf.fonttype':42,'ps.fonttype':42})
B = pd.read_csv(ROOT/'data/band_competition_summary.csv')
M = pd.read_csv(ROOT/'data/mulliken_extrema.csv')
G = pd.read_csv(ROOT/'data/mulliken_group_geometry.csv')
SPECS = [('sheet','x','strain',9,'Sheet: x tension'),
         ('ribbons','armchair','strain',10,'Armchair ribbon: tension'),
         ('ribbons','zigzag','compression',7,'Zigzag ribbon: compression')]

def choose(frame, system, orientation, mode):
    return frame[(frame.system==system)&(frame.orientation==orientation)&(frame['mode']==mode)]

fig = plt.figure(figsize=(7.2,6.0))
gs = fig.add_gridspec(2,6,left=.09,right=.99,bottom=.21,top=.88,
    hspace=.66,wspace=.98,height_ratios=[1,1.12])
for c,(system,orientation,mode,peak,title) in enumerate(SPECS):
    ax = fig.add_subplot(gs[0,2*c:2*c+2])
    d = choose(B,system,orientation,mode)
    d = d[d.magnitude_pct<=14].sort_values('actual_strain_pct')
    x=d.actual_strain_pct
    ax.plot(x,d.Gamma_direct_gap_eV,'s-',color=GRAY,lw=1,ms=2.5)
    ax.plot(x,d.min_direct_gap_eV,'^-',color=TEAL,lw=1,ms=2.5)
    ax.plot(x,d.signed_path_gap_eV,'o-',color=NAVY,lw=1.2,ms=2.7)
    p=d[d.magnitude_pct==peak].iloc[0]
    ax.scatter([p.actual_strain_pct],[p.signed_path_gap_eV],marker='D',s=26,color=ORANGE,zorder=5)
    ax.axvline(p.actual_strain_pct,ls=':',color=ORANGE,lw=.7)
    ax.axhline(0,color='#A5AFB7',ls='--',lw=.7)
    ax.grid(axis='y',color='#EDF0F2',lw=.6)
    ax.set_title(title,fontsize=8.2,fontweight='bold',pad=9)
    ax.set_xlabel('Actual axial strain (%)',fontsize=8)
    ax.set_ylim([(-1.45,1.6),(-1.4,1),(-.56,.48)][c])
    ax.set_xticks([-15,-10,-5,0] if mode=='compression' else [0,5,10,14])
    if c==0: ax.set_ylabel('Band separation (eV)')
    ax.text(-.16,1.07,chr(97+c),transform=ax.transAxes,fontweight='bold',fontsize=10)
fig.legend(handles=[Line2D([],[],color=GRAY,marker='s',ms=3,label=r'Direct at $\Gamma$'),
                    Line2D([],[],color=TEAL,marker='^',ms=3,label='Minimum direct'),
                    Line2D([],[],color=NAVY,marker='o',ms=3,label='Signed path separation'),
                    Line2D([],[],color=ORANGE,marker='D',lw=0,ms=4,label='Gap maximum')],
           loc='upper center',bbox_to_anchor=(.53,.985),frameon=False,ncol=2,
           handlelength=1.5,columnspacing=1.8,fontsize=8)

classes=[
 [('C_degree3_r4x1_r6x1_r8x1','4–6–8'),('C_degree3_r4x0_r6x1_r8x2','6–8–8'),
  ('C_degree3_r4x1_r6x1_r8x0','4–6'),('C_degree2_r4x0_r6x1_r8x0','Edge')],
 [('C_degree3_r4x1_r6x1_r8x1','4–6–8'),('C_degree3_r4x0_r6x1_r8x2','6–8–8'),
  ('C_degree3_r4x0_r6x1_r8x1','6–8'),('C_degree2_r4x0_r6x1_r8x0','Edge')]]
rows=[]
for c,((system,orientation,mode,peak,title),cls) in enumerate(zip(SPECS[1:],classes)):
    ax=fig.add_subplot(gs[1,3*c:3*c+3])
    d=choose(M,system,orientation,mode)
    d=d[(d.magnitude_pct==peak)&(d.character_variant=='cluster1meV')].set_index('role')
    g=choose(G,system,orientation,mode)
    g=g[g.magnitude_pct==peak].set_index('siteclass')
    vb=np.array([d.loc['Z_n','siteclass_'+key] for key,_ in cls])*100
    cb=np.array([d.loc['Gamma_np1','siteclass_'+key] for key,_ in cls])*100
    baseline=np.array([g.loc[key,'fraction_of_C_atoms'] for key,_ in cls])*100
    x=np.arange(len(cls));width=.31
    ax.bar(x-width/2,vb,width,color=NAVY,label=r'Valence maximum ($Z$)')
    ax.bar(x+width/2,cb,width,color=TEAL,label=r'Conduction minimum ($\Gamma$)')
    ax.scatter(x,baseline,marker='D',s=24,facecolor='white',edgecolor=ORANGE,zorder=5,label='Fraction of carbon sites')
    labels=[label+'\n'+f'{g.loc[key,"unweighted_ecn_mean"]:.2f}' for key,label in cls]
    ax.set_xticks(x,labels);ax.set_ylim(0,102);ax.set_yticks([0,25,50,75,100])
    ax.set_title(title+'\n'+f'Gap maximum: {d.loc["Z_n","actual_strain_pct"]:+.2f}%',fontsize=8.3,fontweight='bold',pad=9)
    ax.set_xlabel('Site class / mean ECN',fontsize=8,labelpad=4)
    if c==0:ax.set_ylabel('State contribution / site fraction (%)')
    ax.grid(axis='y',color='#EDF0F2',lw=.6);ax.set_axisbelow(True)
    ax.text(-.10,1.08,chr(100+c),transform=ax.transAxes,fontweight='bold',fontsize=10)
    for j,(key,label) in enumerate(cls):
        rows.append(dict(model=orientation+'_ribbon',actual_strain_pct=d.loc['Z_n','actual_strain_pct'],
            siteclass=key,carbon_site_fraction_pct=baseline[j],mean_ECN=g.loc[key,'unweighted_ecn_mean'],
            valence_Z_contribution_pct=vb[j],conduction_Gamma_contribution_pct=cb[j]))
    handles,labels=ax.get_legend_handles_labels()
fig.legend(handles,labels,loc='lower center',bbox_to_anchor=(.54,.005),frameon=False,
           ncol=2,fontsize=8,handlelength=1.4,columnspacing=1.7)
for ext in ['pdf','png']:
    buf=io.BytesIO()
    fig.savefig(buf,format=ext,dpi=300,facecolor='white')
    target=ROOT/f'figures/frontier_character_v2.{ext}'
    tmp=target.with_suffix(target.suffix+'.tmp')
    with tmp.open('wb') as out:
        out.write(buf.getvalue());out.flush();os.fsync(out.fileno())
    tmp.replace(target)
plt.close(fig)
pd.DataFrame(rows).to_csv(ROOT/'data/frontier_character_selected.csv',index=False)
print('Created frontier_character figure and selected-class source table.')
