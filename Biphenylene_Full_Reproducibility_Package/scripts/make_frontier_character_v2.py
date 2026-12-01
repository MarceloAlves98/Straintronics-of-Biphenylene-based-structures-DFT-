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
FRAME_WIDTH = 1.15
TICK_WIDTH = 1.05
TICK_LENGTH = 4.0
TICK_LABEL_SIZE = 8.5
TITLE_SIZE = 8.0
Y_LABEL_PAD = 1.5
EXPORT_DPI = 600
PANEL_GAP_X = 0.98
PANEL_GAP_Y = 0.66

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 9,
    'axes.spines.top': True, 'axes.spines.right': True,
    'axes.linewidth': FRAME_WIDTH, 'axes.labelpad': Y_LABEL_PAD,
    'xtick.major.width': TICK_WIDTH, 'ytick.major.width': TICK_WIDTH,
    'xtick.major.size': TICK_LENGTH, 'ytick.major.size': TICK_LENGTH,
    'xtick.labelsize': TICK_LABEL_SIZE, 'ytick.labelsize': TICK_LABEL_SIZE,
    'xtick.direction': 'in', 'ytick.direction': 'in',
    'pdf.fonttype': 42, 'ps.fonttype': 42,
})

def style_axes(fig):
    for ax in fig.axes:
        if not ax.axison:
            continue
        ax.set_facecolor('white')
        ax.grid(False)
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_linewidth(FRAME_WIDTH)
            spine.set_color('#26323B')
        ax.tick_params(axis='both', which='major', direction='in',
                       length=TICK_LENGTH, width=TICK_WIDTH,
                       top=True, right=True, pad=3)
        ax.tick_params(axis='both', which='minor', direction='in',
                       length=2.3, width=0.8, top=True, right=True)

def style_title(ax, label, loc='left'):
    ax.set_title(label, loc=loc, fontsize=TITLE_SIZE,
                 fontweight='normal', color='black', pad=7,
                 multialignment='center')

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
    hspace=PANEL_GAP_Y,wspace=PANEL_GAP_X,height_ratios=[1,1.12])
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
    style_title(ax, f'({chr(97+c)})  {title}')
    ax.set_xlabel('Strain (%)')
    ax.set_ylim([(-1.45,1.6),(-1.4,1),(-.56,.48)][c])
    ax.set_xticks([-15,-10,-5,0] if mode=='compression' else [0,5,10,14])
    if c==0: ax.set_ylabel('Band separation (eV)')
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
    style_title(ax, f'({chr(100+c)})  {title}\nGap maximum: {d.loc["Z_n","actual_strain_pct"]:+.2f}%', loc='center')
    ax.set_xlabel('Site class / mean ECN',fontsize=8,labelpad=4)
    if c==0:ax.set_ylabel('State contribution / site fraction (%)')
    ax.grid(False);ax.set_axisbelow(True)
    for j,(key,label) in enumerate(cls):
        rows.append(dict(model=orientation+'_ribbon',actual_strain_pct=d.loc['Z_n','actual_strain_pct'],
            siteclass=key,carbon_site_fraction_pct=baseline[j],mean_ECN=g.loc[key,'unweighted_ecn_mean'],
            valence_Z_contribution_pct=vb[j],conduction_Gamma_contribution_pct=cb[j]))
    handles,labels=ax.get_legend_handles_labels()
fig.legend(handles,labels,loc='lower center',bbox_to_anchor=(.54,.005),frameon=False,
           ncol=2,fontsize=8,handlelength=1.4,columnspacing=1.7)
style_axes(fig)
(ROOT/'figures').mkdir(parents=True, exist_ok=True)
for ext in ['pdf','png','jpg']:
    buf=io.BytesIO()
    kwargs = {'format': ext, 'facecolor': 'white', 'bbox_inches': 'tight'}
    if ext != 'pdf': kwargs['dpi'] = EXPORT_DPI
    if ext == 'jpg': kwargs['pil_kwargs'] = {'quality': 95, 'subsampling': 0}
    fig.savefig(buf, **kwargs)
    target=ROOT/f'figures/frontier_character_v2.{ext}'
    tmp=target.with_suffix(target.suffix+'.tmp')
    with tmp.open('wb') as out:
        out.write(buf.getvalue());out.flush();os.fsync(out.fileno())
    tmp.replace(target)
plt.close(fig)
pd.DataFrame(rows).to_csv(ROOT/'data/frontier_character_selected.csv',index=False)
print('Created frontier_character figure and selected-class source table.')
