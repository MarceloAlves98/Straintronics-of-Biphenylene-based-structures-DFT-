#!/usr/bin/env python3
"""Figures/tables relating archived carbon geometry to signed band separation.

Run after analyze_bond_geometry.py. All points are archived calculations;
lines only guide the eye. Rank correlations are descriptive, not causal tests.
"""
from pathlib import Path
import io
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BASE = Path(__file__).resolve().parents[1]
TEAL, NAVY, ORANGE = '#087F8C', '#12263F', '#C16C31'
RING_COLORS = {4:'#526277', 6:TEAL, 8:ORANGE}
FRAME_WIDTH = 1.15
TICK_WIDTH = 1.05
TICK_LENGTH = 4.0
TICK_LABEL_SIZE = 8.5
TITLE_SIZE = 8.0
Y_LABEL_PAD = 1.5
EXPORT_DPI = 600
PANEL_GAP_X = 0.15
PANEL_GAP_Y = 0.25
plt.rcParams.update({
    'font.size': 9, 'font.family': 'DejaVu Sans',
    'axes.spines.top': True, 'axes.spines.right': True,
    'axes.linewidth': FRAME_WIDTH, 'axes.labelpad': Y_LABEL_PAD,
    'xtick.major.width': TICK_WIDTH, 'ytick.major.width': TICK_WIDTH,
    'xtick.major.size': TICK_LENGTH, 'ytick.major.size': TICK_LENGTH,
    'xtick.labelsize': TICK_LABEL_SIZE, 'ytick.labelsize': TICK_LABEL_SIZE,
    'xtick.direction': 'in', 'ytick.direction': 'in',
    'pdf.fonttype': 42, 'ps.fonttype': 42,
})

B = pd.read_csv(BASE/'data/bond_summary.csv')
R = pd.read_csv(BASE/'data/bond_rings.csv')
SPECS = [('sheet','x','strain',9,'Sheet: x tension'),
         ('ribbons','armchair','strain',10,'Armchair ribbon: tension'),
         ('ribbons','zigzag','compression',7,'Zigzag ribbon: compression')]

def select(df, system, orientation, mode):
    return df[(df.system==system)&(df.orientation==orientation)&(df['mode']==mode)]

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

def save(fig, name):
    style_axes(fig)
    out = BASE / 'figures'
    out.mkdir(parents=True, exist_ok=True)
    for ext in ('pdf', 'png', 'jpg'):
        buf = io.BytesIO()
        opts = {'format': ext, 'bbox_inches': 'tight', 'facecolor': 'white'}
        if ext != 'pdf':
            opts['dpi'] = EXPORT_DPI
        if ext == 'jpg':
            opts['pil_kwargs'] = {'quality': 95, 'subsampling': 0}
        fig.savefig(buf, **opts)
        p = out / f'{name}.{ext}'
        tmp = p.with_suffix(p.suffix + '.tmp')
        tmp.write_bytes(buf.getvalue())
        tmp.replace(p)
    plt.close(fig)

# Three matched strain trajectories; no twin axes or clipped negative gaps.
fig,axs=plt.subplots(3,3,figsize=(7.2,6.8),sharex='col')
fig.subplots_adjust(left=.105,right=.985,bottom=.09,top=.91,hspace=PANEL_GAP_Y,wspace=PANEL_GAP_X)
for col,(system,orientation,mode,peak,title) in enumerate(SPECS):
    g=select(B,system,orientation,mode)
    g=g[g.magnitude_pct<=14].sort_values('actual_strain_pct')
    p=g[g.magnitude_pct==peak].iloc[0]
    x=g.actual_strain_pct
    axs[0,col].plot(x,g.signed_path_gap_eV,'o-',color=NAVY,lw=1.15,ms=3)
    axs[0,col].axhline(0,color='#8796A0',lw=.7,ls='--')
    positive=g.signed_path_gap_eV>0
    axs[0,col].scatter(x[positive],g.loc[positive,'signed_path_gap_eV'],s=18,
        color=TEAL,zorder=4)
    axs[0,col].scatter([p.actual_strain_pct],[p.signed_path_gap_eV],s=42,
        color=ORANGE,marker='D',zorder=5)
    axs[0,col].set_ylim(-1.4,.48)
    axs[0,col].set_title(f'({chr(97+col)})  {title}', loc='left', fontsize=TITLE_SIZE, fontweight='normal', color='black', pad=7)
    axs[1,col].plot(x,g.cc_CV_pct,'o-',color=TEAL,lw=1.15,ms=3)
    axs[1,col].scatter([p.actual_strain_pct],[p.cc_CV_pct],s=42,
        color=ORANGE,marker='D',zorder=5)
    axs[1,col].set_ylim(0,8.2)
    for size in [4,6,8]:
        rr=select(R,system,orientation,mode)
        rr=rr[(rr.magnitude_pct<=14)&(rr.ring_size==size)].sort_values('actual_strain_pct')
        axs[2,col].plot(rr.actual_strain_pct,rr.ring_angle_change_rms_deg,
            marker={4:'s',6:'o',8:'^'}[size],ms=2.7,lw=1.05,color=RING_COLORS[size])
    axs[2,col].set_ylim(-.45,15)
    axs[2,col].set_xlabel('Strain (%)')
    if mode=='compression':
        axs[2,col].set_xlim(-15.5,.55);axs[2,col].set_xticks([-15,-10,-5,0])
    else:
        axs[2,col].set_xlim(-.55,14.7);axs[2,col].set_xticks([0,5,10,14])
    for row in range(3):
        ax=axs[row,col]
        ax.axvline(p.actual_strain_pct,color=ORANGE,lw=.7,ls=':',alpha=.85)
        # Panel letters in titles, not over the plotted data.
        if row > 0:
            ax.set_title(f'({chr(97+row*3+col)})', loc='left',
                         fontsize=TITLE_SIZE, fontweight='normal',
                         color='black', pad=7)
        if col:ax.tick_params(labelleft=False)
axs[0,0].set_ylabel(r'Signed separation $\Delta_{\mathcal{K}}$ (eV)')
axs[1,0].set_ylabel(r'Bond-length diversity $D$ (%)')
axs[2,0].set_ylabel(r'Ring-angle change $A_m$ (deg)')
handles=[Line2D([0],[0],color=RING_COLORS[m],marker={4:'s',6:'o',8:'^'}[m],
    lw=1,ms=3,label=f'{m}-membered rings') for m in [4,6,8]]
handles.append(Line2D([0],[0],color=ORANGE,marker='D',lw=0,ms=4,label='Sampled gap maximum'))
fig.legend(handles=handles,loc='upper center',ncol=2,frameon=False,
    bbox_to_anchor=(.53,1.015),columnspacing=1.9,handlelength=1.5,fontsize=8.3)
save(fig,'bond_electronic_response_v2')

# Main-text comparison: same geometry route within each branch.
selected=[]
lines=[r'\begin{table}[tbp]',r'\centering\small',
 r'\caption{\textbf{Bond diversity across the principal gap windows.} '
 r'Each model is sampled at its zero reference, the largest gap within nominal '
 r'0--14\%, and nominal 14\%. $D=100\sigma_d/\bar d$ counts each reference '
 r'C--C edge once; $\langle\mathrm{ECN}\rangle$ averages carbon sites and '
 r'excludes hydrogen. Negative $\Delta_{\mathcal{K}}$ denotes overlap. '
 r'These values describe the retained reference graph, not bond orders.}\label{tab:bonddiversity}',
 r'\begin{tabular}{@{}lrrrrr@{}}\toprule',
 r'Model & Actual $\varepsilon$ (\%) & $\Delta_{\mathcal{K}}$ (eV) & $\bar d$ (\AA) & $D$ (\%) & $\langle\mathrm{ECN}\rangle$\\\midrule']
names=['Sheet, $x$ tension','Armchair ribbon','Zigzag ribbon']
for spec,name in zip(SPECS,names):
    system,orientation,mode,peak,_=spec
    g=select(B,system,orientation,mode)
    for ii,m in enumerate([0,peak,14]):
        row=g[g.magnitude_pct==m].iloc[0];selected.append(row.to_dict())
        label=name if ii==0 else ''
        lines.append(f'{label} & {row.actual_strain_pct:+.3f} & {row.signed_path_gap_eV:+.5f} & {row.cc_mean_A:.4f} & {row.cc_CV_pct:.3f} & {row.all_ecn_mean:.3f}'+r'\\')
    if name!=names[-1]:lines.append(r'\addlinespace')
lines += [r'\bottomrule\end{tabular}',r'\end{table}']
(BASE/'data/bond_selected_table.tex').write_text('\n'.join(lines)+'\n')
pd.DataFrame(selected).to_csv(BASE/'data/bond_selected_states.csv',index=False)

# Descriptive rank correlations: loading direction/morphology never pooled.
rho_rows=[]
for (system,orientation,mode),group in B.groupby(['system','orientation','mode'],sort=True):
    g=group[group.magnitude_pct<=14].sort_values('magnitude_pct')
    inherited=(system=='ribbons' and orientation=='zigzag' and mode=='strain')
    row=dict(system=system,orientation=orientation,mode=mode,n_states=len(g),
        nominal_interval='0-14%',reference_geometry_provisional=inherited)
    for field,key in [('cc_CV_pct','rho_D_gap'),('all_ecn_mean','rho_ECN_gap'),
        ('cc_angle_change_rms_deg','rho_angles_gap')]:
        row[key]=float(g[field].rank().corr(g.signed_path_gap_eV.rank())) if not inherited else np.nan
    row['interpretation']='excluded: provisional zero reference' if inherited else 'descriptive ranks only; shared strain driver'
    rho_rows.append(row)
pd.DataFrame(rho_rows).to_csv(BASE/'data/bond_gap_rank_correlations.csv',index=False)
lines=[r'\begin{table}[ht]',r'\centering\small',
 r'\caption{\textbf{Within-series descriptive rank correlations.} Spearman '
 r'coefficients compare signed band separation with bond-length diversity, '
 r'mean ECN and RMS change of all reference C--C--C angles over nominal '
 r'0--14\% (15 archived states per eligible series). Strain changes both '
 r'geometry and spectrum: these coefficients do not establish an independent '
 r'geometric effect, prediction accuracy or causality. No significance tests '
 r'are applied. The zigzag-ribbon tensile series is excluded because its '
 r'zero reference lacks verified force convergence.}\label{tab:geometry_correlations}',
 r'\begin{tabular}{@{}llrrr@{}}\toprule',
 r'Model & Loading & $\rho(D,\Delta_{\mathcal{K}})$ & $\rho(\mathrm{ECN},\Delta_{\mathcal{K}})$ & $\rho(A,\Delta_{\mathcal{K}})$\\\midrule']
for row in rho_rows:
    short={'nanotubes':'tube','ribbons':'ribbon','sheet':'sheet'}[row['system']]
    name=row['orientation']+' '+short
    mode='Tension' if row['mode']=='strain' else 'Compression'
    vals=['---' if np.isnan(row[k]) else f'{row[k]:+.3f}' for k in ['rho_D_gap','rho_ECN_gap','rho_angles_gap']]
    lines.append(' & '.join([name,mode]+vals)+r'\\')
lines += [r'\bottomrule\end{tabular}',r'\end{table}']
(BASE/'data/bond_correlations_table.tex').write_text('\n'.join(lines)+'\n')

summary={'selected_states':[{k:r[k] for k in ['system','orientation','mode','magnitude_pct',
    'actual_strain_pct','signed_path_gap_eV','cc_mean_A','cc_CV_pct','all_ecn_mean']} for r in selected],
    'correlations':rho_rows,'scope':'All correlations descriptive. No orbital mechanism inferred.'}
for row in summary['correlations']:
    for key, value in row.items():
        if isinstance(value, float) and not np.isfinite(value):
            row[key] = None
(BASE/'data/bond_electronic_summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
print('Created main geometry figure, selected-state table and descriptive correlation table.')
