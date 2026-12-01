#!/usr/bin/env python3
"""Render coordinate-derived supplementary figures without statistical replication.

Input tables are produced by the accompanying geometry-analysis scripts.
No smoothing, extrema interpolation or electronic-structure calculation is used.
"""
from pathlib import Path
import io
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BASE = Path(__file__).resolve().parents[1]
TEAL, ORANGE, NAVY, GRAY = '#087F8C', '#C16C31', '#12263F', '#94A3AC'
FRAME_WIDTH = 1.15
TICK_WIDTH = 1.05
TICK_LENGTH = 4.0
TITLE_SIZE = 8.0
EXPORT_DPI = 600
SHAPE_ROW_GAP = 0.18
COORDINATION_ROW_GAP = 0.16

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 8.8,
    'axes.labelsize': 8.5, 'axes.titlesize': TITLE_SIZE,
    'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5,
    'axes.spines.top': True, 'axes.spines.right': True,
    'axes.linewidth': FRAME_WIDTH,
    'xtick.direction': 'in', 'ytick.direction': 'in',
    'xtick.major.width': TICK_WIDTH, 'ytick.major.width': TICK_WIDTH,
    'xtick.major.size': TICK_LENGTH, 'ytick.major.size': TICK_LENGTH,
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'savefig.facecolor': 'white',
})

def style_axes(ax):
    ax.set_facecolor('white')
    ax.grid(False)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(FRAME_WIDTH)
        spine.set_color('#26323B')
    ax.tick_params(axis='both', which='major', direction='in',
                   length=TICK_LENGTH, width=TICK_WIDTH,
                   top=True, right=True, pad=3)

def style_title(ax, label, loc='left'):
    ax.set_title(label, loc=loc, fontsize=TITLE_SIZE,
                 fontweight='normal', color='black', pad=7,
                 multialignment='center')

def save(fig,name):
    """Write through memory and atomic replacement to avoid incomplete previews."""
    (BASE/'figures').mkdir(parents=True, exist_ok=True)
    for ext in ('pdf', 'png', 'jpg'):
        b = io.BytesIO()
        kwargs = {'format': ext, 'facecolor': 'white', 'bbox_inches': 'tight'}
        if ext != 'pdf':
            kwargs['dpi'] = EXPORT_DPI
        if ext == 'jpg':
            kwargs['pil_kwargs'] = {'quality': 95, 'subsampling': 0}
        fig.savefig(b, **kwargs)
        p = BASE/'figures'/f'{name}.{ext}'
        temp = p.with_suffix(p.suffix+'.tmp')
        temp.write_bytes(b.getvalue())
        temp.replace(p)
    plt.close(fig)

def shape_figure():
    d=pd.read_csv(BASE/'data/shape_geometry.csv')
    fig,axes=plt.subplots(2,2,figsize=(7.2,4.7),sharex='col')
    fig.subplots_adjust(left=.10,right=.98,top=.89,bottom=.19,wspace=.24,hspace=SHAPE_ROW_GAP)
    specs=[('ribbons','carbon_out_of_plane_rms_A',1,'Carbon RMS buckling (Å)','Zigzag ribbon'),
           ('nanotubes','tube_pca_ovality',100,'PCA ovality (%)','Zigzag nanotube')]
    for j,(system,metric,factor,ylabel,title) in enumerate(specs):
        g=d[(d.system==system)&(d.orientation=='zigzag')&(d['mode']=='compression')].sort_values('actual_strain_pct')
        assert len(g)==21 and set(g.magnitude_pct)==set(range(21)), title
        x=g.actual_strain_pct.to_numpy();y=g[metric].to_numpy()*factor
        gap=g.signed_path_gap_eV.to_numpy()
        p19=g[g.magnitude_pct==19].iloc[0];p20=g[g.magnitude_pct==20].iloc[0]
        for ax,values,color in [(axes[0,j],y,TEAL),(axes[1,j],gap,ORANGE)]:
            ax.axvspan(p20.actual_strain_pct,p19.actual_strain_pct,color=ORANGE,alpha=.11,zorder=0)
            ax.plot(x,values,'o-',color=color,lw=1,markersize=3,zorder=3)
            k=np.flatnonzero(g.magnitude_pct.to_numpy()==20)[0]
            ax.plot(x[k],values[k],'o',color=color,ms=5.5,mec='white',mew=.65,zorder=5)
            ax.set_xlim(-21.6,.6);ax.set_xticks([-20,-15,-10,-5,0])
            style_axes(ax)
        style_title(axes[0,j], f'({chr(97+j)})  {title}')
        axes[0,j].set_ylabel(ylabel)
        axes[0,j].set_ylim(-.035*y.max(),1.18*y.max())
        axes[1,j].axhline(0,color=NAVY,lw=.7,ls='--',zorder=1)
        style_title(axes[1,j], f'({chr(99+j)})  Signed band-edge separation')
        axes[1,j].set_xlabel('Strain (%)')
        axes[1,j].set_ylabel(r'$\Delta_{\mathcal{K}}$ (eV)')
        low=min(gap.min(),0);high=max(gap.max(),0);span=high-low
        axes[1,j].set_ylim(low-.12*span,high+.16*span)
        if j==0:
            desc=f'19 → 20% nominal\n{p19[metric]:.3f} → {p20[metric]:.3f} Å'
        else:
            desc=f'19 → 20% nominal\n{p19[metric]*100:.3f} → {p20[metric]*100:.2f}%'
        axes[0,j].text(.46,.63,desc,transform=axes[0,j].transAxes,
                       ha='center',va='center',fontsize=8.5,color=NAVY,linespacing=1.5)
    fig.text(.5,.97,'Compression: coordinate-derived shape and band-edge separation',
             ha='center',va='top',fontsize=9.5,fontweight='bold',color=NAVY)
    fig.text(.5,.075,'Shading marks the nominal 19–20% interval. Lines join stored calculations only.',
             ha='center',fontsize=8.4,color=NAVY)
    save(fig,'geometry_shape_v2')


def coordination_figure():
    d=pd.read_csv(BASE/'data/bond_atoms.csv')
    fig,axes=plt.subplots(2,3,figsize=(7.2,4.9),sharex='col',sharey='row')
    fig.subplots_adjust(left=.125,right=.985,top=.76,bottom=.19,wspace=.14,hspace=COORDINATION_ROW_GAP)
    specs=[('sheet','x','strain',9,'Sheet: x tension'),
           ('ribbons','armchair','strain',10,'Armchair ribbon: tension'),
           ('ribbons','zigzag','compression',7,'Zigzag ribbon: compression')]
    for j,(system,orientation,mode,peak,title) in enumerate(specs):
        nominal=[0,peak,14]
        group=d[(d.system==system)&(d.orientation==orientation)&(d['mode']==mode)]
        assert set(nominal).issubset(set(group.magnitude_pct))
        labels=[];counts=[]
        for k,m in enumerate(nominal):
            g=group[group.magnitude_pct==m].sort_values('atom_index_1based')
            assert g.path.nunique()==1 and g.atom_index_1based.nunique()==len(g)
            assert g.ecn_converged.all()
            labels.append(f'{g.actual_strain_pct.iloc[0]:+.2f}' if m else '0.00')
            counts.append(len(g))
            for env,color,marker in [('interior',TEAL,'o'),('edge',ORANGE,'s')]:
                z=g[g.environment==env]
                if len(z)==0:continue
                has_edges=(g.environment=='edge').any()
                center=k+(.07 if env=='interior' and has_edges else -.13 if env=='edge' else 0)
                # Deterministic display-only jitter: no x variable or additional samples.
                jitter=((np.arange(len(z))*.61803398875)%1-.5)*(.15 if env=='interior' else .07)
                for r,metric in enumerate(['ecn_fixed_reference','weighted_cc_mean_A']):
                    axes[r,j].scatter(center+jitter,z[metric],s=14 if env=='interior' else 21,
                                      marker=marker,c=color,alpha=.67 if env=='interior' else .9,
                                      linewidths=.35,edgecolors='white',zorder=3)
        assert len(set(counts))==1
        model, loading = title.split(': ')
        style_title(axes[0,j], f'({chr(97+j)})  {model}\n{loading} · {counts[0]} C', loc='center')
        for r in range(2):
            ax=axes[r,j];ax.set_xlim(-.38,2.38)
            ax.set_xticks([0,1,2],labels)
            style_axes(ax)
        style_title(axes[1,j], f'({chr(100+j)})  Weighted C–C length')
        axes[1,j].set_xlabel('Strain (%)')
        if j:axes[0,j].tick_params(labelleft=False);axes[1,j].tick_params(labelleft=False)
    axes[0,0].set_ylabel('Carbon-neighbor ECN')
    axes[1,0].set_ylabel('Weighted mean\nC–C length (Å)')
    axes[0,0].set_ylim(1.84,3.07);axes[0,0].set_yticks([2.0,2.5,3.0])
    axes[1,0].set_ylim(1.325,1.49);axes[1,0].set_yticks([1.35,1.40,1.45])
    fig.text(.5,.98,'Carbon-site coordination on the fixed zero-state neighbor graph',
             ha='center',va='top',fontsize=9.5,fontweight='bold',color=NAVY)
    fig.text(.5,.927,'Baseline, principal gap maximum and nominal 14% snapshots',
             ha='center',fontsize=8.8,color=NAVY)
    fig.legend(handles=[Line2D([0],[0],marker='o',ls='',color=TEAL,ms=4.5,label='Interior carbon'),
                        Line2D([0],[0],marker='s',ls='',color=ORANGE,ms=4.5,label='Edge carbon')],
               loc='upper center',bbox_to_anchor=(.5,.905),ncol=2,frameon=False,
               handletextpad=.5,columnspacing=2,fontsize=8.8)
    fig.text(.5,.045,'Each dot is one carbon site; horizontal offsets only prevent overplotting.',
             ha='center',fontsize=8.4,color=NAVY)
    save(fig,'geometry_coordination_v2')

if __name__=='__main__':
    shape_figure()
    coordination_figure()
