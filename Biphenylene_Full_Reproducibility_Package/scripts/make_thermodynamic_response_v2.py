#!/usr/bin/env python3
"""Main figure: discrete gap costs and fixed-spectrum electronic entropy.
Uses only the included derived tables; no new electronic calculations.
"""
from pathlib import Path
import io
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
ROOT=Path(__file__).resolve().parents[1]
FRAME_WIDTH = 1.15
TICK_WIDTH = 1.05
TICK_LENGTH = 4.0
TICK_LABEL_SIZE = 8.5
TITLE_SIZE = 8.0
Y_LABEL_PAD = 1.5
EXPORT_DPI = 600

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 9,
    'axes.titlesize': TITLE_SIZE, 'axes.labelsize': 8.5,
    'axes.spines.top': True, 'axes.spines.right': True,
    'axes.linewidth': FRAME_WIDTH, 'axes.labelpad': Y_LABEL_PAD,
    'xtick.major.width': TICK_WIDTH, 'ytick.major.width': TICK_WIDTH,
    'xtick.major.size': TICK_LENGTH, 'ytick.major.size': TICK_LENGTH,
    'xtick.labelsize': TICK_LABEL_SIZE, 'ytick.labelsize': TICK_LABEL_SIZE,
    'xtick.direction': 'in', 'ytick.direction': 'in',
    'pdf.fonttype': 42, 'ps.fonttype': 42,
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

def style_title(ax, label):
    ax.set_title(label, loc='left', fontsize=TITLE_SIZE,
                 fontweight='normal', color='black', pad=7)

NAVY,TEAL,ORANGE='#12263F','#087F8C','#C16C31'
fig=plt.figure(figsize=(7.2,6.0),facecolor='white')
ax=fig.add_axes([.10,.65,.85,.26])
d=pd.read_csv(ROOT/'data/energy_gap_principal_0to14.csv')
specs=[('sheet','x','strain',NAVY,'Sheet, x tension'),('ribbons','armchair','strain',TEAL,'Armchair ribbon, tension'),('ribbons','zigzag','compression',ORANGE,'Zigzag ribbon, compression')]
for system,o,m,color,label in specs:
 q=d[(d.system==system)&(d.orientation==o)&(d['mode']==m)].sort_values('magnitude_pct')
 ax.plot(q.delta_uncorrected_eV_per_C*1000,q.path_gap_eV,'o-',ms=3,lw=1.3,color=color,label=label)
 peak=q.loc[q.path_gap_eV.idxmax()]
 ax.plot(peak.delta_uncorrected_eV_per_C*1000,peak.path_gap_eV,'*',ms=12,color=color,mec='white',mew=.6,zorder=5)
ax.set(xlabel=r'Deformation energy $\Delta e$ (meV/C)',ylabel='Positive sampled gap (eV)',xlim=(-6,1.025*d.delta_uncorrected_eV_per_C.max()*1000),ylim=(-.012,.425),yticks=[0,.1,.2,.3,.4])
style_title(ax, '(a)  Deformation cost of gap opening')
ax.legend(loc='upper right',frameon=False,fontsize=8)
style_axes(ax)
f=pd.read_csv(ROOT/'data/electronic_thermo_results.csv')
s=pd.read_csv(ROOT/'data/electronic_thermo_k_sensitivity.csv')
base=f[(f.integration_method=='linear_full')&(f.system=='ribbons')&(f.magnitude_pct<=14)]
cmap = plt.colormaps['viridis'].copy()
cmap.set_bad('#E4E7EB')
for j,(o,m,nom,title) in enumerate([('armchair','strain',10,'Armchair ribbon: tension'),('zigzag','compression',7,'Zigzag ribbon: compression')]):
 ax=fig.add_axes([.10+j*.46,.22,.37,.30])
 q=base[(base.orientation==o)&(base['mode']==m)]
 z=q.pivot(index='temperature_K',columns='magnitude_pct',values='S_el_kB_C')
 strains=q.groupby('magnitude_pct').actual_strain_pct.first().reindex(z.columns).to_numpy()
 ss=s[(s.system=='ribbons')&(s.orientation==o)&(s['mode']==m)&(s.comparison=='linear_half')&(s.magnitude_pct<=14)]
 flags=~ss.pivot(index='temperature_K',columns='magnitude_pct',values='S_screen_pass').reindex(index=z.index,columns=z.columns).to_numpy(dtype=bool)
 vals=np.ma.array(np.maximum(z.to_numpy(),1e-7),mask=flags)
 im=ax.pcolormesh(strains,z.index,vals,shading='nearest',norm=LogNorm(vmin=1e-7,vmax=.04),cmap=cmap,rasterized=True)
 iy,ix=np.where(flags)
 ax.scatter(strains[ix],z.index.to_numpy()[iy],marker='x',s=13,lw=.8,color='#526277',zorder=4)
 px=q[q.magnitude_pct==nom].actual_strain_pct.iloc[0];ax.axvline(px,color='white',ls=':',lw=1.1)
 style_title(ax, f'({chr(98+j)})  {title}')
 ax.set_xlabel('Strain (%)');ax.set_ylim(25,825);ax.set_yticks([50,300,600,800]);ax.set_xticks([0,4,8,12] if j==0 else [0,-4,-8,-12])
 if j==0:ax.set_ylabel('Temperature (K)')
 else:ax.invert_xaxis()
 style_axes(ax)
cax=fig.add_axes([.27,.119,.46,.019]);cb=fig.colorbar(im,cax=cax,orientation='horizontal',ticks=[1e-7,1e-5,1e-3,1e-2]);cb.ax.tick_params(labelsize=7,pad=6)
cb.set_label(r'Electronic entropy per carbon ($k_{\rm B}$)',fontsize=8,labelpad=8)
(ROOT/'figures').mkdir(parents=True, exist_ok=True)
for ext in ['pdf', 'png', 'jpg']:
 buf = io.BytesIO()
 kwargs = {'format': ext, 'facecolor': 'white', 'bbox_inches': 'tight'}
 if ext != 'pdf': kwargs['dpi'] = EXPORT_DPI
 if ext == 'jpg': kwargs['pil_kwargs'] = {'quality': 95, 'subsampling': 0}
 fig.savefig(buf, **kwargs)
 p = ROOT/'figures'/f'thermodynamic_response_v2.{ext}'
 tmp = p.with_suffix(p.suffix+'.tmp')
 tmp.write_bytes(buf.getvalue())
 tmp.replace(p)
plt.close(fig)
print('Wrote thermodynamic_response.pdf/png/jpg')
