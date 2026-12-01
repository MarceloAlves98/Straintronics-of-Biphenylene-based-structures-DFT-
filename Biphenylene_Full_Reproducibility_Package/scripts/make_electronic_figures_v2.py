#!/usr/bin/env python3
"""Regenerate vector figures from archived, electron-count-indexed bands.
Run with --repo once to export frontier bands; thereafter bundled data suffice.
No smoothing, interpolation of extrema, or electronic calculations are performed.
"""
from pathlib import Path
import argparse, re, json, io
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BASE=Path(__file__).resolve().parents[1]
# Journal-inspired styling: fully boxed axes, prominent ticks and compact grids.
# Adjust these parameters to refine the appearance without changing the data.
FRAME_WIDTH = 1.15       # thickness of all four plot borders, points
TICK_WIDTH = 1.05        # tick-mark thickness, points
TICK_LENGTH = 4.0        # major tick length, points
TICK_LABEL_SIZE = 8.5
PANEL_GAP_X = 0.24       # horizontal space between panels (Matplotlib wspace)
PANEL_GAP_Y = 0.30       # vertical space between panels (Matplotlib hspace)
EXPORT_DPI = 600
TITLE_SIZE = 8.0
TITLE_COLOR = "black"
Y_LABEL_PAD = 1.5
FULL_SWEEP_SHARE_Y = True  # common energy scale for all six signed-sweep plots

plt.rcParams.update({
 'font.size': 9, 'font.family': 'DejaVu Sans',
 'axes.spines.top': True, 'axes.spines.right': True,
 'axes.linewidth': FRAME_WIDTH,
 'axes.labelpad': Y_LABEL_PAD,
 'xtick.major.width': TICK_WIDTH, 'ytick.major.width': TICK_WIDTH,
 'xtick.major.size': TICK_LENGTH, 'ytick.major.size': TICK_LENGTH,
 'xtick.labelsize': TICK_LABEL_SIZE, 'ytick.labelsize': TICK_LABEL_SIZE,
 'xtick.direction': 'in', 'ytick.direction': 'in',
 'pdf.fonttype': 42, 'ps.fonttype': 42,
})
TEAL='#087F8C'; NAVY='#12263F'; ORANGE='#C16C31'; GRAY='#94A3AC'
SPECS=[('sheet','x','Sheet: x loading'),('sheet','y','Sheet: y loading'),
 ('nanotubes','armchair','Armchair nanotube'),('nanotubes','zigzag','Zigzag nanotube'),
 ('ribbons','armchair','Armchair ribbon'),('ribbons','zigzag','Zigzag ribbon')]
ap=argparse.ArgumentParser(); ap.add_argument('--repo',type=Path); args=ap.parse_args()
df=pd.read_csv(BASE/'data/canonical_band_runs.csv')
def select(s,o,mode,m):
 return df[(df.system==s)&(df.orientation==o)&(df['mode']==mode)&(df.magnitude_pct==m)].iloc[0]
ZERO=[('sheet','x','strain',0),('nanotubes','armchair','strain',0),
 ('nanotubes','zigzag','compression',0),('ribbons','armchair','strain',0),('ribbons','zigzag','compression',0)]
KEY=[('sheet','x','strain',9),('ribbons','armchair','strain',10),('ribbons','zigzag','compression',7),
 ('nanotubes','armchair','strain',8),('nanotubes','zigzag','compression',13),('ribbons','zigzag','compression',20)]
def token(spec):return '_'.join(map(str,spec))
archive=BASE/'data/frontier_bands.npz'
if args.repo:
 data={}; manifest=[]
 for spec in ZERO+KEY:
  row=select(*spec); folder=args.repo/row.path; n=int(row.occupied_bands)
  arrays=[]; segments=[]
  for i in range(int(row.band_files)):
   a=np.loadtxt(folder/f'band1{i+1:03d}.out'); en=a[:,5::2]
   # Sheet path coordinate in inverse angstrom, 1D fractional axial coordinate.
   if spec[0]=='sheet':
    L=np.array([row[f'lattice_{j+1}_A'] for j in range(3)])
    ds=np.linalg.norm(np.diff(a[:,1:4]/L,axis=0),axis=1)*2*np.pi
    x=np.r_[0,np.cumsum(ds)]
    if segments:x+=segments[-1]
   else:x=np.linalg.norm(a[:,1:4],axis=1)
   segments.append(x[-1]); arrays.append(np.column_stack([x,en[:,n-5:n+5]]))
  key=token(spec); data[key]=np.vstack(arrays); data[key+'_segments']=np.array(segments)
  manifest.append({'key':key,'source':row.path,'band_indices_1based':list(range(n-4,n+6)),
   'electron_count':int(row.electrons),'energy_reference':'archived band energies relative to Fermi level',
   'signed_path_gap_eV':row.signed_path_gap_eV,'actual_strain_pct':row.actual_strain_pct})
 np.savez_compressed(archive,**data)
 (BASE/'data/frontier_bands_manifest.json').write_text(json.dumps(manifest,indent=2))
data=np.load(archive)
def style_axes(fig):
 # Apply the same boxed frame to band plots, response plots, and the zoom panel.
 for ax in fig.axes:
  if not ax.axison:
   continue
  for spine in ax.spines.values():
   spine.set_visible(True)
   spine.set_linewidth(FRAME_WIDTH)
   spine.set_color('#26323B')
  ax.tick_params(axis='both', which='major', direction='in',
                 length=TICK_LENGTH, width=TICK_WIDTH,
                 top=True, right=True, pad=3)
  ax.tick_params(axis='both', which='minor', direction='in',
                 length=2.3, width=0.8, top=True, right=True)


def style_title(ax, label):
 ax.set_title(label, loc='left', fontweight='normal', fontsize=TITLE_SIZE,
              color=TITLE_COLOR, pad=5)

def save(fig,name):
 style_axes(fig)
 (BASE/'figures').mkdir(parents=True, exist_ok=True)
 buf=io.BytesIO(); fig.savefig(buf,format='pdf',bbox_inches='tight')
 tmp=BASE/f'figures/{name}.pdf.tmp'; tmp.write_bytes(buf.getvalue()); tmp.replace(BASE/f'figures/{name}_v2.pdf')
 buf=io.BytesIO(); fig.savefig(buf,format='png',dpi=EXPORT_DPI,bbox_inches='tight')
 tmp=BASE/f'figures/{name}.png.tmp'; tmp.write_bytes(buf.getvalue()); tmp.replace(BASE/f'figures/{name}_v2.png')
 buf=io.BytesIO(); fig.savefig(buf,format='jpg',dpi=EXPORT_DPI,bbox_inches='tight')
 tmp=BASE/f'figures/{name}.jpg.tmp'; tmp.write_bytes(buf.getvalue()); tmp.replace(BASE/f'figures/{name}_v2.jpg'); plt.close(fig)
def panel(ax,spec,label,ylim=(-1.2,1.2),zoom=False):
 key=token(spec); a=data[key]; x=a[:,0]; y=a[:,1:]; r=select(*spec)
 for j in range(y.shape[1]):
  color=TEAL if j==4 else ORANGE if j==5 else GRAY
  ax.plot(x,y[:,j],color=color,lw=1.3 if j in [4,5] else .55,alpha=1 if j in [4,5] else .7)
 ax.axhline(0,color=NAVY,lw=.65,ls='--')
 ax.set_ylim(*ylim);ax.set_xlim(float(x.min()),float(x.max()));style_title(ax, label)
 if spec[0]=='sheet':
  ticks=np.r_[0,data[key+'_segments']]
  ax.set_xticks(ticks,[r'$\Gamma$','X','S','Y',r'$\Gamma$'])
  # No background symmetry-point guide lines; keep the plot interior white.
 else:ax.set_xticks([0,.5],[r'$\Gamma$','Z'])
 ax.set_ylabel(r'$E-E_F$ (eV)', labelpad=Y_LABEL_PAD)
 ax.text(.03,.04,rf'$\Delta_{{\mathcal{{K}}}}={r.signed_path_gap_eV:.3f}$ eV',transform=ax.transAxes,fontsize=8,
   bbox={'facecolor':'white','edgecolor':'none','alpha':.85,'pad':1})

# Zero-strain band structures: three panels above two centered panels.
# Fine adjustments below control row spacing independently.
# A six-column GridSpec lets all five axes have identical widths.
fig = plt.figure(figsize=(7.2, 4.8))
gs = fig.add_gridspec(2, 6, left=.105, right=.985, bottom=.085,
                      top=.845, wspace=0.85, hspace=PANEL_GAP_Y)
positions = [(0, slice(0, 2)), (0, slice(2, 4)), (0, slice(4, 6)),
             (1, slice(1, 3)), (1, slice(3, 5))]
axs = []
for row_idx, col_span in positions:
 ax = fig.add_subplot(gs[row_idx, col_span], sharey=axs[0] if axs else None)
 axs.append(ax)
# Bring the upper three panels inward, and separate the two lower panels.
# Preserve all five panel widths and their shared y-axis scale.
ZERO_TOP_INSET = 0.04
ZERO_BOTTOM_OUTSET = 0.025
for index, shift in [(0, ZERO_TOP_INSET), (2, -ZERO_TOP_INSET),
                     (3, -ZERO_BOTTOM_OUTSET), (4, ZERO_BOTTOM_OUTSET)]:
 pos = axs[index].get_position()
 axs[index].set_position([pos.x0 + shift, pos.y0, pos.width, pos.height])
zero_labels = ['(a)  Sheet', '(b)  Armchair nanotube', '(c)  Zigzag nanotube',
               '(d)  Armchair ribbon', '(e)  Zigzag ribbon']
for i, (ax, spec, label) in enumerate(zip(axs, ZERO, zero_labels)):
 panel(ax, spec, label)
 if i not in (0, 3):
  ax.set_ylabel('')
  ax.tick_params(axis='y', labelleft=False)
fig.legend(handles=[
 Line2D([0], [0], color=TEAL, label=r'Band $n$'),
 Line2D([0], [0], color=ORANGE, label=r'Band $n+1$'),
 Line2D([0], [0], color=GRAY, label='Adjacent bands')],
 loc='upper center', bbox_to_anchor=(.5, .985), ncol=3, frameon=False,
 fontsize=9, handlelength=2.4, columnspacing=1.7)
save(fig,'zero_bands')

fig,axs=plt.subplots(2,3,figsize=(7.2,4.65)); fig.subplots_adjust(hspace=PANEL_GAP_Y,wspace=0.53,bottom=.11,top=.90)
for i,(ax,(s,o,title)) in enumerate(zip(axs.flat,SPECS)):
 group=df[(df.system==s)&(df.orientation==o)&(df.magnitude_pct<=14)]
 factor=1000 if s=='nanotubes' else 1
 for mode,col in [('compression',ORANGE),('strain',TEAL)]:
  g=group[group['mode']==mode].sort_values('actual_strain_pct')
  ax.plot(g.actual_strain_pct,factor*g.path_gap_eV,'o-',ms=2.6,lw=1,color=col)
 style_title(ax, '('+chr(97+i)+')  '+title)
 ax.set_xlim(-15.5,15);ax.set_xticks([-10,0,10]);ax.set_xlabel('Strain (%)')
 ax.set_ylabel(r'$\max(0,\Delta_{\mathcal{K}})$ ('+('meV)' if factor==1000 else 'eV)'), labelpad=Y_LABEL_PAD)
 ax.axvline(0,color='#CCD6DC',lw=.6)
 mx=max(.02 if factor==1 else 1,group.path_gap_eV.max()*factor*1.15)
 ax.set_ylim(-mx*.035,mx);ax.grid(False)
fig.legend(handles=[Line2D([0],[0],color=ORANGE,marker='o',ms=3,label='Compression'),Line2D([0],[0],color=TEAL,marker='o',ms=3,label='Tension')],loc='upper center',ncol=2,frameon=False)
save(fig,'gap_windows')

fig,axs=plt.subplots(2,3,figsize=(7.2,5.0));fig.subplots_adjust(hspace=0.28,wspace=PANEL_GAP_X,bottom=.08,top=.90)
labels=['(a)  Sheet\n    +9.00%','(b)  Armchair ribbon\n    +9.88%','(c)  Zigzag ribbon\n    −7.71%',
 '(d)  Armchair tube\n    +7.88%','(e)  Zigzag tube\n    −13.05%','(f)  Zigzag ribbon\n    −20.61%']
lims=[(-.65,.75),(-.6,.8),(-.5,.6),(-.25,.5),(-.25,.25),(-1.,1.3)]
for i,(ax,spec,label,lim) in enumerate(zip(axs.flat,KEY,labels,lims)):
 panel(ax,spec,label,lim)
 if i%3:ax.set_ylabel('')
save(fig,'selected_bands')

fig,axs=plt.subplots(2,3,figsize=(7.2,4.7),sharey=FULL_SWEEP_SHARE_Y);fig.subplots_adjust(hspace=PANEL_GAP_Y,wspace=0.14,bottom=.11,top=.90)
for i,(ax,(s,o,title)) in enumerate(zip(axs.flat,SPECS)):
 group=df[(df.system==s)&(df.orientation==o)]
 for mode,col in [('compression',ORANGE),('strain',TEAL)]:
  g=group[group['mode']==mode].sort_values('actual_strain_pct')
  ax.plot(g.actual_strain_pct,g.signed_path_gap_eV,'o-',ms=2.3,lw=1,color=col)
 ax.axhline(0,color=NAVY,lw=.7,ls='--');ax.set_xlim(-22,22);ax.set_xticks([-20,0,20]);ax.set_xlabel('Strain (%)')
 ax.set_ylabel(r'$\Delta_{\mathcal{K}}$ (eV)', labelpad=Y_LABEL_PAD);style_title(ax, '('+chr(97+i)+')  '+title)
 ax.grid(False)
for i, ax in enumerate(axs.flat):
 if i % 3: ax.set_ylabel('')
fig.legend(handles=[Line2D([0],[0],color=ORANGE,marker='o',ms=3,label='Compression'),Line2D([0],[0],color=TEAL,marker='o',ms=3,label='Tension')],loc='upper center',ncol=2,frameon=False)
save(fig,'full_signed_sweep')

spec=KEY[3];a=data[token(spec)];row=select(*spec)
fig,axs=plt.subplots(1,2,figsize=(7.2,2.8));fig.subplots_adjust(wspace=0.28,bottom=.2,top=.84)
panel(axs[0],spec,'(a)  Full axial path',(-.15,.45))
for j,col in [(4,TEAL),(5,ORANGE)]:axs[1].plot(a[:,0],a[:,j+1],'o-',ms=3,color=col,lw=1)
axs[1].axhline(0,color=NAVY,ls='--',lw=.7);axs[1].set(xlim=(0,.045),ylim=(-.025,.075),xlabel='Axial fractional k',ylabel=r'$E-E_F$ (eV)')
axs[1].yaxis.labelpad = Y_LABEL_PAD
style_title(axs[1], '(b)  Near-Γ extremum')
save(fig,'sampling_check')
