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
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.spines.top':False,
 'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':.8})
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
def save(fig,name):
 buf=io.BytesIO(); fig.savefig(buf,format='pdf',bbox_inches='tight')
 tmp=BASE/f'figures/{name}.pdf.tmp'; tmp.write_bytes(buf.getvalue()); tmp.replace(BASE/f'figures/{name}.pdf')
 buf=io.BytesIO(); fig.savefig(buf,format='png',dpi=300,bbox_inches='tight')
 tmp=BASE/f'figures/{name}.png.tmp'; tmp.write_bytes(buf.getvalue()); tmp.replace(BASE/f'figures/{name}.png'); plt.close(fig)
def panel(ax,spec,label,ylim=(-1.2,1.2),zoom=False):
 key=token(spec); a=data[key]; x=a[:,0]; y=a[:,1:]; r=select(*spec)
 for j in range(y.shape[1]):
  color=TEAL if j==4 else ORANGE if j==5 else GRAY
  ax.plot(x,y[:,j],color=color,lw=1.3 if j in [4,5] else .55,alpha=1 if j in [4,5] else .7)
 ax.axhline(0,color=NAVY,lw=.65,ls='--')
 ax.set_ylim(*ylim);ax.set_xlim(float(x.min()),float(x.max()));ax.set_title(label,loc='left',fontweight='bold',fontsize=9)
 if spec[0]=='sheet':
  ticks=np.r_[0,data[key+'_segments']]
  ax.set_xticks(ticks,[r'$\Gamma$','X','S','Y',r'$\Gamma$'])
  for t in ticks[1:-1]:ax.axvline(t,color='#DCE3E7',lw=.6,zorder=0)
 else:ax.set_xticks([0,.5],[r'$\Gamma$','Z'])
 ax.set_ylabel(r'$E-E_F$ (eV)')
 ax.text(.03,.04,rf'$\Delta_{{\mathcal{{K}}}}={r.signed_path_gap_eV:.3f}$ eV',transform=ax.transAxes,fontsize=8,
   bbox={'facecolor':'white','edgecolor':'none','alpha':.85,'pad':1})

fig,axs=plt.subplots(2,3,figsize=(7.2,4.8));fig.subplots_adjust(hspace=.47,wspace=.4,bottom=.08,top=.94)
for i,(ax,spec,label) in enumerate(zip(axs.flat,ZERO,['a  Sheet','b  Armchair nanotube','c  Zigzag nanotube','d  Armchair ribbon','e  Zigzag ribbon'])):
 panel(ax,spec,label)
 if i%3:ax.set_ylabel('')
axs.flat[5].axis('off');axs.flat[5].legend(handles=[Line2D([0],[0],color=TEAL,label='Band n'),Line2D([0],[0],color=ORANGE,label='Band n+1'),Line2D([0],[0],color=GRAY,label='Neighbouring bands')],loc='upper center',bbox_to_anchor=(.5,.88),frameon=False)
axs.flat[5].text(.08,.06,'n = half the electron count\nZ = axial zone boundary\nNegative separation: overlap',transform=axs.flat[5].transAxes,fontsize=8.5,color=NAVY)
save(fig,'zero_bands')

fig,axs=plt.subplots(2,3,figsize=(7.2,4.65)); fig.subplots_adjust(hspace=.56,wspace=.39,bottom=.11,top=.90)
for i,(ax,(s,o,title)) in enumerate(zip(axs.flat,SPECS)):
 group=df[(df.system==s)&(df.orientation==o)&(df.magnitude_pct<=14)]
 factor=1000 if s=='nanotubes' else 1
 for mode,col in [('compression',ORANGE),('strain',TEAL)]:
  g=group[group['mode']==mode].sort_values('actual_strain_pct')
  ax.plot(g.actual_strain_pct,factor*g.path_gap_eV,'o-',ms=2.6,lw=1,color=col)
 ax.set_title(chr(97+i)+'  '+title,loc='left',fontweight='bold',fontsize=9)
 ax.set_xlim(-15.5,15);ax.set_xticks([-10,0,10]);ax.set_xlabel('Actual axial strain (%)')
 ax.set_ylabel(r'$\max(0,\Delta_{\mathcal{K}})$ ('+('meV)' if factor==1000 else 'eV)'))
 ax.axvline(0,color='#CCD6DC',lw=.6)
 mx=max(.02 if factor==1 else 1,group.path_gap_eV.max()*factor*1.15)
 ax.set_ylim(-mx*.035,mx);ax.grid(axis='y',color='#EDF0F2',lw=.6)
fig.legend(handles=[Line2D([0],[0],color=ORANGE,marker='o',ms=3,label='Compression'),Line2D([0],[0],color=TEAL,marker='o',ms=3,label='Tension')],loc='upper center',ncol=2,frameon=False)
save(fig,'gap_windows')

fig,axs=plt.subplots(2,3,figsize=(7.2,5.0));fig.subplots_adjust(hspace=.63,wspace=.42,bottom=.08,top=.90)
labels=['a  Sheet\n    +9.00%','b  Armchair ribbon\n    +9.88%','c  Zigzag ribbon\n    −7.71%',
 'd  Armchair tube\n    +7.88%','e  Zigzag tube\n    −13.05%','f  Zigzag ribbon\n    −20.61%']
lims=[(-.65,.75),(-.6,.8),(-.5,.6),(-.25,.5),(-.25,.25),(-1.,1.3)]
for i,(ax,spec,label,lim) in enumerate(zip(axs.flat,KEY,labels,lims)):
 panel(ax,spec,label,lim)
 if i%3:ax.set_ylabel('')
save(fig,'selected_bands')

fig,axs=plt.subplots(2,3,figsize=(7.2,4.7));fig.subplots_adjust(hspace=.50,wspace=.42,bottom=.11,top=.90)
for i,(ax,(s,o,title)) in enumerate(zip(axs.flat,SPECS)):
 group=df[(df.system==s)&(df.orientation==o)]
 for mode,col in [('compression',ORANGE),('strain',TEAL)]:
  g=group[group['mode']==mode].sort_values('actual_strain_pct')
  ax.plot(g.actual_strain_pct,g.signed_path_gap_eV,'o-',ms=2.3,lw=1,color=col)
 ax.axhline(0,color=NAVY,lw=.7,ls='--');ax.set_xlim(-22,22);ax.set_xticks([-20,0,20]);ax.set_xlabel('Actual axial strain (%)')
 ax.set_ylabel(r'$\Delta_{\mathcal{K}}$ (eV)');ax.set_title(chr(97+i)+'  '+title,loc='left',fontweight='bold',fontsize=9)
 ax.grid(axis='y',color='#EDF0F2',lw=.6)
fig.legend(handles=[Line2D([0],[0],color=ORANGE,marker='o',ms=3,label='Compression'),Line2D([0],[0],color=TEAL,marker='o',ms=3,label='Tension')],loc='upper center',ncol=2,frameon=False)
save(fig,'full_signed_sweep')

spec=KEY[3];a=data[token(spec)];row=select(*spec)
fig,axs=plt.subplots(1,2,figsize=(7.2,2.8));fig.subplots_adjust(wspace=.35,bottom=.2,top=.84)
panel(axs[0],spec,'a  Full axial path',(-.15,.45))
for j,col in [(4,TEAL),(5,ORANGE)]:axs[1].plot(a[:,0],a[:,j+1],'o-',ms=3,color=col,lw=1)
axs[1].axhline(0,color=NAVY,ls='--',lw=.7);axs[1].set(xlim=(0,.045),ylim=(-.025,.075),xlabel='Axial fractional k',ylabel=r'$E-E_F$ (eV)')
axs[1].set_title('b  Near-Γ extremum',loc='left',fontweight='bold',fontsize=9)
save(fig,'sampling_check')
