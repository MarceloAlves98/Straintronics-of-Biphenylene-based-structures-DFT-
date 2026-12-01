#!/usr/bin/env python3
"""Draw verified geometry-to-spectrum routes, not the intended README pipeline."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'figures'
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,
                     'pdf.fonttype':42,'ps.fonttype':42,
                     'savefig.facecolor':'white','axes.unicode_minus':False})
NAVY, TEAL, MUTED = '#12263F', '#087F8C', '#526277'
PALE, LINE = '#EDF5F6', '#B8CDD1'
fig = plt.figure(figsize=(7.2,4.7),facecolor='white')
ax = fig.add_axes([0,0,1,1])
ax.set(xlim=(0,7.2),ylim=(0,4.7)); ax.axis('off')

def box(x,y,w,h,fill='white',edge=LINE,lw=.9):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.014,rounding_size=.055',
                               facecolor=fill,edgecolor=edge,linewidth=lw))
def txt(x,y,s,size=8,weight='normal',color=NAVY,ha='left'):
    ax.text(x,y,s,fontsize=size,fontweight=weight,color=color,
            ha=ha,va='center',linespacing=1.3)
def arrow(a,b,color=TEAL,style='-',lw=1.15):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=9,
                                linewidth=lw,color=color,linestyle=style,
                                shrinkA=0,shrinkB=0))
def line(xs,ys,color=TEAL,lw=1.15):
    ax.plot(xs,ys,color=color,lw=lw,solid_capstyle='butt')

# Common model generation and nominal strain sampling.
txt(.20,4.47,'Verified geometry-to-spectrum routes',9.9,'bold')
box(.20,3.76,6.80,.45)
txt(3.6,4.065,'Five models',8.7,'bold',ha='center')
txt(3.6,3.87,'Sheet · armchair / zigzag tubes · H-terminated armchair / zigzag ribbons',8.0,ha='center')
box(1.48,3.12,4.24,.41)
txt(3.6,3.325,'Nominal axial deformation: 1% increments',8.7,'bold',ha='center')
arrow((3.6,3.74),(3.6,3.555))

# Verified geometry inputs form two distinct branches.
line([3.6,3.6],[3.10,2.97])
line([1.82,5.38],[2.97,2.97])
arrow((1.82,2.97),(1.82,2.835))
arrow((5.38,2.97),(5.38,2.835))
box(.20,2.27,3.24,.54)
box(3.76,2.27,3.24,.54)
txt(1.82,2.64,'Sheet geometry',8.8,'bold',ha='center')
txt(1.82,2.42,'Staged PBE → HSE06 light relaxation',8.0,ha='center')
txt(5.38,2.64,'Dominant 1D geometry route',8.8,'bold',ha='center')
txt(5.38,2.42,'PBE light relaxed geometry',8.0,ha='center')

box(.20,1.50,3.24,.51,fill=PALE)
box(3.76,1.50,3.24,.51,fill=PALE)
txt(1.82,1.83,'HSE06 tight',9.0,'bold',ha='center')
txt(1.82,1.63,'Bands and density of states',8.0,ha='center')
txt(5.38,1.83,'HSE06 intermediate',9.0,'bold',ha='center')
txt(5.38,1.63,'Bands and density of states',8.0,ha='center')
arrow((1.82,2.25),(1.82,2.035))
arrow((5.38,2.25),(5.38,2.035))

# The two spectra branches join only at analysis, not at relaxation.
line([1.82,1.82],[1.48,1.37])
line([5.38,5.38],[1.48,1.37])
line([1.82,5.38],[1.37,1.37])
arrow((3.6,1.37),(3.6,1.285))
box(.20,.81,6.80,.45,fill=PALE)
txt(3.6,1.105,'Paired structure and spectrum analysis',8.8,'bold',ha='center')
txt(3.6,.915,'Band extrema · site character · geometry · energy cost · electronic thermodynamics',7.7,ha='center')

# Archive audit is supplementary to the calculations.
arrow((3.6,.79),(3.6,.645),color=MUTED,style=(0,(2.5,2)),lw=.9)
box(.20,.12,6.80,.50,fill='#F7F9FA',edge='#CAD3D9',lw=.8)
txt(.33,.475,'Archive checks',7.8,'bold')
txt(1.49,.475,'Geometry lineage · completion · band indexing · source / mesh checks',7.6)
txt(.33,.26,'Limits',7.8,'bold')
txt(1.49,.26,'Path-sampled extrema; no mechanical-stability test',7.6,color=MUTED)

for suffix in ('pdf','png'):
    fig.savefig(OUT/f'workflow.{suffix}',dpi=300)
plt.close(fig)
print(OUT/'workflow.pdf'); print(OUT/'workflow.png')
