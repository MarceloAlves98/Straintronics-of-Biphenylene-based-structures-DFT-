#!/usr/bin/env python3
"""Circular graphical abstract. Run with --outdir ./figures.
Optional --reference-structures points to the original structures_v2.png for preview crops.
Individual VESTA paths take precedence.
"""
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Circle, FancyArrowPatch
from PIL import Image
IMAGE_PATHS = {
    'sheet': '/mnt/c/Users/marce/Documents/Straintronics-of-Biphenylene-based-structures-DFT-/AIMS-run/strain/Strain-x/0.0%/input_files_HSE06_tight/input_files/geometry.jpg',
    'armchair_tube': '/mnt/c/Users/marce/Documents/Straintronics-of-Biphenylene-based-structures-DFT-/AIMS-run/nanotubes/armchair/strain/0.0%/input_files_HSE06_inter/input_files/geometry_4x1.jpg',
    'zigzag_tube': '/mnt/c/Users/marce/Documents/Straintronics-of-Biphenylene-based-structures-DFT-/AIMS-run/nanotubes/zigzag/strain/0.0%/input_files_HSE06_inter/input_files/geometry_4x1.jpg',
    'armchair_ribbon': '/mnt/c/Users/marce/Documents/Straintronics-of-Biphenylene-based-structures-DFT-/AIMS-run/ribbons/armchair/strain/0.0%/input_files_HSE06_inter/input_files/geometry.jpg',
    # TODO: Replace with your actual zigzag ribbon file (original script repeated armchair).
    'zigzag_ribbon': '/mnt/c/Users/marce/Documents/Straintronics-of-Biphenylene-based-structures-DFT-/AIMS-run/ribbons/zigzag/strain/0.0%/input_files_HSE06_inter/input_files/geometry.jpg',
}

# Default output directory: edit here.
OUTDIR = Path(__file__).resolve().parent / 'figures'
CROPS = {'sheet':(0.035,.13,.24,.405),'armchair_tube':(.315,.17,.50,.35),'zigzag_tube':(.665,.17,.87,.365),'armchair_ribbon':(.09,.69,.474,.925),'zigzag_ribbon':(.585,.64,.915,.925)}
NAVY='#203449'; TEAL='#117B83'; ORANGE='#C16C31'
plt.rcParams.update({'font.family':['Lato','DejaVu Sans'],'pdf.fonttype':42})
def text(ax,x,y,s,size=10,**kw):
    ax.text(x,y,s,ha='center',va='center',fontsize=size,color=kw.pop('color',NAVY),**kw)
def geom(ax,key,x,y,w,h,ref):
    path=Path(IMAGE_PATHS[key]); im=None
    if path.is_file(): im=Image.open(path).convert('RGBA')
    elif ref and ref.is_file():
        src=Image.open(ref).convert('RGBA'); a,b,c,d=CROPS[key]; im=src.crop((int(a*src.width),int(b*src.height),int(c*src.width),int(d*src.height)))
    if im is None:
        text(ax,x,y,'VESTA image',8,color='#60778A'); return
    arr=np.array(im); mask=np.min(arr[:,:,:3],axis=2)>245; arr[mask,3]=0
    box=Image.fromarray(arr).getbbox()
    if box: arr=np.array(Image.fromarray(arr).crop(box))
    ih,iw=arr.shape[:2]; scale=min(w/iw,h/ih); dw,dh=iw*scale,ih*scale
    ax.imshow(arr,extent=(x-dw/2,x+dw/2,y-dh/2,y+dh/2),zorder=4,interpolation='lanczos')
def arc_label(ax,s,angle,r=4.75):
    # Individual characters follow the circumference; lower labels read upright.
    direction=-1 if angle==90 else 1
    step=2.15
    for i,ch in enumerate(s):
        a=angle+direction*(i-(len(s)-1)/2)*step
        rot=a-90 if direction==-1 else a+90
        text(ax,r*np.cos(np.deg2rad(a)),r*np.sin(np.deg2rad(a)),ch,11.5,rotation=rot,color='white',weight='bold',zorder=8)

def draw(ref):
    fig,ax=plt.subplots(figsize=(9,9)); fig.subplots_adjust(0,0,1,1); ax.set(xlim=(-5.15,5.15),ylim=(-5.15,5.15),aspect='equal'); ax.axis('off')
    for a,b,fill,edge in [(30,150,'#EAF3F8','#477D9D'),(150,270,'#F2F1F7','#7663A1'),(270,390,'#EFF7ED','#608D62')]:
        ax.add_patch(Wedge((0,0),5,a,b,width=3.55,facecolor=fill,edgecolor='white',lw=2))
        ax.add_patch(Wedge((0,0),5,a,b,width=.53,facecolor=edge,edgecolor='white',lw=2))
    arc_label(ax,'1D STRUCTURAL DERIVATIVES',90); arc_label(ax,'STRUCTURAL DEFORMATION',210); arc_label(ax,'ELECTRONIC RESPONSE',330)
    ax.add_patch(Circle((0,0),1.45,facecolor='white',edgecolor='#477D9D',lw=2.2,zorder=3))
    geom(ax,'sheet',0,.19,2.25,1.85,ref); text(ax,0,-.98,'2D biphenylene sheet',11,weight='bold',zorder=7)
    for key,x,y,label in [('armchair_ribbon',-1.22,3.55,'Armchair ribbon'),('zigzag_ribbon',-2.05,2.25,'Zigzag ribbon'),('armchair_tube',1.22,3.55,'Armchair tube'),('zigzag_tube',2.05,2.25,'Zigzag tube')]:
        geom(ax,key,x,y,1.8,.85,ref); text(ax,x,y-.55,label,9,weight='bold')
        a=np.arctan2(y,x); start=(1.48*np.cos(a),1.48*np.sin(a)); end=(x*.77,y*.77)
        ax.add_patch(FancyArrowPatch(start,end,arrowstyle='-|>',mutation_scale=12,color='#477D9D',lw=1.8,zorder=2))
    text(ax,-3.15,.85,'Uniaxial strain',12,weight='bold')
    for y,sgn,label in [(.37,1,'Tension'),(-.25,-1,'Compression')]:
        text(ax,-3.15,y,label,9)
        for side in [-1,1]:
            x=-3.15+side*.82; ax.add_patch(FancyArrowPatch((x-side*sgn*.22,y),(x+side*sgn*.22,y),arrowstyle='-|>',mutation_scale=12,color='#7663A1',lw=2.2))
    # Conceptual normalized trends, explicitly not numerical data.
    x=np.linspace(0,1,200); X=-3.35+2.35*x; Y=-2.78
    ax.plot([-3.35,-3.35,-1.0],[-1.05,Y,Y],color=NAVY,lw=1.2)
    ax.plot(X,Y+.12+1.48*x**1.4,color='#7663A1',lw=2.5)
    g=1.35*np.exp(-((x-.53)/.30)**2); ax.plot(X,Y+g,color=TEAL,lw=2.5)
    ax.plot([X[106]]*2,[Y,Y+g[106]],ls=':',color=NAVY,lw=1)
    text(ax,-2.17,-2.98,'Strain',9); text(ax,-2.17,-3.22,'Schematic trends',8,color='#7663A1')
    text(ax,-2.0,-3.49,'Bond-length diversity',9,color='#7663A1',weight='bold'); text(ax,-1.65,-3.73,'Sampled separation',9,color=TEAL,weight='bold')
    # Schematic indirect separation with distinct extrema.
    text(ax,3.05,.82,'Band-edge competition',11,weight='bold')
    k=np.linspace(0,1,160); X=1.85+2.25*k; Y=-.9
    v=.48-.65*(k-.22)**2; c=.73+.65*(k-.78)**2
    ax.plot([1.85,1.85,4.1],[.48,Y,Y],color=NAVY,lw=1.1)
    ax.plot(X,Y+v,color=TEAL,lw=2.4); ax.plot(X,Y+c,color=ORANGE,lw=2.4)
    ax.hlines([Y+.48,Y+.73],2.35,3.6,color=NAVY,linestyle=':',lw=.8)
    ax.add_patch(FancyArrowPatch((3.0,Y+.48),(3.0,Y+.73),arrowstyle='<->',mutation_scale=10,color=NAVY,lw=1.1))
    text(ax,3,-1.1,'Schematic indirect separation',8)
    text(ax,2.45,-1.5,'Armchair nanoribbon',10,weight='bold')
    text(ax,2.35,-1.87,'0.386 eV',17,weight='bold',color='#326B38'); text(ax,2.35,-2.13,'Peak sampled separation',8.5)
    text(ax,1.9,-2.52,'18.6% lower energy cost',11,weight='bold',color='#326B38'); text(ax,1.9,-2.77,'0.200 eV target vs. peak',8.5)
    text(ax,1.15,-3.23,'~490× entropy reduction',11,weight='bold',color='#326B38'); text(ax,1.15,-3.48,'Peak vs. zero strain · 300 K',8.5)
    return fig
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--outdir',type=Path,default=OUTDIR); p.add_argument('--reference-structures',type=Path,default=Path(__file__).resolve().parent/'structures_v2.png'); args=p.parse_args(); args.outdir.mkdir(parents=True,exist_ok=True)
    fig=draw(args.reference_structures)
    for ext in ('pdf','png','jpg'): fig.savefig(args.outdir/f'graphical_abstract_circular_v2.{ext}',dpi=600,facecolor='white')
    plt.close(fig)
