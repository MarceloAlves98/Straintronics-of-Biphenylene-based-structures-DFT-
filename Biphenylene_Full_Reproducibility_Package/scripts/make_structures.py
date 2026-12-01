#!/usr/bin/env python3
"""Reproduce Figure 2 from archived, zero-labelled HSE06 band-input geometries.

No coordinates are optimized or stylized. Fractional FHI-aims coordinates are
converted with the complete recorded lattice, including small shear components.
Periodic copies are displayed for clarity. Bonds are a rendering aid only:
0.75 < d(C,C) < 1.85 A; 0.60 < d(C,H) < 1.30 A; no H-H bonds are drawn.

Usage:
    python scripts/make_structures.py --repo /path/to/Straintronics-repository
Output: figures/structures.pdf, figures/structures.png and
        data/structures_manifest.json (paths, hashes, counts and display choices).
"""
from __future__ import annotations
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb

ROOT = Path(__file__).resolve().parents[1]
PARSER = argparse.ArgumentParser(description=__doc__)
PARSER.add_argument('--repo', type=Path, default=ROOT.parent/'repo')
ARGS = PARSER.parse_args()
REPO = ARGS.repo.resolve()

MODELS = [
    dict(key='sheet', panel='a', label='Biphenylene sheet', formula=r'$\mathrm{C}_{6}$',
         path='AIMS-run/strain/Strain-x/0.0%/input_files_HSE06_tight/input_files/geometry.in',
         periodic=[0,1], repeats=[4,4,1], kind='sheet', expected={'C':6}),
    dict(key='ribbon_armchair', panel='b', label='Armchair ribbon', formula=r'$\mathrm{C}_{48}\mathrm{H}_{2}$',
         path='AIMS-run/ribbons/armchair/strain/0.0%/input_files_HSE06_inter/input_files/geometry.in',
         periodic=[1], repeats=[1,5,1], kind='ribbon', expected={'C':48,'H':2}),
    dict(key='ribbon_zigzag', panel='c', label='Zigzag ribbon', formula=r'$\mathrm{C}_{48}\mathrm{H}_{4}$',
         path='AIMS-run/ribbons/zigzag/strain/0.0%/input_files_HSE06_inter/input_files/geometry.in',
         periodic=[1], repeats=[1,5,1], kind='ribbon', expected={'C':48,'H':4}),
    dict(key='tube_armchair', panel='d', label='Armchair nanotube', formula=r'$\mathrm{C}_{48}$',
         path='AIMS-run/nanotubes/armchair/strain/0.0%/input_files_HSE06_inter/input_files/geometry.in',
         periodic=[2], repeats=[1,1,5], kind='tube', expected={'C':48}),
    dict(key='tube_zigzag', panel='e', label='Zigzag nanotube', formula=r'$\mathrm{C}_{48}$',
         path='AIMS-run/nanotubes/zigzag/strain/0.0%/input_files_HSE06_inter/input_files/geometry.in',
         periodic=[2], repeats=[1,1,5], kind='tube', expected={'C':48}),
]

def parse_geometry(path):
    lattice=[]; fractional=[]; cartesian=[]; species=[]; modes=[]
    for raw in path.read_text().splitlines():
        line=raw.split('#',1)[0].split()
        if not line: continue
        if line[0]=='lattice_vector': lattice.append([float(x) for x in line[1:4]])
        elif line[0] in ('atom_frac','atom'):
            cartesian.append([float(x) for x in line[1:4]])
            species.append(line[4]); modes.append(line[0])
    lattice=np.asarray(lattice)
    points=np.asarray(cartesian)
    assert lattice.shape==(3,3)
    for i,mode in enumerate(modes):
        if mode=='atom_frac': points[i]=points[i]@lattice
    return lattice, points, np.asarray(species)

def replicate(lattice,points,species,repeats):
    coords=[]; elements=[]
    for i in range(repeats[0]):
        for j in range(repeats[1]):
            for k in range(repeats[2]):
                coords.extend(points+np.array([i,j,k])@lattice)
                elements.extend(species)
    return np.asarray(coords),np.asarray(elements)

def render_bonds(points,species):
    bonds=[]
    for i in range(len(points)):
        dist=np.linalg.norm(points[i+1:]-points[i],axis=1)
        for j0,d in enumerate(dist):
            j=i+j0+1; pair={species[i],species[j]}
            if (pair=={'C'} and 0.75<d<1.85) or (pair=={'C','H'} and 0.60<d<1.30):
                bonds.append((i,j))
    return np.asarray(bonds,dtype=int)

NAVY='#12263F'; TEAL='#087F8C'; MUTED='#526277'; HGRAY='#D6DEE3'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,
                    'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':0.5})
fig=plt.figure(figsize=(7.2,4.5),facecolor='white')
# Sheet spans both rows; the four one-dimensional models form a 2x2 array.
slots={
    'sheet': [0.025,0.19,0.285,0.65],
    'ribbon_armchair':[0.34,0.57,0.30,0.32],
    'ribbon_zigzag':[0.675,0.57,0.30,0.32],
    'tube_armchair':[0.34,0.11,0.30,0.31],
    'tube_zigzag':[0.675,0.11,0.30,0.31],
}
manifest=[]
for spec in MODELS:
    archived_source=REPO/spec['path']
    bundled_source=ROOT/'data'/'structures_inputs'/(spec['key']+'.geometry.in')
    src=archived_source if archived_source.exists() else bundled_source
    if archived_source.exists():
        bundled_source.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(archived_source,bundled_source)
    lat,p,s=parse_geometry(src)
    count=dict(Counter(s)); assert count==spec['expected'],(src,count)
    coords,elements=replicate(lat,p,s,spec['repeats'])
    center=coords.mean(axis=0); centered=coords-center
    if spec['kind']=='tube':
        # Orthographic view, tilted 24 degrees to expose the hollow cross section.
        t=np.deg2rad(24.)
        basis=np.array([[0,np.sin(t),np.cos(t)],[1,0,0],[0,np.cos(t),-np.sin(t)]])
    else: basis=np.eye(3)
    projection=centered@basis.T
    xy=projection[:,:2]; depth=projection[:,2]
    bonds=render_bonds(coords,elements)
    box=slots[spec['key']]; ax=fig.add_axes(box)
    ax.set_aspect('equal'); ax.axis('off')
    if spec['kind']=='tube':
        dmin,dmax=float(depth.min()),float(depth.max())
        norm=(depth-dmin)/max(dmax-dmin,1e-8)
    else: norm=np.full(len(depth),0.8)
    zorder=np.argsort(norm)
    for k in range(16):
        lo=k/16; hi=(k+1)/16
        if len(bonds):
            bn=norm[bonds].mean(axis=1)
            mask=(bn>=lo)&((bn<hi) if k<15 else (bn<=hi))
            if mask.any():
                tint=0.28+0.72*(lo+hi)/2
                bond_rgb=(1-tint)*np.ones(3)+tint*np.array(to_rgb(MUTED))
                ax.add_collection(LineCollection(xy[bonds[mask]],colors=[bond_rgb],linewidths=0.72,
                                                 zorder=2*k))
        mask=(norm>=lo)&((norm<hi) if k<15 else (norm<=hi))
        for el in ('C','H'):
            ids=np.flatnonzero(mask&(elements==el))
            if not len(ids): continue
            tint=0.36+0.64*(lo+hi)/2 if spec['kind']=='tube' else 1.
            base=np.array(to_rgb(TEAL if el=='C' else HGRAY))
            color=(1-tint)*np.ones(3)+tint*base
            ax.scatter(xy[ids,0],xy[ids,1],s=9.2 if el=='C' else 7.0,c=[color],
                       edgecolors=NAVY if el=='C' else '#8C9BA7',linewidths=.25,zorder=2*k+1)
    extent=xy.max(axis=0)-xy.min(axis=0)
    pad=max(extent)*.07
    ax.set_xlim(xy[:,0].min()-pad,xy[:,0].max()+pad)
    ax.set_ylim(xy[:,1].min()-pad,xy[:,1].max()+pad)
    x0,y0,w,h=box
    title_y=(0.945 if spec['kind']=='ribbon' else 0.48 if spec['kind']=='tube' else 0.945)
    fig.text(x0,title_y,spec['panel'],color=NAVY,fontsize=10.2,fontweight='bold',ha='left')
    fig.text(x0+.025,title_y,spec['label'],color=NAVY,fontsize=8.8,fontweight='bold',ha='left')
    if spec['kind']=='sheet':
        info=spec['formula']+f"  |  $a$ = {np.linalg.norm(lat[0]):.3f} Å"
        fig.text(x0+.025,title_y-.043,info,color=MUTED,fontsize=7.2)
        fig.text(x0+.025,title_y-.080,f"$b$ = {np.linalg.norm(lat[1]):.3f} Å",color=MUTED,fontsize=7.2)
        # Outline one primitive cell, using the actual skewed lattice vectors.
        corners=np.array([lat[0]+lat[1],2*lat[0]+lat[1],2*lat[0]+2*lat[1],lat[0]+2*lat[1],lat[0]+lat[1]])
        corners[:,2]=p[:,2].mean()
        cp=(corners-center)@basis.T
        ax.plot(cp[:,0],cp[:,1],color='#B07836',lw=.9,ls=(0,(3,2)),zorder=40)
        # Periodic axes in a small, separate native-coordinate key.
        ax2=fig.add_axes([.075,.08,.18,.12]); ax2.axis('off');ax2.set_xlim(-.1,1.4);ax2.set_ylim(-.3,1.2)
        ax2.annotate('',(1.0,0),(0,0),arrowprops=dict(arrowstyle='->',lw=.9,color=NAVY))
        ax2.annotate('',(0,1.0),(0,0),arrowprops=dict(arrowstyle='->',lw=.9,color=NAVY))
        ax2.text(1.05,0,'$a$, $x$',ha='left',va='center',fontsize=7,color=NAVY)
        ax2.text(0,1.07,'$b$, $y$',ha='center',va='bottom',fontsize=7,color=NAVY)
        fig.text(.032,.04,'Dashed outline: one primitive cell',fontsize=6.5,color=MUTED)
    else:
        axis_index=spec['periodic'][0]
        info=spec['formula']+f"  |  axial period {np.linalg.norm(lat[axis_index]):.3f} Å"
        fig.text(x0+.025,title_y-.043,info,color=MUTED,fontsize=7.1)
        # Arrow uses projected lattice direction. Put the key beneath the atoms.
        v=lat[axis_index]@basis.T
        v2=v[:2]/np.linalg.norm(v[:2])
        if spec['kind']=='ribbon':
            ax.annotate('',xy=(1.015,.72),xytext=(1.015,.28),xycoords='axes fraction',
                        arrowprops=dict(arrowstyle='<->',lw=.85,color=NAVY),annotation_clip=False)
            ax.text(1.045,.5,'axis',transform=ax.transAxes,rotation=90,ha='center',va='center',fontsize=6.7,color=MUTED)
        else:
            ax.annotate('',xy=(.69,-.08),xytext=(.31,-.08),xycoords='axes fraction',
                        arrowprops=dict(arrowstyle='<->',lw=.85,color=NAVY),annotation_clip=False)
            ax.text(.5,-.16,'axis',transform=ax.transAxes,ha='center',va='top',fontsize=6.7,color=MUTED)
    manifest.append(dict(key=spec['key'],label=spec['label'],
                         source_path=spec['path'],bundled_source_path=str(bundled_source.relative_to(ROOT)),
                         source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
                         atoms_per_input_cell=count,lattice_vectors_angstrom=lat.tolist(),
                         periodic_lattice_indices_0_based=spec['periodic'],display_repeats=spec['repeats'],
                         displayed_atom_count=len(coords),orthographic_projection_basis=basis.tolist(),
                         display_bond_count=len(bonds)))

# Small shared species key without decorative framing.
fig.text(.91,.032,'C',fontsize=7,color=TEAL,ha='right',fontweight='bold')
fig.text(.951,.032,'H',fontsize=7,color='#8C9BA7',ha='right',fontweight='bold')
out=ROOT/'figures';out.mkdir(exist_ok=True)
fig.savefig(out/'structures.pdf',facecolor='white')
fig.savefig(out/'structures.png',dpi=300,facecolor='white')
plt.close(fig)
(ROOT/'data').mkdir(exist_ok=True)
(ROOT/'data'/'structures_manifest.json').write_text(json.dumps({
    'description':'Exact coordinate rendering of zero-labelled band-input geometries; not newly optimized.',
    'bond_rendering_rule_angstrom':{'C-C':[0.75,1.85],'C-H':[0.60,1.30],'H-H':'not drawn'},
    'note':'Armchair/zigzag labels follow repository naming; displayed images use different scales. Repeated atoms illustrate periodicity, not larger DFT simulation cells.',
    'models':manifest},indent=2)+'\n')
print(json.dumps({'pdf':str(out/'structures.pdf'),'png':str(out/'structures.png'),
                  'source_counts':{m['key']:m['atoms_per_input_cell'] for m in manifest}},indent=2))
