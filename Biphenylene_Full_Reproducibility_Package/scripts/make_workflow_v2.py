#!/usr/bin/env python3
"""Publication-style BPN workflow with enhanced panel outlines with actual geometry and band images and a highlighted 1% strain step.

Edit IMAGE_PATHS and provide the archived band NPZ; run:
    python make_workflow_v3_direct_bands.py --band-data ./data/frontier_bands.npz --outdir ./figures

The PNG is rasterized at 600 dpi. Text, lines and boxes remain vector in PDF/SVG.
"""
from pathlib import Path
import argparse
import warnings
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
from PIL import Image, ImageChops
import numpy as np

# --------------------------- USER CONFIGURATION ---------------------------
IMAGE_PATHS = {
    'sheet': '/mnt/c/Users/marce/Documents/Straintronics-of-Biphenylene-based-structures-DFT-/AIMS-run/strain/Strain-x/0.0%/input_files_HSE06_tight/input_files/geometry.jpg',
    'armchair_tube': '/mnt/c/Users/marce/Documents/Straintronics-of-Biphenylene-based-structures-DFT-/AIMS-run/nanotubes/armchair/strain/0.0%/input_files_HSE06_inter/input_files/geometry_4x1.jpg',
    'zigzag_tube': '/mnt/c/Users/marce/Documents/Straintronics-of-Biphenylene-based-structures-DFT-/AIMS-run/nanotubes/zigzag/strain/0.0%/input_files_HSE06_inter/input_files/geometry_4x1.jpg',
    'armchair_ribbon': '/mnt/c/Users/marce/Documents/Straintronics-of-Biphenylene-based-structures-DFT-/AIMS-run/ribbons/armchair/strain/0.0%/input_files_HSE06_inter/input_files/geometry.jpg',
    # TODO: Replace with your actual zigzag ribbon file (original script repeated armchair).
    'zigzag_ribbon': '/mnt/c/Users/marce/Documents/Straintronics-of-Biphenylene-based-structures-DFT-/AIMS-run/ribbons/zigzag/strain/0.0%/input_files_HSE06_inter/input_files/geometry.jpg',
}
# Plot directly from the arrays produced by make_electronic_figures_v2(1).py.
# These keys correspond to the zero-strain sheet and zigzag ribbon.
BAND_SPECS = {
    'sheet': ('sheet_x_strain_0', '2D sheet'),
    'ribbon': ('ribbons_zigzag_compression_0', 'Zigzag ribbon'),
}
BAND_TEAL = '#087F8C'
BAND_ORANGE = '#C16C31'
BAND_GRAY = '#94A3AC'
BAND_NAVY = '#12263F'
BAND_YLIM = (-1.2, 1.2)

FONT_FAMILY = 'Lato'     # Falls back to DejaVu Sans if Lato is not installed
PNG_DPI = 600
AUTO_TRIM_WHITE = True
GEOMETRY_FILL = 0.96
BAND_FILL = 0.94
# -------------------------------------------------------------------------

NAVY = '#182B42'
TEAL = '#117B83'
INDIGO = '#536B9B'
MUTED = '#627184'
RULE = '#DCE4E9'
BG = '#FFFFFF'
TEAL_PALE = '#F1F8F7'
INDIGO_PALE = '#F4F6FB'

STRUCTURES = [
    ('sheet', 'BPN sheet'),
    ('armchair_tube', 'Armchair nanotube'),
    ('zigzag_tube', 'Zigzag nanotube'),
    ('armchair_ribbon', 'Armchair nanoribbon'),
    ('zigzag_ribbon', 'Zigzag nanoribbon'),
]

def configure():
    from matplotlib import font_manager
    available = {f.name for f in font_manager.fontManager.ttflist}
    font = FONT_FAMILY if FONT_FAMILY in available else 'DejaVu Sans'
    plt.rcParams.update({
        'font.family': font, 'font.size': 10,
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
        'savefig.facecolor': 'white',
    })
    return font

# Layout compression: edit these two values to tune spacing.
# All boxes, images, labels and connectors are transformed together.
HORIZONTAL_SCALE = 0.86  # overall horizontal compactness
VERTICAL_SCALE = 0.985   # gentle vertical compactness
CENTER_X, CENTER_Y = 54.0, 42.0

# Unified strain panel: (left, bottom, width, height) in layout coordinates.
STRAIN_PANEL = (20.0, 50.0, 68.0, 13.0)

def tx(x): return CENTER_X + (x - CENTER_X) * HORIZONTAL_SCALE
# Compress only the empty vertical corridors around the strain stage.
# The heights of all panels and the spacing of text inside them are preserved.
# Set both to 0 to restore the previous vertical arrangement.
GAP_ABOVE_STRAIN_REDUCTION = 0.0
GAP_BELOW_STRAIN_REDUCTION = 0.0

def compact_strain_y(y):
    upper, lower = 71.0, 63.5  # geometry panel bottom -> strain card top
    upper2, lower2 = 51.0, 44.3  # strain card bottom -> sampling panel top
    a, b = GAP_ABOVE_STRAIN_REDUCTION, GAP_BELOW_STRAIN_REDUCTION
    if y >= upper:
        return y
    if y >= lower:
        return upper - (upper - y) * (upper - lower - a) / (upper - lower)
    if y >= upper2:
        return y + a
    if y >= lower2:
        return upper2 + a - (upper2 - y) * (upper2 - lower2 - b) / (upper2 - lower2)
    return y + a + b

# Lift all stages below the strain card by five layout units.
# This removes unused space without squeezing text inside the DFT panels.
def ty(y):
    adjusted = y + 5.0 if y <= 44.0 else y
    return CENTER_Y + (adjusted - CENTER_Y) * VERTICAL_SCALE

def rounded(ax, x, y, w, h, face, edge='none', lw=0.8, radius=1.1, z=1):
    x, y, w, h = tx(x), ty(y), w * HORIZONTAL_SCALE, h * VERTICAL_SCALE
    patch = FancyBboxPatch((x,y),w,h,
        boxstyle=f'round,pad=0.01,rounding_size={radius}',
        facecolor=face,edgecolor=edge,linewidth=lw,zorder=z)
    ax.add_patch(patch)
    return patch

def label(ax, x, y, s, size=10, color=NAVY, weight='normal', ha='left', va='center', z=6):
    ax.text(tx(x),ty(y),s,fontsize=size,color=color,weight=weight,ha=ha,va=va,zorder=z)

def segment(ax, pts, color=RULE, lw=1.2, z=2):
    xy=np.asarray([(tx(x), ty(y)) for x, y in pts])
    ax.plot(xy[:,0],xy[:,1],color=color,lw=lw,solid_capstyle='round',
            solid_joinstyle='round',zorder=z)

def arrow(ax, p, q, color=TEAL, lw=1.45):
    p, q = (tx(p[0]),ty(p[1])), (tx(q[0]),ty(q[1]))
    ax.add_patch(FancyArrowPatch(p,q,arrowstyle='-|>',mutation_scale=10,
                    linewidth=lw,color=color,shrinkA=0,shrinkB=0,zorder=3))

def resolve(raw):
    if not raw: return None
    p=Path(raw).expanduser()
    return p if p.is_absolute() else Path(__file__).resolve().parent / p

def load_image(raw):
    p=resolve(raw)
    if p is None or not p.is_file():
        return None, p
    with Image.open(p) as src:
        im=src.convert('RGBA')
    if AUTO_TRIM_WHITE:
        alpha=im.getchannel('A')
        if alpha.getextrema()[0] < 255:
            bbox=alpha.point(lambda v:255 if v>8 else 0).getbbox()
        else:
            rgb=Image.new('RGB',im.size,'white')
            rgb.paste(im,mask=alpha)
            diff=ImageChops.difference(rgb,Image.new('RGB',im.size,'white'))
            bbox=diff.convert('L').point(lambda v:255 if v>12 else 0).getbbox()
        if bbox: im=im.crop(bbox)
    return np.asarray(im),p

def place_image(ax, raw, x,y,w,h, title, fill=0.95):
    """Contain image within area, maintaining aspect ratio. No stretching."""
    image, p=load_image(raw)
    if image is None:
        rounded(ax,x+.2,y+.2,w-.4,h-.4,'#F8FAFB','#CAD6DC',.7,.8,z=3)
        label(ax,x+w/2,y+h/2,'INSERT IMAGE',8,MUTED,'bold','center')
        if p: warnings.warn(f'Missing image for {title}: {p}')
        return
    x, y, w, h = tx(x), ty(y), w * HORIZONTAL_SCALE, h * VERTICAL_SCALE
    ih,iw=image.shape[:2]
    scale=min(w*fill/iw,h*fill/ih)
    dw,dh=iw*scale,ih*scale
    cx,cy=x+w/2,y+h/2
    ax.imshow(image,extent=(cx-dw/2,cx+dw/2,cy-dh/2,cy+dh/2),
              interpolation='lanczos',aspect='equal',zorder=5)

def find_band_archive(explicit=None):
    """Locate the archived band arrays; do not run the electronic script on import."""
    if explicit is not None:
        path = Path(explicit).expanduser().resolve()
        if not path.is_file():
            raise FileNotFoundError(f'Band archive not found: {path}')
        return path
    here = Path(__file__).resolve().parent
    candidates = [here / 'data' / 'frontier_bands.npz',
                  here.parent / 'data' / 'frontier_bands.npz']
    for path in candidates:
        if path.is_file():
            return path
    raise FileNotFoundError(
        'Could not find data/frontier_bands.npz. Pass '
        '--band-data /path/to/data/frontier_bands.npz. '
        'The electronic script must have exported this archive first.')


def add_band_plot(ax, band_data, key, x, y, w, h):
    """Embed a real, vector Matplotlib band plot inside the workflow panel."""
    archive_key, description = BAND_SPECS[key]
    if archive_key not in band_data:
        raise KeyError(f'Missing {archive_key!r} in the band archive ({description})')
    bands = band_data[archive_key]
    if bands.ndim != 2 or bands.shape[1] < 11:
        raise ValueError(f'Unexpected shape for {archive_key}: {bands.shape}')
    k = bands[:, 0]
    energies = bands[:, 1:11]
    # Coordinates are transformed through the existing workflow layout system.
    inset = ax.inset_axes([tx(x), ty(y), w * HORIZONTAL_SCALE,
                           h * VERTICAL_SCALE], transform=ax.transData,
                          facecolor='white', zorder=6)
    for j in range(energies.shape[1]):
        highlighted = j in (4, 5)
        inset.plot(k, energies[:, j],
                   color=BAND_TEAL if j == 4 else BAND_ORANGE if j == 5 else BAND_GRAY,
                   lw=1.15 if highlighted else 0.5,
                   alpha=1.0 if highlighted else 0.7)
    inset.axhline(0, color=BAND_NAVY, ls='--', lw=0.65)
    inset.set_xlim(float(np.min(k)), float(np.max(k)))
    inset.set_ylim(*BAND_YLIM)
    if key == 'sheet':
        segments_key = archive_key + '_segments'
        if segments_key not in band_data:
            raise KeyError(f'Missing sheet path segments: {segments_key}')
        ticks = np.r_[0, band_data[segments_key]]
        inset.set_xticks(ticks, [r'$\Gamma$', 'X', 'S', 'Y', r'$\Gamma$'])
    else:
        inset.set_xticks([0, 0.5], [r'$\Gamma$', 'Z'])
    inset.tick_params(axis='both', which='major', direction='in',
                      top=True, right=True, length=2.3, width=0.65,
                      labelsize=5.3, pad=1.5)
    inset.set_ylabel(r'$E-E_F$ (eV)', fontsize=5.7, labelpad=1.0)
    for spine in inset.spines.values():
        spine.set_visible(True)
        spine.set_color('#26323B')
        spine.set_linewidth(0.7)
    inset.grid(False)
    return inset


def draw(fig, ax, band_data):
    """Taller editorial layout: geometry → strain-step spotlight → two DFT routes."""
    # Taller layout: extra vertical breathing room between stages.
    # Header
    label(ax,5,90.0,'BPN strain engineering',17,NAVY,'bold')
    label(ax,103,90.0,'COMPUTATIONAL WORKFLOW',8,TEAL,'bold','right')
    segment(ax,[(5,87.9),(103,87.9)],RULE,1)

    # Stage 1: five geometries, with a generous, balanced image gallery.
    label(ax,5,85.7,'01',9,TEAL,'bold')
    label(ax,11,85.7,'Structural models',12,NAVY,'bold')
    label(ax,103,85.7,'2D sheet  /  1D derivatives',8.8,MUTED,ha='right')
    rounded(ax,5,71.0,98,13.5,'#FFFFFF',edge='#8397A5',lw=2.0,radius=1.3)
    left,gap,total=7.0,1.1,94.0
    cell=(total-4*gap)/5
    for i,(key,title) in enumerate(STRUCTURES):
        x=left+i*(cell+gap)
        place_image(ax,IMAGE_PATHS[key],x,74.3,cell,8.8,title,GEOMETRY_FILL)
        label(ax,x+cell/2,72.7,title,8.3,NAVY,'medium','center')

    # Stage 2: unified strain specification and axial sampling.
    # All explanatory text lives INSIDE this single panel.
    # Adjust STRAIN_PANEL below to resize/reposition the entire stage.
    strain_x, strain_y, strain_w, strain_h = STRAIN_PANEL
    strain_top = strain_y + strain_h
    arrow(ax, (54, 70.5), (54, strain_top + 0.35), TEAL, lw=1.65)
    rounded(ax, strain_x, strain_y, strain_w, strain_h,
            '#FFFFFF', edge='#8EBFC2', lw=1.7, radius=1.3)

    # Compact one-row panel: title, strain-step badge, and sampling progression.
    label(ax, strain_x + 2.7, strain_top - 2.5, '02', 9, TEAL, 'bold')
    label(ax, strain_x + 8.2, strain_top - 2.5,
          'Incremental axial strain', 11.0, NAVY, 'bold')

    rounded(ax, strain_x + 2.7, strain_y + 1.5, 17.5, 6.6,
            '#E7F3F2', edge='#9DC8C9', lw=1.1, radius=0.9)
    label(ax, strain_x + 11.45, strain_y + 6.2,
          'STRAIN STEP', 7.5, TEAL, 'bold', 'center')
    label(ax, strain_x + 11.45, strain_y + 3.45,
          '1%', 19.5, TEAL, 'bold', 'center')

    label(ax, strain_x + 23.0, strain_y + 7.6,
          'AXIAL STRAIN SAMPLING', 8.3, INDIGO, 'bold')
    label(ax, strain_x + 23.0, strain_y + 4.9,
          '0%  →  1%  →  2%  →  …', 10.8, NAVY)
    label(ax, strain_x + 23.0, strain_y + 2.35,
          'Δε = 0.01  ·  successive geometries', 8.4, MUTED)

    # Split directly from the unified panel to the 2D/1D calculation routes.
    junction_y = 39.1
    arrow(ax, (54, strain_y - 0.2), (54, junction_y), TEAL, lw=1.6)
    segment(ax, [(31.0, junction_y), (77.0, junction_y)], TEAL, 1.45)
    arrow(ax, (31.0, junction_y), (31.0, 36.95), TEAL, lw=1.55)
    arrow(ax, (77.0, junction_y), (77.0, 36.95), INDIGO, lw=1.55)

    # DFT branches. Each band image has a full-width display area.
    for cx,col,tint,stage,method,spec,key,caption in [
        (31.0,TEAL,TEAL_PALE,'2D SHEET','PBE → HSE06 light relaxation',
         'HSE06 tight','sheet','Representative sheet spectrum'),
        (77.0,INDIGO,INDIGO_PALE,'1D DERIVATIVES','PBE light-relaxed geometry',
         'HSE06 intermediate','ribbon','Representative zigzag ribbon spectrum'),
    ]:
        x=cx-20.5
        # Accent bar is clipped to the rounded panel so it cannot protrude.
        px, py = tx(x), ty(11.5)
        pw = 41 * HORIZONTAL_SCALE
        ph = ty(36.7) - py
        panel = FancyBboxPatch((px, py), pw, ph,
            boxstyle='round,pad=0.01,rounding_size=1.2',
            facecolor=tint, edgecolor='none', zorder=1)
        ax.add_patch(panel)
        bar = Rectangle((px, py), 0.65 * HORIZONTAL_SCALE, ph,
                        facecolor=col, edgecolor='none', zorder=2)
        bar.set_clip_path(panel)
        ax.add_patch(bar)
        border = FancyBboxPatch((px, py), pw, ph,
            boxstyle='round,pad=0.01,rounding_size=1.2',
            facecolor='none', edgecolor=col, linewidth=1.35, zorder=3)
        ax.add_patch(border)
        label(ax,x+2.2,34.35,stage,11,col,'bold')
        # More vertical room between method rows prevents collisions at journal scale.
        label(ax,x+2.2,32.0,'GEOMETRY RELAXATION',7.3,MUTED,'bold')
        label(ax,x+2.2,30.2,method,8.4,NAVY)
        segment(ax,[(x+2.2,28.9),(x+38.8,28.9)],'#D7E1E6',0.8)
        label(ax,x+2.2,27.3,'ELECTRONIC STRUCTURE',7.3,MUTED,'bold')
        label(ax,x+2.2,25.5,spec,9.0,col,'bold')
        # Reserve a separate caption strip below the x-axis tick labels.
        add_band_plot(ax, band_data, key, x+4.4, 16.0, 32.0, 7.8)
        label(ax,cx,13.0,caption,7.5,MUTED,ha='center')

    # Long, symmetric downward connectors merge into the shared analysis.
    segment(ax,[(31.0,11.5),(31.0,8.9),(77.0,8.9),(77.0,11.5)],TEAL,1.55)
    arrow(ax,(54,8.9),(54,2.05),TEAL,lw=1.55)
    rounded(ax,5,-3.0,98,4.8,NAVY,radius=1.1)
    label(ax,54,0.15,'Paired structural and electronic analysis',11.3,'white','bold','center')
    label(ax,54,-1.7,'Band extrema  ·  site character  ·  geometry  ·  energy cost  ·  electronic thermodynamics',
          8.4,'#DCE8EF',ha='center')

    segment(ax,[(5,-4.15),(103,-4.15)],RULE,0.9)
    label(ax,5,-5.85,'VERIFICATION',7.5,TEAL,'bold')
    label(ax,21,-5.85,'Geometry lineage · completion · band indexing · source / mesh checks',8.2,MUTED)
    label(ax,5,-7.95,'SCOPE',7.5,TEAL,'bold')
    label(ax,21,-7.95,'Path-sampled extrema; no mechanical-stability test',8.2,MUTED)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--outdir',type=Path,default=Path(__file__).resolve().parent/'figures')
    parser.add_argument('--band-data', type=Path, default=None,
                        help='Path to the electronic script data/frontier_bands.npz')
    args=parser.parse_args()
    args.outdir.mkdir(parents=True,exist_ok=True)
    configure()
    fig,ax=plt.subplots(figsize=(7.7,7.6),facecolor=BG)
    fig.subplots_adjust(0,0,1,1)
    ax.set_xlim(3,105);ax.set_ylim(-4.8,93);ax.set_aspect('equal');ax.axis('off')
    band_archive = find_band_archive(args.band_data)
    with np.load(band_archive) as band_data:
        draw(fig, ax, band_data)
    #for ext in ('pdf','svg','png'):
    #    target=args.outdir/f'workflow_v2.{ext}'
    #    fig.savefig(target,dpi=PNG_DPI if ext=='png' else 300,facecolor='white')
    #    print('Saved:',target)
    for ext in ('pdf', 'png', 'jpg'):
        target = args.outdir / f'workflow_v3_direct_bands.{ext}'
        fig.savefig(target, dpi=PNG_DPI if ext != 'pdf' else 300,
                    bbox_inches='tight', facecolor='white')
        print('Saved:', target)
    plt.close(fig)

if __name__=='__main__':
    main()
