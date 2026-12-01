#!/usr/bin/env python3
"""Audit archived PBE k-mesh tests; regenerate products from a compact JSON cache.

Usage from the Overleaf root:
    python scripts/analyze_k_convergence.py --repo /path/to/repository
    python scripts/analyze_k_convergence.py  # cached metadata, no repository needed

This is not a basis-set, strained-state, or HSE06 convergence calculation. The
armchair-ribbon series relaxes geometry at every mesh. Energy differences are
normalized by carbon count (not total atom count). No new DFT is performed.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import io
import json
import re
import numpy as np

BASE = Path(__file__).resolve().parents[1]
DATA = BASE / 'data'
FIGURES = BASE / 'figures'
NUM = r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?'
MODELS = ('sheet', 'zigzag_ribbon', 'armchair_ribbon')
NAMES = {'sheet':'Sheet', 'zigzag_ribbon':'Zigzag ribbon', 'armchair_ribbon':'Armchair ribbon'}


def fnum(s):
    return float(s.replace('D', 'E').replace('d', 'e'))


def matches(pattern, text):
    return re.findall(pattern, text, re.M)


def last_float(pattern, text, default=None):
    found = matches(pattern, text)
    return fnum(found[-1]) if found else default


def energy(label, text):
    # Both compact single-eV lines and Hartree/eV component lines occur.
    found = matches(r'^\s*\|\s*' + re.escape(label) + r'\s*:\s*(.*?)\s+eV(?:\s|$)', text)
    if not found:
        raise ValueError('Missing energy field: ' + label)
    return fnum(re.findall(NUM, found[-1])[-1])


def active_lines(block):
    return [' '.join(x.split('#', 1)[0].split()) for x in block.splitlines()
            if x.split('#', 1)[0].strip() and set(x.strip())!={'-'}]


def input_block(text, name):
    start = text.index(f'Parsing {name} (first pass')
    end = text.index(f'Completed first pass over input file {name}', start)
    fragment = text[start:end]
    header_end = re.search(r'^\s*-{20,}\s*$', fragment, re.M)
    return fragment[header_end.end():]


def geometry(block):
    lines = [x.split() for x in active_lines(block)]
    cell = np.array([[fnum(v) for v in x[1:4]] for x in lines if x[0]=='lattice_vector'])
    atom_lines = [x for x in lines if x[0] in ('atom', 'atom_frac')]
    if cell.shape != (3,3) or not atom_lines:
        raise ValueError('Incomplete echoed geometry')
    xyz = np.array([[fnum(v) for v in x[1:4]] for x in atom_lines])
    for i, x in enumerate(atom_lines):
        if x[0]=='atom_frac':
            xyz[i] = xyz[i] @ cell
    species = [x[4] for x in atom_lines]
    content = {'cell_A':cell.tolist(), 'cartesian_A':xyz.tolist(), 'species':species}
    # Numerical fingerprint at 10^-10 A; raw source SHA256 is separately retained.
    rounded = {'cell_A':cell.round(10).tolist(), 'cartesian_A':xyz.round(10).tolist(), 'species':species}
    content['coordinate_sha256'] = hashlib.sha256(json.dumps(rounded, sort_keys=True).encode()).hexdigest()
    content['constraints'] = [x for x in active_lines(block) if x.startswith('constrain_relaxation ')]
    return content


def full_eigen_tables(text):
    tables = []
    pattern = re.compile(r'^\s*K-point:\s+(\d+) at\s+('+NUM+r')\s+('+NUM+r')\s+('+NUM+r').*?\n\s*\n\s*State\s+Occupation\s+Eigenvalue \[Ha\]\s+Eigenvalue \[eV\]\s*\n', re.M)
    for m in pattern.finditer(text):
        states = []
        for line in text[m.end():].splitlines():
            x = line.split()
            if len(x)!=4 or not x[0].isdigit():
                break
            states.append([int(x[0]), *map(fnum, x[1:])])
        if states:
            tables.append({'k_index':int(m.group(1)), 'k_fractional':list(map(fnum,m.groups()[1:])), 'states':states})
    return tables


def parse_run(path, repo):
    raw = path.read_bytes()
    text = raw.decode('utf-8', errors='replace')
    model = 'sheet' if '/sheet/' in path.as_posix() else ('armchair_ribbon' if '/armchair/' in path.as_posix() else 'zigzag_ribbon')
    folder_n = int(path.parent.name.rsplit('_',1)[1])
    control = active_lines(input_block(text, 'control.in'))
    directives = {}
    for line in control:
        x = line.split(maxsplit=1)
        if x[0] in ('xc','k_grid','relativistic','spin','relax_geometry','relax_unit_cell','occupation_type','sc_accuracy_rho','sc_accuracy_eev','sc_accuracy_etot','sc_accuracy_forces'):
            directives[x[0]] = x[1] if len(x)>1 else ''
    grid = list(map(int, directives['k_grid'].split()))
    expected_grid = [folder_n,folder_n,1] if model=='sheet' else [1,folder_n,1]
    if grid != expected_grid or directives.get('xc') != 'pbe':
        raise ValueError(f'Unexpected executed grid/functional in {path}')
    initial = geometry(input_block(text, 'geometry.in'))
    is_relax = 'relax_geometry' in directives
    if is_relax:
        final_block = text.rsplit('Final atomic structure:',1)[1].split('Fractional coordinates:',1)[0]
        final = geometry(final_block)
        final_source = 'Final atomic structure, Cartesian output (8 decimal places)'
    else:
        final = initial
        final_source = 'Unchanged executed input; relaxation not requested'
    nc = initial['species'].count('C')
    nh = initial['species'].count('H')
    ne = last_float(r'Formal number of electrons \(from input files\)\s*:\s*('+NUM+r')',text)
    if ne != 6*nc+nh or initial['species'] != final['species']:
        raise ValueError(f'Electron/species check failed: {path}')
    spin = int(last_float(r'Number of spin channels\s*:\s*(\d+)',text))
    if spin != 1:
        raise ValueError('Spin-resolved indexing would be required')
    width_initial = last_float(r'Defaulting to Gaussian broadening, width =\s*('+NUM+r')\s*eV',text)
    updates = list(map(fnum, matches(r'Adjusted the occupation broadening width.*?New value:\s*('+NUM+r')\s*eV',text)))
    width_final = updates[-1] if updates else width_initial
    scf_starts = text.count('Begin self-consistency loop:')
    scf_converged = text.count('Self-consistency cycle converged.')
    scf_iterations = int(last_float(r'Number of self-consistency cycles\s*:\s*(\d+)',text))
    maxforce = last_float(r'Maximum force component is\s*('+NUM+r')\s*eV/A',text)
    tables = full_eigen_tables(text)
    if not tables:
        raise ValueError('Missing final eigenvalue diagnostic')
    latest = tables[-1]
    nocc = int(ne/2)
    energies = {int(x[0]):x[3] for x in latest['states']}
    nk = int(last_float(r'Number of k-points\s*:\s*(\d+)',text))
    # Only one table per final SCF is printed in this archive. Do not combine
    # tables from preceding relaxation steps into a putative complete k grid.
    final_tables_complete = nk == 1 and len({t['k_index'] for t in tables})==1
    period_axis = 0 if model=='sheet' else 1
    h0 = np.asarray(initial['cell_A']); h1 = np.asarray(final['cell_A'])
    xyz0 = np.asarray(initial['cartesian_A']); xyz1 = np.asarray(final['cartesian_A'])
    delta_frac = xyz1@np.linalg.inv(h1)-xyz0@np.linalg.inv(h0)
    axes = (0,1) if model=='sheet' else (1,)
    for j in axes:
        delta_frac[:,j] -= np.rint(delta_frac[:,j])
    carbon = np.array(initial['species'])=='C'
    delta = (delta_frac@h1)[carbon]
    delta -= delta.mean(axis=0)
    e = energy('Total energy uncorrected',text)
    corrected = energy('Total energy corrected',text)
    free = energy('Electronic free energy',text)
    row = {
        'model':model, 'folder_n':folder_n, 'mesh_n':max(grid),
        'k_grid':' '.join(map(str,grid)), 'irreducible_k_points':nk,
        'source_log':str(path.relative_to(repo)), 'source_log_sha256':hashlib.sha256(raw).hexdigest(),
        'xc':directives['xc'], 'species_defaults':'light',
        'relativistic':directives.get('relativistic',''), 'spin_channels':spin,
        'occupation_scheme':'gaussian', 'initial_smearing_width_eV':width_initial,
        'final_smearing_width_eV':width_final, 'smearing_auto_adjusted':bool(updates),
        'geometry_relaxed':is_relax, 'relax_unit_cell':directives.get('relax_unit_cell','not requested'),
        'geometry_converged':('Present geometry is converged.' in text) if is_relax else None,
        'force_target_eV_A':fnum(directives['relax_geometry'].split()[-1]) if is_relax else None,
        'final_maximum_force_component_eV_A':maxforce,
        'normal_termination':'Have a nice day.' in text,
        'scf_initializations':scf_starts, 'scf_converged_blocks':scf_converged,
        'all_scf_blocks_converged':scf_starts==scf_converged,
        'final_scf_converged':text.rfind('Self-consistency cycle converged.')>text.rfind('Begin self-consistency loop:'),
        'total_scf_iterations':scf_iterations,
        'nC':nc, 'nH':nh, 'n_atoms':nc+nh, 'n_electrons':int(ne), 'occupied_band_index':nocc,
        'energy_uncorrected_eV':e, 'energy_corrected_eV':corrected, 'electronic_free_energy_eV':free,
        'reported_entropy_correction_eV':energy('Entropy correction',text),
        'derived_correction_eV':corrected-e,
        'energy_midpoint_residual_eV':corrected-(e+free)/2,
        'initial_geometry_sha256':initial['coordinate_sha256'],
        'final_geometry_sha256':final['coordinate_sha256'],
        'initial_period_A':float(np.linalg.norm(h0[period_axis])),
        'final_period_A':float(np.linalg.norm(h1[period_axis])),
        'initial_to_final_period_change_pct':float(100*(np.linalg.norm(h1[period_axis])/np.linalg.norm(h0[period_axis])-1)),
        'carbon_nonaffine_displacement_rms_A':float(np.sqrt(np.mean(np.sum(delta*delta,axis=1)))),
        'full_eigenvalue_tables_in_log':len(tables),
        'distinct_full_table_k_indices':';'.join(map(str,sorted({t['k_index'] for t in tables}))),
        'final_eigenvalue_table_k_index':latest['k_index'],
        'final_eigenvalue_table_n_states':len(latest['states']),
        'final_full_scf_eigenvalue_coverage':final_tables_complete,
        'gamma_band_n_eV':energies[nocc], 'gamma_band_nplus1_eV':energies[nocc+1],
        'gamma_direct_separation_eV':energies[nocc+1]-energies[nocc],
        'full_grid_signed_separation_eV':None,
        'full_grid_gap_status':'unavailable: only Gamma state-indexed tables; occupation-based frontier summaries not used',
    }
    settings_hash = hashlib.sha256('\n'.join(x for x in control if not x.startswith('k_grid ')).encode()).hexdigest()
    row['executed_settings_without_kgrid_sha256'] = settings_hash
    row['effective_scf_rho_threshold'] = last_float(r'\|\s*sc_accuracy_rho\s*=\s*('+NUM+r')',text)
    detail = {'row':row, 'executed_directives':directives,
              'executed_active_control':control, 'initial_geometry':initial,
              'final_geometry':final, 'final_geometry_source':final_source,
              'final_gamma_frontier_states':[x for x in latest['states'] if x[0] in (nocc,nocc+1)],
              'smearing_adjustments_eV':updates}
    return detail


def write_csv(path, rows):
    with path.open('w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)


def derived_rows(records):
    rows = [dict(z['row']) for z in records]
    for model in MODELS:
        group = sorted((r for r in rows if r['model']==model),key=lambda r:r['mesh_n'])
        if [r['mesh_n'] for r in group] != list(range(2,49,2)):
            raise ValueError('Expected 24 actual meshes n=2,...,48 per model')
        ref = group[-1]
        for r in group:
            for src, tag in [('energy_uncorrected_eV','uncorrected'),('energy_corrected_eV','corrected'),('electronic_free_energy_eV','free')]:
                r[f'delta_{tag}_eV_cell_vs_n48'] = r[src]-ref[src]
                r[f'delta_{tag}_meV_per_C_vs_n48'] = 1000*(r[src]-ref[src])/r['nC']
            r['final_period_delta_vs_n48_pct'] = 100*(r['final_period_A']/ref['final_period_A']-1)
            r['initial_geometry_same_as_n48'] = r['initial_geometry_sha256']==ref['initial_geometry_sha256']
            r['final_geometry_same_as_n48'] = r['final_geometry_sha256']==ref['final_geometry_sha256']
    return sorted(rows,key=lambda r:(MODELS.index(r['model']),r['mesh_n']))


def table_tex(rows):
    out = [r'\begin{table}[ht]',r'\centering\small',
           r'\caption{\textbf{Archived PBE mesh tests relative to the finest available mesh.} Differences are signed energies per carbon relative to $n=48$ within each series; $n$ specifies $n\times n\times1$ for the sheet and $1\times n\times1$ for ribbons. $E$ is the uncorrected total energy, $F$ the electronic free energy and $E_{\mathrm{corr}}$ the code\textquotesingle s metal-only zero-broadening estimate. All listed states finish with Gaussian width 0.05~eV and light species defaults. Sheet and zigzag-ribbon geometries are fixed; the armchair ribbon is independently relaxed at every mesh, so its differences include geometry changes. These reference-state PBE checks do not establish strained HSE06 gap or orbital-basis convergence.}\label{tab:k_convergence}',
           r'\begin{tabular}{@{}lrrrr@{}}\toprule',
           r'Model & $n$ & $\delta E$ & $\delta E_{\mathrm{corr}}$ & $\delta F$\\',
           r' & & (meV/C) & (meV/C) & (meV/C)\\\midrule']
    for model in MODELS:
        for r in [z for z in rows if z['model']==model and z['mesh_n'] in (12,24,48)]:
            vals=[r['delta_'+key+'_meV_per_C_vs_n48'] for key in ('uncorrected','corrected','free')]
            out.append(NAMES[model]+f" & {r['mesh_n']} & "+' & '.join(f'{v:+.5f}' if v else '0.00000' for v in vals)+r'\\')
    out += [r'\bottomrule\end{tabular}',r'\end{table}']
    return '\n'.join(out)+'\n'


def figure(rows):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    FRAME_WIDTH = 1.15
    TICK_WIDTH = 1.05
    TICK_LENGTH = 4.0
    TITLE_SIZE = 8.0
    EXPORT_DPI = 600
    PANEL_GAP_X = 0.24
    plt.rcParams.update({
        'font.family': 'DejaVu Sans', 'font.size': 8.5,
        'axes.labelsize': 8.5, 'axes.titlesize': TITLE_SIZE,
        'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5,
        'axes.spines.top': True, 'axes.spines.right': True,
        'axes.linewidth': FRAME_WIDTH, 'axes.edgecolor': '#26323B',
        'xtick.direction': 'in', 'ytick.direction': 'in',
        'xtick.major.width': TICK_WIDTH, 'ytick.major.width': TICK_WIDTH,
        'xtick.major.size': TICK_LENGTH, 'ytick.major.size': TICK_LENGTH,
        'pdf.fonttype': 42, 'ps.fonttype': 42,
        'savefig.facecolor': 'white'
    })
    colors = {'uncorrected':'#087F8C','corrected':'#12263F','free':'#C16C31'}
    labels = {'uncorrected':'Uncorrected E','corrected':'Corrected E','free':'Electronic free energy F'}
    styles = {'uncorrected':'-','corrected':'--','free':':'}
    fig, axes = plt.subplots(1,3,figsize=(7.2,4.0))
    fig.subplots_adjust(left=.105,right=.985,bottom=.23,top=.74,wspace=PANEL_GAP_X)
    for j,(ax,model) in enumerate(zip(axes,MODELS)):
        group = [r for r in rows if r['model']==model]
        x = np.array([r['mesh_n'] for r in group])
        for key in colors:
            y = np.array([r['delta_'+key+'_meV_per_C_vs_n48'] for r in group])
            ax.plot(x,y,styles[key],color=colors[key],lw=1.0,
                    marker='o' if key=='uncorrected' else None,ms=2.4)
        coarse = [r for r in group if r['final_smearing_width_eV']!=.05]
        if coarse:
            ax.scatter([r['mesh_n'] for r in coarse],[r['delta_uncorrected_meV_per_C_vs_n48'] for r in coarse],
                       marker='s',facecolor='white',edgecolor=colors['uncorrected'],s=30,zorder=5)
        ax.axhline(0,color='#94A3AC',lw=.6)
        ax.axvline(24,color='#94A3AC',lw=.7,ls='--',zorder=0)
        ax.set_yscale('symlog',linthresh=.02,linscale=.75)
        ax.margins(y=.14)
        low, high = ax.get_ylim()
        ax.set_yticks([v for v in (-100,-10,-1,-.1,0,.1,1,10,100) if low<=v<=high])
        ax.grid(False)
        ax.set_facecolor('white')
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_linewidth(FRAME_WIDTH)
        ax.tick_params(axis='both', which='both', direction='in', top=True, right=True,
                       width=TICK_WIDTH, length=TICK_LENGTH)
        ax.set_xlim(0,50);ax.set_xticks([2,12,24,36,48])
        ax.set_xlabel(r'Mesh parameter $n$')
        state='Fixed geometry' if model!='armchair_ribbon' else 'Relaxed at each mesh'
        ax.set_title(f'({chr(97+j)})  {NAMES[model]}\n{state}',
                     loc='center', fontweight='normal', fontsize=TITLE_SIZE,
                     color='black', multialignment='center', linespacing=1.4, pad=7)
        if j==0: ax.set_ylabel(r'$\Delta$ energy (meV per carbon)')
        ax.text(.97,.96,r'$n=24$'+'\n'+f"{group[11]['delta_uncorrected_meV_per_C_vs_n48']:+.4f} meV/C",
                transform=ax.transAxes,ha='right',va='top',fontsize=8.2,color=colors['uncorrected'],
                bbox={'facecolor':'white','edgecolor':'none','alpha':.85,'pad':1})
    fig.text(.5,.97,'Archived PBE / light k-mesh tests',ha='center',va='top',fontsize=10,fontweight='bold',color='#12263F')
    fig.legend(handles=[Line2D([0],[0],ls=styles[k],color=colors[k],lw=1.2,label=labels[k]) for k in colors],
               loc='upper center',bbox_to_anchor=(.5,.90),ncol=3,frameon=False,fontsize=8.2,handlelength=2.3,columnspacing=1.3)
    fig.text(.5,.075,'Signed symmetric-log scale; linear within ±0.02 meV/C. Reference: own series at n = 48.',ha='center',fontsize=8,color='#12263F')
    fig.text(.5,.025,'Gaussian width 0.05 eV, except sheet n = 2 and 4 (open squares): 0.01 eV.',ha='center',fontsize=8,color='#12263F')
    FIGURES.mkdir(parents=True, exist_ok=True)
    for ext in ('pdf', 'png', 'jpg'):
        b = io.BytesIO()
        kwargs = {'format': ext, 'facecolor': 'white', 'bbox_inches': 'tight'}
        if ext != 'pdf':
            kwargs['dpi'] = EXPORT_DPI
        if ext == 'jpg':
            kwargs['pil_kwargs'] = {'quality': 95, 'subsampling': 0}
        fig.savefig(b, **kwargs)
        p=FIGURES/f'k_convergence_v2.{ext}';tmp=p.with_suffix(p.suffix+'.tmp')
        tmp.write_bytes(b.getvalue());tmp.replace(p)
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repo',type=Path,help='Reextract from this archived repository; otherwise read bundled cache')
    args=parser.parse_args()
    cache=DATA/'k_convergence_cache.json'
    if args.repo:
        paths=sorted(args.repo.glob('AIMS-run/optimized/**/basis_opt/**/k_point_*/aims.out'))
        if len(paths)!=72: raise ValueError(f'Expected 72 source logs, found {len(paths)}')
        records=[parse_run(p,args.repo) for p in paths]
        payload={'schema_version':1,
                 'scope':'Archived reference-geometry PBE light mesh checks; no new DFT; not strained HSE06 or orbital-basis convergence',
                 'energy_normalization':'per carbon atom; ribbon H atoms are not in the denominator',
                 'geometry_hash_definition':'SHA256 of species and Cartesian/lattice arrays rounded to 1e-10 A; final relaxed output coordinates are printed to 1e-8 A',
                 'records':records}
        cache.write_text(json.dumps(payload,indent=2)+'\n')
    else:
        payload=json.loads(cache.read_text()); records=payload['records']
    rows=derived_rows(records)
    write_csv(DATA/'k_convergence_runs.csv',rows)
    selected=[r for r in rows if r['mesh_n'] in (12,24,48)]
    write_csv(DATA/'k_convergence_selected.csv',selected)
    (DATA/'k_convergence_table.tex').write_text(table_tex(rows))
    summary={'n_runs':len(rows),'all_normal_termination':all(r['normal_termination'] for r in rows),
             'all_scf_blocks_converged':all(r['all_scf_blocks_converged'] for r in rows),
             'all_final_scf_converged':all(r['final_scf_converged'] for r in rows),
             'all_requested_relaxations_converged':all(r['geometry_converged'] for r in rows if r['geometry_relaxed']),
             'all_initial_geometry_identical_within_series':all(r['initial_geometry_same_as_n48'] for r in rows),
             'any_full_scf_eigenvalue_grid_available':any(r['final_full_scf_eigenvalue_coverage'] for r in rows),
             'smearing_exceptions':[{'model':r['model'],'n':r['mesh_n'],'width_eV':r['final_smearing_width_eV']} for r in rows if r['final_smearing_width_eV']!=.05],
             'max_energy_midpoint_residual_eV':max(abs(r['energy_midpoint_residual_eV']) for r in rows),
             'models':{}}
    for model in MODELS:
        group=[r for r in rows if r['model']==model]
        summary['models'][model]={'nC':group[0]['nC'],'nH':group[0]['nH'],
           'distinct_initial_geometry_hashes':len({r['initial_geometry_sha256'] for r in group}),
           'distinct_final_geometry_hashes':len({r['final_geometry_sha256'] for r in group}),
           'distinct_executed_settings_excluding_kgrid':len({r['executed_settings_without_kgrid_sha256'] for r in group}),
           'final_period_min_A':min(r['final_period_A'] for r in group),
           'final_period_max_A':max(r['final_period_A'] for r in group),
           'max_abs_uncorrected_meV_C_for_n_ge_24':max(abs(r['delta_uncorrected_meV_per_C_vs_n48']) for r in group if r['mesh_n']>=24)}
    (DATA/'k_convergence_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    figure(rows)
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    main()
