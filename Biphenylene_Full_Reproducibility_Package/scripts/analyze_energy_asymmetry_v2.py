#!/usr/bin/env python3
"""Matched tension/compression energies from the audited archived calculations.

python scripts/analyze_energy_asymmetry.py --refresh-cache
python scripts/analyze_energy_asymmetry.py   # self-contained cached reproduction

No new DFT, extrapolation, statistical confidence intervals, elastic constants,
or phonon/anharmonicity claims. Fits keep a free linear term and omit duplicated
zero rows; the exactly saturated <=2% cubic is deliberately not fitted.
"""
from pathlib import Path
import argparse, csv, gzip, hashlib, io, json
import numpy as np

BASE=Path(__file__).resolve().parents[1]
DATA=BASE/'data'
CACHE=DATA/'energy_asymmetry_source_cache.json.gz'
MODELS=[('sheet','x'),('sheet','y'),('nanotubes','armchair'),
        ('nanotubes','zigzag'),('ribbons','armchair')]
NAMES=['Sheet x','Sheet y','Armchair tube','Zigzag tube','Armchair ribbon']


def read_csv(path):
    with path.open() as f:return list(csv.DictReader(f))


def write_csv(path,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def model_key(system,orientation):return system+'/'+orientation


def create_cache():
    energy=read_csv(DATA/'deformation_energy_summary.csv')
    canonical={r['path']:r for r in read_csv(DATA/'canonical_band_runs.csv')}
    manifest=json.loads((DATA/'bond_geometry_manifest.json').read_text())
    manifest={r['source'].rsplit('/geometry.in',1)[0]:r for r in manifest}
    geometries=np.load(DATA/'bond_geometry.npz')
    rows=[];zeros=[]
    numbers=['magnitude_pct','actual_strain_pct','nC','nH','energy_uncorrected_eV',
             'energy_corrected_eV','energy_free_eV','actual_smearing_width_eV']
    keys=['path','system','orientation','mode','aims_sha256','scf_settings_sha256',
          'species_settings_sha256','geometry_route']
    for r in energy:
        eligible=(r['system'],r['orientation']) in MODELS
        nominal=float(r['magnitude_pct'])
        if eligible and nominal<=14:
            row={k:r[k] for k in keys};row.update({k:float(r[k]) for k in numbers})
            row['reference_geometry_provisional']=r['reference_geometry_provisional']=='True'
            row['axial_lattice_A']=float(canonical[r['path']]['axial_lattice_A'])
            rows.append(row)
        if nominal==0:
            m=manifest[r['path']];key=m['key']
            z={k:r[k] for k in keys};z.update({k:float(r[k]) for k in numbers})
            z.update({'axial_lattice_A':float(canonical[r['path']]['axial_lattice_A']),
                      'geometry_source':m['source'],'geometry_source_sha256':m['sha256'],
                      'cell_A':geometries[key+'_cell'].tolist(),
                      'fractional':geometries[key+'_fractional'].tolist(),
                      'species':geometries[key+'_species'].tolist(),
                      'reference_geometry_provisional':r['reference_geometry_provisional']=='True'})
            zeros.append(z)
    assert len(rows)==150 and len(zeros)==12
    payload={'schema_version':1,'repository_commit':'9506c3207c1b332fb8adab2bf18742e1a0e05216',
             'sources':{n:sha(DATA/n) for n in ['deformation_energy_summary.csv','canonical_band_runs.csv','bond_geometry_manifest.json']},
             'nominal_window_pct':[0,14],'excluded_pair':'ribbons/zigzag: tensile zero geometry is provisional',
             'rows':rows,'zero_rows':zeros}
    with gzip.GzipFile(CACHE,'wb',mtime=0) as f:f.write(json.dumps(payload,indent=2,allow_nan=False).encode())
    return payload


def baseline_audit(payload):
    out=[]
    for system,orientation in MODELS+[('ribbons','zigzag')]:
        z=[r for r in payload['zero_rows'] if (r['system'],r['orientation'])==(system,orientation)]
        c=next(r for r in z if r['mode']=='compression');t=next(r for r in z if r['mode']=='strain')
        h0=np.array(c['cell_A']);h1=np.array(t['cell_A'])
        assert c['species']==t['species']
        displacement=np.array(t['fractional'])@h1-np.array(c['fractional'])@h0
        displacement-=displacement.mean(axis=0)
        delta_e=(t['energy_uncorrected_eV']-c['energy_uncorrected_eV'])/c['nC']
        eligible=(system,orientation) in MODELS
        out.append({'model':model_key(system,orientation),'eligible':eligible,
                    'exclusion_reason':'' if eligible else 'Provisional tensile zero geometry',
                    'zero_compression_path':c['path'],'zero_tension_path':t['path'],
                    'nC':int(c['nC']),'nH':int(c['nH']),
                    'compression_zero_energy_eV':c['energy_uncorrected_eV'],
                    'tension_zero_energy_eV':t['energy_uncorrected_eV'],
                    'zero_energy_tension_minus_compression_meV_per_C':1000*delta_e,
                    'compression_zero_period_A':c['axial_lattice_A'],'tension_zero_period_A':t['axial_lattice_A'],
                    'zero_period_tension_minus_compression_A':t['axial_lattice_A']-c['axial_lattice_A'],
                    'zero_period_relative_difference_pct':100*(t['axial_lattice_A']/c['axial_lattice_A']-1),
                    'zero_geometry_source_hash_identical':c['geometry_source_sha256']==t['geometry_source_sha256'],
                    'maximum_cell_element_difference_A':float(abs(h1-h0).max()),
                    'atom_rms_difference_after_translation_A':float(np.sqrt(np.mean(np.sum(displacement**2,axis=1)))),
                    'atom_max_difference_after_translation_A':float(np.sqrt(np.sum(displacement**2,axis=1)).max()),
                    'same_scf_settings':c['scf_settings_sha256']==t['scf_settings_sha256'],
                    'same_species_settings':c['species_settings_sha256']==t['species_settings_sha256']})
    return out


def branches(payload):
    result={};source=[]
    for system,orientation in MODELS:
        group=[r for r in payload['rows'] if (r['system'],r['orientation'])==(system,orientation)]
        zeros={mode:next(r for r in group if r['mode']==mode and r['magnitude_pct']==0)
               for mode in ('compression','strain')}
        c0=zeros['compression'];k=model_key(system,orientation)
        result[k]={}
        for mode,sign in [('compression',-1),('strain',1)]:
            rows=[]
            for r in [x for x in group if x['mode']==mode]:
                q=dict(r)
                # Exact common period/energy origin; no separate energy recentering.
                q['common_signed_strain_pct']=100*(r['axial_lattice_A']/c0['axial_lattice_A']-1)
                q['common_magnitude_pct']=sign*q['common_signed_strain_pct']
                q['common_energy_eV_per_C']=(r['energy_uncorrected_eV']-c0['energy_uncorrected_eV'])/c0['nC']
                q['own_branch_energy_eV_per_C']=(r['energy_uncorrected_eV']-zeros[mode]['energy_uncorrected_eV'])/c0['nC']
                q['own_branch_magnitude_pct']=abs(r['actual_strain_pct'])
                q['common_reference_path']=c0['path']
                rows.append(q);source.append(q)
            rows=sorted(rows,key=lambda r:r['common_magnitude_pct'])
            assert all(not r['reference_geometry_provisional'] for r in rows)
            assert len(rows)==15 and np.all(np.diff([r['common_magnitude_pct'] for r in rows])>0)
            result[k][mode]=rows
    return result,source


def interpolate(a,x,y):
    a=np.asarray(a);x=np.asarray(x);y=np.asarray(y)
    if np.min(a)<x.min()-1e-12 or np.max(a)>x.max()+1e-12:
        raise ValueError('Interpolation would require extrapolation')
    return np.interp(a,x,y)


def branch_values(a,rows):
    x=np.array([r['common_magnitude_pct'] for r in rows]);y=np.array([r['common_energy_eV_per_C'] for r in rows])
    base=interpolate(a,x,y)
    # Deterministic finite-grid sensitivity, NOT a confidence interval/error bound.
    alternatives=[base]
    for i in range(1,len(x)-1):
        alternatives.append(interpolate(a,np.delete(x,i),np.delete(y,i)))
    b=np.clip(np.searchsorted(x,a,side='right')-1,0,len(x)-2)
    return base,np.min(alternatives,axis=0),np.max(alternatives,axis=0),x[b],x[b+1]


def asymmetry_rows(branches):
    arrays=[np.array([r['common_magnitude_pct'] for r in z]) for m in branches.values() for z in m.values()]
    lo=max(x.min() for x in arrays);hi=min(x.max() for x in arrays)
    anchors=[1,2,3,4,5,7,10,12,13]
    a=np.unique(np.concatenate([np.array([lo,hi,*anchors]),*arrays]))
    a=a[(a>=lo)&(a<=hi)]
    results=[]
    for model,group in branches.items():
        p,pl,ph,px0,px1=branch_values(a,group['strain'])
        m,ml,mh,mx0,mx1=branch_values(a,group['compression'])
        bracket_metadata={}
        convention_values={}
        for mode in ('strain','compression'):
            z=group[mode];x=np.array([r['common_magnitude_pct'] for r in z])
            bracket_metadata[mode]=np.clip(np.searchsorted(x,a,side='right')-1,0,len(x)-2)
            convention_values[mode]={}
            for convention in ('corrected','free'):
                # Common energy constants cancel in A; retain the exact archived
                # alternative energy-column difference without assigning an error bar.
                y=np.array([r[f'energy_{convention}_eV']/r['nC'] for r in z])
                y-=y[0]
                convention_values[mode][convention]=interpolate(a,x,y)
        # Secondary convention reproduces each branch's originally reported strain
        # and zero-relative energy, evaluated at the same positive magnitudes.
        own=[]
        for mode in ('strain','compression'):
            z=group[mode];x=np.array([r['own_branch_magnitude_pct'] for r in z]);y=np.array([r['own_branch_energy_eV_per_C'] for r in z])
            v=np.full(len(a),np.nan);ok=(a>=x.min())&(a<=x.max());v[ok]=interpolate(a[ok],x,y);own.append(v)
        for i,mag in enumerate(a):
            row={'model':model,'actual_magnitude_pct':float(mag),
                'tension_cost_eV_per_C':float(p[i]),'compression_cost_eV_per_C':float(m[i]),
                'asymmetry_meV_per_C':float(1000*(p[i]-m[i])),
                'even_part_meV_per_C':float(500*(p[i]+m[i])),
                'odd_part_meV_per_C':float(500*(p[i]-m[i])),
                'point_omission_low_meV_per_C':float(1000*(pl[i]-mh[i])),
                'point_omission_high_meV_per_C':float(1000*(ph[i]-ml[i])),
                'tension_bracket_low_pct':float(px0[i]),'tension_bracket_high_pct':float(px1[i]),
                'compression_bracket_low_pct':float(mx0[i]),'compression_bracket_high_pct':float(mx1[i]),
                'separate_branch_reference_A_meV_per_C':float(1000*(own[0][i]-own[1][i])) if np.isfinite(own[0][i]+own[1][i]) else None,
                'common_minus_separate_reference_A_meV_per_C':float(1000*((p[i]-m[i])-(own[0][i]-own[1][i]))) if np.isfinite(own[0][i]+own[1][i]) else None}
            for mode,label in [('strain','tension'),('compression','compression')]:
                j=bracket_metadata[mode][i]
                for endpoint,index in [('low',j),('high',j+1)]:
                    r=group[mode][index]
                    row[f'{label}_bracket_{endpoint}_path']=r['path']
                    row[f'{label}_bracket_{endpoint}_sigma_eV']=r['actual_smearing_width_eV']
            for convention in ('corrected','free'):
                # Restore the paired zero difference to retain the common-origin convention.
                t0=group['strain'][0];c0=group['compression'][0]
                offset=(t0[f'energy_{convention}_eV']-c0[f'energy_{convention}_eV'])/c0['nC']
                alt=1000*(convention_values['strain'][convention][i]-convention_values['compression'][convention][i]+offset)
                row[f'{convention}_column_A_meV_per_C']=float(alt)
                row[f'{convention}_minus_uncorrected_A_meV_per_C']=float(alt-row['asymmetry_meV_per_C'])
            results.append(row)
    return results,lo,hi


def fit_rows(source):
    fits=[];residuals=[]
    for system,orientation in MODELS:
        model=model_key(system,orientation)
        group=[r for r in source if (r['system'],r['orientation'])==(system,orientation)]
        for window in (2,3,4,5):
            g=[r for r in group if r['magnitude_pct']>0 and abs(r['common_signed_strain_pct'])<=window]
            x=np.array([r['common_signed_strain_pct']/100 for r in g]);y=np.array([r['common_energy_eV_per_C'] for r in g])
            for degree in (2,3):
                dof=len(g)-degree
                row={'model':model,'window_actual_pct':window,'degree':degree,'n_nonzero_states':len(g),
                    'n_tension':sum(r['mode']=='strain' for r in g),'n_compression':sum(r['mode']=='compression' for r in g),
                    'n_coefficients':degree,'residual_degrees_of_freedom':dof,
                    'intercept_fixed_to_zero':True,'linear_term_free':True,
                    'status':'not fitted: saturated <=2% cubic' if dof<=0 else ('very sparse diagnostic' if dof<3 else 'descriptive window fit'),
                    'a1_eV_per_C':None,'a2_eV_per_C':None,'a3_eV_per_C':None,
                    'rmse_meV_per_C':None,'max_abs_residual_meV_per_C':None,'maximum_leverage':None,
                    'loo_rmse_meV_per_C':None,'scaled_design_condition_number':None}
                if dof>0:
                    scale=window/100
                    X=np.column_stack([(x/scale)**p for p in range(1,degree+1)])
                    b=np.linalg.lstsq(X,y,rcond=None)[0];pred=X@b;err=y-pred
                    h=np.sum(X*np.linalg.pinv(X).T,axis=1)
                    for p,c in enumerate(b,1):row[f'a{p}_eV_per_C']=float(c/scale**p)
                    row.update({'rmse_meV_per_C':float(1000*np.sqrt(np.mean(err**2))),
                                'max_abs_residual_meV_per_C':float(1000*abs(err).max()),
                                'maximum_leverage':float(h.max()),
                                'loo_rmse_meV_per_C':float(1000*np.sqrt(np.mean((err/(1-h))**2))),
                                'scaled_design_condition_number':float(np.linalg.cond(X))})
                    for r,y0,p0,e0 in zip(g,y,pred,err):
                        residuals.append({'model':model,'window_actual_pct':window,'degree':degree,'path':r['path'],
                                          'actual_signed_strain_pct':r['common_signed_strain_pct'],
                                          'energy_eV_per_C':float(y0),'fit_eV_per_C':float(p0),'residual_meV_per_C':float(1000*e0)})
                fits.append(row)
    return fits,residuals


def write_table(selected):
    lines=[r'\begin{table}[htbp]',r'\centering',r'\small',
        r'\caption{Matched tension--compression energy asymmetry $A(a)=u(+a)-u(-a)$ (meV per carbon atom), using the common compression-zero period and energy for each model. Negative values mean that compression has the larger energy cost. Values are piecewise-linear matches of archived energies at the stated actual strain magnitudes. The point-omission sensitivity envelopes are shown in Fig.~\ref{fig:energyasymmetry}; their numerical limits, reference-convention sensitivity and source brackets are provided in the machine-readable data.}',
        r'\label{tab:energyasymmetry}',r'\begin{tabular}{lrrr}',r'\toprule',
        r'Model & $a=5\%$ & $a=10\%$ & $a=13\%$ \\',r'\midrule']
    for (s,o),name in zip(MODELS,NAMES):
        g={r['actual_magnitude_pct']:r for r in selected if r['model']==model_key(s,o)}
        lines.append(name+' & '+' & '.join(f"{g[a]['asymmetry_meV_per_C']:.3f}" for a in (5,10,13))+r' \\')
    lines.extend([r'\bottomrule',r'\end{tabular}',r'\end{table}',''])
    (DATA/'energy_asymmetry_table.tex').write_text('\n'.join(lines))


def render(rows):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    FRAME_WIDTH = 1.15
    TICK_WIDTH = 1.05
    TICK_LENGTH = 4.0
    TITLE_SIZE = 8.0
    PANEL_GAP_X = 0.18
    EXPORT_DPI = 600
    plt.rcParams.update({
        'font.family': 'DejaVu Sans', 'font.size': 8.5,
        'axes.labelsize': 8.5, 'axes.titlesize': TITLE_SIZE,
        'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5,
        'axes.spines.top': True, 'axes.spines.right': True,
        'axes.linewidth': FRAME_WIDTH, 'axes.edgecolor': '#26323B',
        'axes.labelcolor': 'black', 'text.color': 'black',
        'xtick.color': 'black', 'ytick.color': 'black',
        'pdf.fonttype': 42, 'ps.fonttype': 42,
        'savefig.facecolor': 'white',
    })
    colors = ['#12263F', '#7262A3', '#087F8C', '#C16C31', '#39834C']
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 4.5))
    fig.subplots_adjust(left=.10, right=.98, bottom=.29, top=.77,
                        wspace=PANEL_GAP_X)
    for (s, o), name, color in zip(MODELS, NAMES, colors):
        g = [r for r in rows if r['model'] == model_key(s, o)]
        x = np.array([r['actual_magnitude_pct'] for r in g])
        y = np.array([r['asymmetry_meV_per_C'] for r in g])
        lo = np.array([r['point_omission_low_meV_per_C'] for r in g])
        hi = np.array([r['point_omission_high_meV_per_C'] for r in g])
        for ax in axes:
            ax.fill_between(x, lo, hi, color=color, alpha=.10, lw=0)
            ax.plot(x, y, color=color, lw=1.5)
    for ax in axes:
        # Remove the gray dashed zero reference and all grid lines.
        ax.grid(False)
        ax.set_facecolor('white')
        ax.set_xlabel(r'Matched actual $|\varepsilon|$ (%)')
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color('#26323B')
            spine.set_linewidth(FRAME_WIDTH)
        ax.tick_params(axis='both', which='major', direction='in',
                       top=True, right=True, width=TICK_WIDTH,
                       length=TICK_LENGTH, pad=3)
    axes[0].set_xlim(0, 14)
    axes[0].set_xticks([0, 2, 4, 6, 8, 10, 12, 14])
    axes[0].set_ylim(-255, 34)
    axes[1].set_xlim(0, 5)
    axes[1].set_xticks([0, 1, 2, 3, 4, 5])
    axes[1].set_ylim(-31, 25)
    axes[0].set_ylabel(r'$A = u(+|\varepsilon|)-u(-|\varepsilon|)$ (meV/C)')
    axes[0].set_title('(a)  Common sampled range', loc='left',
                      fontweight='normal', fontsize=TITLE_SIZE, color='black', pad=7)
    axes[1].set_title('(b)  Small-strain detail', loc='left',
                      fontweight='normal', fontsize=TITLE_SIZE, color='black', pad=7)
    fig.text(.5, .96, 'Tension–compression energy asymmetry',
             ha='center', va='top', fontsize=10, fontweight='normal', color='black')
    fig.text(.5, .88, 'A > 0: tension costs more.  A < 0: compression costs more.',
             ha='center', fontsize=8.8, color='black')
    fig.legend([Line2D([0], [0], color=c, lw=1.8) for c in colors], NAMES,
               loc='lower center', bbox_to_anchor=(.5, .105), ncol=3,
               frameon=False, columnspacing=1.25, labelspacing=.35,
               handletextpad=.45, handlelength=1.6, fontsize=8.2)
    fig.text(.5, .055, 'Lines: piecewise-linear matching of archived energies; no extrapolation.',
             ha='center', fontsize=8, color='black')
    fig.text(.5, .018, 'Shading: interior-point omission sensitivity; not a confidence interval or error bound.',
             ha='center', fontsize=8, color='black')
    (BASE / 'figures').mkdir(parents=True, exist_ok=True)
    for ext in ('pdf', 'png', 'jpg'):
        options = {'format': ext, 'facecolor': 'white', 'bbox_inches': 'tight'}
        if ext != 'pdf':
            options['dpi'] = EXPORT_DPI
        if ext == 'jpg':
            options['pil_kwargs'] = {'quality': 95, 'subsampling': 0}
        b = io.BytesIO()
        fig.savefig(b, **options)
        p = BASE / 'figures' / f'energy_asymmetry_v2.{ext}'
        q = p.with_suffix(p.suffix + '.tmp')
        q.write_bytes(b.getvalue())
        q.replace(p)
    plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--refresh-cache',action='store_true');args=p.parse_args()
    payload=create_cache() if args.refresh_cache or not CACHE.exists() else json.loads(gzip.decompress(CACHE.read_bytes()))
    audit=baseline_audit(payload);b,source=branches(payload);rows,lo,hi=asymmetry_rows(b);fits,resid=fit_rows(source)
    for name,values in [('baseline_audit',audit),('source_points',source),('matched',rows),('fits',fits),('fit_residuals',resid)]:
        write_csv(DATA/f'energy_asymmetry_{name}.csv',values)
    selected=[r for r in rows if r['actual_magnitude_pct'] in (1,3,5,10,13)]
    write_csv(DATA/'energy_asymmetry_selected.csv',selected)
    write_table(selected)
    summary={'definition':'Common compression-branch zero: epsilon=L/L0c-1; u=(E_uncorrected-E0c)/N_C; A(a)=u(+a)-u(-a); even=(u(+a)+u(-a))/2; odd=A/2.',
             'scope':'Five eligible model/direction pairs, nominal 0-14% source points; zigzag ribbon excluded because tensile reference is provisional.',
             'common_support_min_actual_pct':lo,'common_support_max_actual_pct':hi,
             'n_source_states':len(source),'n_matched_rows':len(rows),'n_fit_configurations':len(fits),
             'n_skipped_saturated_fits':sum(r['a1_eV_per_C'] is None for r in fits),
             'no_extrapolation':True,'maximum_even_odd_identity_residual_eV_per_C':max(abs((r['even_part_meV_per_C']+r['odd_part_meV_per_C'])/1000-r['tension_cost_eV_per_C']) for r in rows),
             'zero_reference_sensitivity_max_abs_meV_per_C':max(abs(r['common_minus_separate_reference_A_meV_per_C']) for r in rows if r['common_minus_separate_reference_A_meV_per_C'] is not None),
             'n_source_states_sigma_0p01_eV':sum(r['actual_smearing_width_eV']==.01 for r in source),
             'corrected_energy_column_A_max_shift_meV_per_C':max(abs(r['corrected_minus_uncorrected_A_meV_per_C']) for r in rows),
             'free_energy_column_A_max_shift_meV_per_C':max(abs(r['free_minus_uncorrected_A_meV_per_C']) for r in rows),
             'energy_convention_note':'Alternative printed energy columns are diagnostics only, not an uncertainty bound or validation of Gaussian-width convergence. Actual bracket widths are retained per matched point.',
             'uncertainty_note':'Point-omission envelopes remove one interior sample from either branch independently and combine extrema of those interpolants. Endpoints remain fixed. They probe finite-grid sensitivity, not statistical confidence or rigorous physical error bounds.',
             'fit_note':'Fits use only nonzero archived states with dimensionless common strain. E(0)=0 fixes the intercept; a1 is free. Duplicate zero rows are not observations. The <=2% cubic has zero residual degrees of freedom and is skipped. Coefficients are descriptive, not elastic constants.'}
    (DATA/'energy_asymmetry_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    render(rows);print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
