#!/usr/bin/env python3
"""Frozen-spectrum, fixed-electron-number electronic thermodynamics in 1D.

Import declared full-state Gamma--Z bands with --repo PATH; subsequent runs use
the compact cache. This is a thermal band correction, not a finite-T DFT or
vibrational free energy. Nonmagnetic time reversal permits normalized half-BZ
quadrature. Bands are piecewise linear between their stored points. The exact
linear-segment T=0 occupations include metallic crossings; physical FD, rather
than archived Gaussian occupations, determines every finite-T occupation.
"""
from pathlib import Path
import argparse, hashlib, io, json
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import expit
from numpy.polynomial.legendre import leggauss

BASE = Path(__file__).resolve().parents[1]
KB = 8.617333262145e-5  # eV/K, exact SI kB/e expressed in eV
TEMPS = np.arange(50., 801., 50.)
GL = {n: leggauss(n) for n in (8, 16, 32)}


def zero_segment_count(lo, hi, width, mu):
    flat = width < 1e-12
    frac = np.clip((mu-lo)/np.maximum(width, 1e-300), 0., 1.)
    frac[flat] = np.where(lo[flat] < mu, 1., np.where(lo[flat] > mu, 0., .5))
    return frac


class LinearBands:
    """Spin2 integrals with unit total k weight per retained band."""
    def __init__(self, x, energies, electrons):
        self.x = np.asarray(x); self.E_input = np.asarray(energies)
        self.ne = float(electrons)
        self.lo = np.minimum(energies[:-1], energies[1:]).ravel()
        self.hi = np.maximum(energies[:-1], energies[1:]).ravel()
        self.width = self.hi-self.lo
        self.w = np.repeat(np.diff(x), energies.shape[1])
        n = int(round(electrons/2))
        vb = np.max(energies[:, n-1]); cb = np.min(energies[:, n])
        self.ref_filled = np.tile(np.arange(energies.shape[1]) < n, len(x)-1)
        self.signed_gap = cb-vb
        if cb >= vb:
            self.mu0 = (vb+cb)/2
        else:
            self.mu0 = brentq(lambda mu: self.count0(mu)-self.ne,
                              self.lo.min()-1., self.hi.max()+1., xtol=2e-13)
        self.zero_count_error = self.count0(self.mu0)-self.ne
        self.lo = self.lo-self.mu0; self.hi = self.hi-self.mu0
        self.mid = (self.lo+self.hi)/2
        self.vb, self.cb = vb-self.mu0, cb-self.mu0

    def count0(self, mu):
        return 2*np.dot(self.w, zero_segment_count(self.lo, self.hi, self.width, mu))

    def neutral_residual(self, mu, kt):
        # Algebraically N(T)-Ntarget, evaluated as electrons in bands above n
        # minus holes in bands <=n. This preserves exponentially small carrier
        # populations in gapped systems without subtracting two large counts.
        # The fixed band split is only an algebraic reference and remains valid
        # for overlapping metallic bands.
        a = np.where(self.ref_filled, self.hi-mu, mu-self.lo)/kt
        b = np.where(self.ref_filled, self.lo-mu, mu-self.hi)/kt
        avg = expit((a+b)/2)
        active = self.width > 1e-5*kt
        a, b = a[active], b[active]
        avg[active] = kt*(np.logaddexp(0., a)-np.logaddexp(0., b))/self.width[active]
        return 2*np.dot(self.w, np.where(self.ref_filled, -avg, avg))

    def thermal(self, T, order=16):
        kt = KB*T
        mu = brentq(lambda v: self.neutral_residual(v, kt),
                    min(-2., self.lo.min()-kt), max(2., self.hi.max()+kt), xtol=2e-13)
        # All non-negligible FD changes lie in this window. Include E=mu0=0
        # so a shifted chemical potential cannot omit redistributed electrons.
        low, high = min(0., mu-32*kt), max(0., mu+32*kt)
        if self.signed_gap > 0:
            low = min(low, self.vb-32*kt); high = max(high, self.cb+32*kt)
        a = np.maximum(self.lo, low); b = np.minimum(self.hi, high)
        active = (b > a) & (self.width >= 1e-12)
        a, b, norm = a[active], b[active], self.w[active]/self.width[active]
        cross = (a < 0) & (b > 0)
        a, b, norm = np.r_[a, np.zeros(cross.sum())], np.r_[np.where(cross, 0., b), b[cross]], np.r_[norm, norm[cross]]
        # No integration subinterval exceeds 4 kBT, even where a stored k
        # interval crosses a sharp low-T Fermi boundary layer.
        nsub = np.maximum(1, np.ceil((b-a)/(4*kt)).astype(int))
        idx = np.repeat(np.arange(len(a)), nsub)
        offsets = np.arange(len(idx))-np.repeat(np.cumsum(nsub)-nsub, nsub)
        da = (b-a)/nsub
        qa = a[idx]+offsets*da[idx]; qb = qa+da[idx]
        gx, gw = GL[order]
        energy = ((qa+qb)[:, None]/2+(qb-qa)[:, None]*gx/2).ravel()
        weight = (norm[idx, None]*(qb-qa)[:, None]*gw/2).ravel()
        flat = (self.width < 1e-12) & (self.mid >= low) & (self.mid <= high)
        if np.any(flat):
            energy = np.r_[energy, self.mid[flat]]; weight = np.r_[weight, self.w[flat]]
        x = (energy-mu)/kt; f = expit(-x)
        entropy = np.logaddexp(0., -abs(x))+abs(x)*expit(-abs(x))
        ff = expit(-abs(x))*expit(abs(x))
        delta_f = np.where(energy < 0, -expit(x), expit(-x))
        delta_u = 2*np.dot(weight, energy*delta_f)
        s = 2*np.dot(weight, entropy)
        m0 = 2*np.dot(weight, ff)
        m1 = 2*np.dot(weight, (energy-mu)*ff)
        m2 = 2*np.dot(weight, (energy-mu)**2*ff)
        c = 2*np.dot(weight, ff*(energy-mu-m1/m0)**2)/kt**2 if m0 > 1e-300 else 0.
        return {'temperature_K':float(T), 'mu_minus_mu0_eV':float(mu),
            'mu0_in_input_reference_eV':float(self.mu0),
            'delta_U_band_eV_cell':float(delta_u), 'S_el_kB_cell':float(s),
            'C_el_kB_cell':float(c), 'delta_F_band_eV_cell':float(delta_u-kt*s),
            'electron_count_residual':float(self.neutral_residual(mu, kt)),
            'zero_electron_count_residual':float(self.zero_count_error),
            'signed_interpolated_gap_eV':float(self.signed_gap),
            'gauss_order':order, 'quadrature_nodes':len(energy)}


class DiscreteBands:
    """Original normalized SCF k weights, with the discrete T=0 filling exact."""
    def __init__(self, E, kw, electrons):
        self.E = np.asarray(E).ravel(); self.w = np.repeat(kw/kw.sum(), E.shape[1])*2
        self.ne = electrons
        self.ref_filled = np.tile(np.arange(E.shape[1]) < int(round(electrons/2)), E.shape[0])
        order = np.argsort(self.E, kind='stable'); e = self.E[order]; w = self.w[order]
        before = np.r_[0., np.cumsum(w)[:-1]]
        filled = np.clip(electrons-before, 0., w)
        self.U0 = np.dot(filled, e)
        j = int(np.searchsorted(np.cumsum(w), electrons, side='left'))
        self.mu0 = e[j]
        self.f0 = np.zeros_like(self.E); self.f0[order] = filled/w

    def thermal(self, T):
        kt = KB*T
        residual = lambda mu: np.dot(self.w, np.where(self.ref_filled, -expit((self.E-mu)/kt), expit((mu-self.E)/kt)))
        mu = brentq(residual,
                    self.E.min()-1., self.E.max()+1., xtol=2e-13)
        x = (self.E-mu)/kt; f = expit(-x)
        entropy = np.logaddexp(0., -abs(x))+abs(x)*expit(-abs(x))
        ff = expit(-abs(x))*expit(abs(x)); de = self.E-mu
        m0 = np.dot(self.w, ff); m1 = np.dot(self.w, de*ff); m2 = np.dot(self.w, de*de*ff)
        delta_f = np.where(self.f0 >= 1-1e-12, -expit(x), np.where(self.f0 <= 1e-12, f, f-self.f0))
        du = np.dot(self.w, (self.E-self.mu0)*delta_f); s = np.dot(self.w, entropy)
        c = np.dot(self.w, ff*(de-m1/m0)**2)/kt**2 if m0>1e-300 else 0.
        return {'temperature_K':float(T), 'mu_minus_mu0_eV':float(mu-self.mu0),
            'mu0_in_input_reference_eV':float(self.mu0), 'delta_U_band_eV_cell':float(du),
            'S_el_kB_cell':float(s), 'C_el_kB_cell':float(c),
            'delta_F_band_eV_cell':float(du-kt*s),
            'electron_count_residual':float(residual(mu)), 'gauss_order':0}


def principal(r):
    return r['system']=='ribbons' and ((r['orientation']=='armchair' and r['mode']=='strain' and float(r['magnitude_pct']) in (0,10,14)) or (r['orientation']=='zigzag' and r['mode']=='compression' and float(r['magnitude_pct']) in (0,7,14)))


def import_cache(repo, runs, out):
    packed = {}; manifest = []
    for i, r in enumerate(runs):
        key = f'et{i:03d}'; source = repo/r['path']/'band1001.out'
        raw = source.read_bytes(); a = np.loadtxt(io.BytesIO(raw)); E = a[:, 5::2]
        axis = int(r['axial_lattice_index'])-1; x = a[:, 1+axis]/.5
        assert abs(x[0])<1e-10 and abs(x[-1]-1)<1e-10 and np.all(np.diff(x)>0)
        assert E.shape[1]==int(r['n_states']) and r['spin']=='none' and int(r['band_files'])==1
        full = LinearBands(x, E, float(r['electrons']))
        keep = (E.max(axis=0) >= full.mu0-3.) & (E.min(axis=0) <= full.mu0+3.)
        ids = np.flatnonzero(keep); first, last = int(ids.min()), int(ids.max())
        # Retain whole sorted band IDs, not only k points in an energy window.
        ids = np.arange(first, last+1); selected = E[:, ids]
        slim = LinearBands(x, selected, float(r['electrons'])-2*first)
        f800, s800 = full.thermal(800.), slim.thermal(800.)
        mu800 = slim.mu0+s800['mu_minus_mu0_eV']
        excluded_gap = min(mu800-E[:,:first].max() if first else np.inf,
                           E[:,last+1:].min()-mu800 if last+1<E.shape[1] else np.inf)
        # Conservative occupation tail bound per cell for every omitted band.
        tail_bound = 2*(E.shape[1]-len(ids))*np.exp(-excluded_gap/(KB*800.))
        error = {name:abs(f800[name]-s800[name]) for name in
                 ['delta_U_band_eV_cell','S_el_kB_cell','C_el_kB_cell','delta_F_band_eV_cell']}
        assert max(error.values())<1e-8 and tail_bound<1e-10
        packed[key+'_x'] = x; packed[key+'_energies_relative_source_Ef_eV'] = selected
        packed[key+'_states_1based'] = ids+1
        info = {**{k:r[k] for k in ['path','system','orientation','mode','magnitude_pct','actual_strain_pct','signed_path_gap_eV','nC','electrons','fermi_eV']},
            'key':key,'source':r['path']+'/band1001.out','source_sha256':hashlib.sha256(raw).hexdigest(),
            'all_state_count':E.shape[1],'cached_state_count':len(ids),'first_state_1based':first+1,
            'last_state_1based':last+1,'frozen_filled_bands':first,'frozen_electrons':2*first,
            'active_electrons':float(r['electrons'])-2*first,'n_path_points':len(x),
            'mu0_relative_source_Ef_eV':float(full.mu0),'cache_window_halfwidth_eV':3.,
            'all_state_cache_check_800K':error,'omitted_electron_upper_bound_800K':float(tail_bound),
            'omitted_min_distance_to_mu800_eV':float(excluded_gap),
            'omitted_valence_max_eV':float(E[:,:first].max()) if first else None,
            'omitted_conduction_min_eV':float(E[:,last+1:].min()) if last+1<E.shape[1] else None}
        manifest.append(info)
        print(json.dumps({'imported':i+1,'path':r['path'],'cached_bands':len(ids),'tail_bound_800K':tail_bound}),flush=True)
    np.savez_compressed(out/'electronic_thermo_cache.npz', **packed)
    (out/'electronic_thermo_manifest.json').write_text(json.dumps(manifest, indent=2))
    return manifest


def augment(info, values, method):
    r = {k:info[k] for k in ['path','system','orientation','mode','magnitude_pct','actual_strain_pct','signed_path_gap_eV']}
    r.update(values); r['integration_method'] = method
    r['S_el_kB_C'] = r['S_el_kB_cell']/float(info['nC'])
    r['C_el_kB_C'] = r['C_el_kB_cell']/float(info['nC'])
    r['delta_F_band_meV_C'] = 1000*r['delta_F_band_eV_cell']/float(info['nC'])
    r['delta_U_band_meV_C'] = 1000*r['delta_U_band_eV_cell']/float(info['nC'])
    r['precursor_force_provisional'] = info['system']=='ribbons' and info['orientation']=='zigzag' and info['mode']=='strain' and float(info['magnitude_pct']) in (0,1,3,4)
    r['reference_geometry_provisional'] = info['system']=='ribbons' and info['orientation']=='zigzag' and info['mode']=='strain'
    return r


def selected_table(selected, out):
    lines=[r'\begin{tabular}{@{}lrrrrr@{}}\toprule',
        r'Ribbon/loading & Nominal (\%) & $T$ (K) & $S_{\rm el}/N_{\rm C}$ & $C_{\rm el}/N_{\rm C}$ & $\delta F_{\rm el}/N_{\rm C}$\\\midrule']
    for r in selected.sort_values(['orientation','magnitude_pct','temperature_K']).itertuples():
        label='Armchair, tension' if r.orientation=='armchair' else 'Zigzag, compression'
        signed=r.magnitude_pct*(-1 if r.mode=='compression' else 1)
        if signed==0:signed=0.
        lines.append(f'{label} & ${signed:+.0f}$ & {r.temperature_K:.0f} & {r.S_el_kB_C:.6f} & {r.C_el_kB_C:.6f} & ${r.delta_F_band_meV_C:.6f}$'+r'\\')
    lines.append(r'\bottomrule\end{tabular}')
    (out/'electronic_thermo_selected_table.tex').write_text('\n'.join(lines)+'\n')


def calculate(manifest, out):
    cache = np.load(out/'electronic_thermo_cache.npz')
    mm = {m['source'].removesuffix('/Mulliken.out'):m for m in json.loads((out/'mulliken_manifest.json').read_text())}
    mz = np.load(out/'mulliken_frontier.npz')
    rows = []; checks = []; time_reversal_error = 0.
    for i, info in enumerate(manifest):
        k = info['key']; x = cache[k+'_x']; E = cache[k+'_energies_relative_source_Ef_eV']
        models = {}
        for stride, name in [(1,'linear_full'),(2,'linear_half'),(4,'linear_quarter')]:
            idx = np.unique(np.r_[np.arange(0,len(x),stride),len(x)-1])
            models[name] = LinearBands(x[idx], E[idx], info['active_electrons'])
        mk = mm[info['path']]['key']
        sk=mz[mk+'_kpoints'];se=mz[mk+'_energies_eV']
        for ik,kpoint in enumerate(sk):
            distance=np.linalg.norm((sk+kpoint+.5)%1-.5,axis=1);partner=int(np.argmin(distance))
            assert distance[partner]<1e-7
            time_reversal_error=max(time_reversal_error,float(np.max(abs(se[ik]-se[partner]))))
        discrete = DiscreteBands(mz[mk+'_energies_eV']-float(info['fermi_eV']), mz[mk+'_kweights'], float(info['electrons']))
        for T in TEMPS:
            for method, model in models.items():
                values = model.thermal(T); rows.append(augment(info, values, method))
                if method=='linear_full' and T in (50,300,600,800):
                    q8 = model.thermal(T, 8)
                    checks.append({**{k:info[k] for k in ['path','system','orientation','mode','magnitude_pct']},'temperature_K':T,
                        **{name+'_abs_error_GL8_GL16':abs(values[name]-q8[name]) for name in ['S_el_kB_cell','C_el_kB_cell','delta_U_band_eV_cell','delta_F_band_eV_cell']}})
            rows.append(augment(info, discrete.thermal(T), 'SCF24_discrete'))
        print(json.dumps({'calculated':i+1,'total':len(manifest),'path':info['path']}),flush=True)
    df = pd.DataFrame(rows); df.to_csv(out/'electronic_thermo_results.csv',index=False)
    check = pd.DataFrame(checks); check.to_csv(out/'electronic_thermo_quadrature_validation.csv',index=False)
    full = df[df.integration_method=='linear_full'].set_index(['path','temperature_K'])
    diffs = []
    for method in ['linear_half','linear_quarter','SCF24_discrete']:
        other = df[df.integration_method==method].set_index(['path','temperature_K'])
        for idx,r in full.iterrows():
            q=other.loc[idx]; d={k:r[k] for k in ['system','orientation','mode','magnitude_pct','actual_strain_pct','signed_path_gap_eV']}
            d.update(path=idx[0],temperature_K=idx[1],comparison=method)
            for col in ['S_el_kB_C','C_el_kB_C','delta_F_band_meV_C','delta_U_band_meV_C']:
                d[col+'_difference']=q[col]-r[col]; d[col+'_abs_difference']=abs(q[col]-r[col])
            # Descriptive numerical-screening tolerance, not a rigorous error bar.
            d['S_screen_pass'] = abs(q.S_el_kB_C-r.S_el_kB_C)<=max(1e-5,.05*abs(r.S_el_kB_C))
            d['C_screen_pass'] = abs(q.C_el_kB_C-r.C_el_kB_C)<=max(1e-5,.05*abs(r.C_el_kB_C))
            d['F_screen_pass'] = abs(q.delta_F_band_meV_C-r.delta_F_band_meV_C)<=max(1e-4,.05*abs(r.delta_F_band_meV_C))
            diffs.append(d)
    sensitivity=pd.DataFrame(diffs)
    sensitivity.to_csv(out/'electronic_thermo_k_sensitivity.csv',index=False)
    display=full.reset_index()
    manifest_by_path={m['path']:m for m in manifest}
    tail_bounds=[]
    for r in display.itertuples():
        m=manifest_by_path[r.path];mu=r.mu0_in_input_reference_eV+r.mu_minus_mu0_eV
        distance=min(mu-m['omitted_valence_max_eV'] if m['omitted_valence_max_eV'] is not None else np.inf,
                     m['omitted_conduction_min_eV']-mu if m['omitted_conduction_min_eV'] is not None else np.inf)
        tail_bounds.append(2*(m['all_state_count']-m['cached_state_count'])*np.exp(-distance/(KB*r.temperature_K)))
    display['omitted_electron_upper_bound']=tail_bounds
    for method,short in [('linear_half','half'),('linear_quarter','quarter'),('SCF24_discrete','SCF24')]:
        flags=sensitivity[sensitivity.comparison==method][['path','temperature_K','S_screen_pass','C_screen_pass','F_screen_pass']].rename(columns={x:x+'_'+short for x in ['S_screen_pass','C_screen_pass','F_screen_pass']})
        display=display.merge(flags,on=['path','temperature_K'],validate='one_to_one')
    display.to_csv(out/'electronic_thermo_display.csv',index=False)
    selected=display[display.apply(principal,axis=1)&display.temperature_K.isin([300,600])]
    selected.to_csv(out/'electronic_thermo_selected.csv',index=False)
    selected_table(selected,out)
    summary={'runs':len(manifest),'temperatures_K':TEMPS.tolist(),'max_electron_count_residual':float(df.electron_count_residual.abs().max()),
        'max_zero_count_residual':float(df.zero_electron_count_residual.abs().max()),
        'max_GL8_GL16_errors':{c:float(check[c].max()) for c in check if c.endswith('GL8_GL16')},
        'max_omitted_electron_bound_800K':max(m['omitted_electron_upper_bound_800K'] for m in manifest),
        'max_omitted_electron_bound_all_T':max(tail_bounds),
        'max_SCF_time_reversal_energy_error_eV':time_reversal_error,
        'cache_bytes':(out/'electronic_thermo_cache.npz').stat().st_size,
        'definitions':{'spin_degeneracy':2,'BZ':'Normalized Gamma--Z half-zone using nonmagnetic time reversal; stored band segments are interpolated linearly.',
        'FD':'Physical Fermi--Dirac distribution; chemical potential solved separately at each geometry and temperature at fixed electron number.',
        'reference':'Each integration scheme uses its own exact fixed-N zero-temperature band energy; metallic overlap is filled globally by energy.',
        'heat_capacity':'M_j=2 integral (E-mu)^j f(1-f) dk; C_N/kB=(M2-M1^2/M0)/(kBT)^2.',
        'free_energy':'DeltaF_band=DeltaU_band-T S_el; frozen-spectrum electronic thermal correction only, no DFT density relaxation, phonons, pressure, or thermal geometry change.',
        'quadrature':'Adaptive energy subdivisions no wider than4kBT and split atmu0, GL16 compared withGL8 at50/300/600/800K; thermal window extends32kBT frommu and, for gapped systems, beyond both band edges. Electron-minus-hole neutrality and excitation-energy integrands avoid cancellation.',
        'screen':'Descriptive half/quarter/SCF mesh sensitivity threshold:5% relative or absolute1e-5kB/C forS,C;5% relative or1e-4meV/C forDeltaF. Passing is not a formal error bound.',
        'SCF':'Original24-point SCF weights renormalized to sum1 after decimal printing; discrete zeroT filling uses fractional last-level filling when needed.'}}
    (out/'electronic_thermo_validation.json').write_text(json.dumps(summary,indent=2))
    return df


def figures(df, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm, Normalize
    from matplotlib.lines import Line2D

    FRAME_WIDTH = 1.15
    TICK_WIDTH = 1.05
    TICK_LENGTH = 4.0
    TITLE_SIZE = 8.0
    EXPORT_DPI = 600
    PANEL_GAP_X = 0.28
    PANEL_GAP_Y = 0.18
    plt.rcParams.update({
        'font.family': 'DejaVu Sans', 'font.size': 8.5,
        'axes.labelsize': 8.5, 'axes.titlesize': TITLE_SIZE,
        'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5,
        'axes.spines.top': True, 'axes.spines.right': True,
        'axes.linewidth': FRAME_WIDTH, 'axes.labelpad': 1.5,
        'xtick.direction': 'in', 'ytick.direction': 'in',
        'xtick.major.width': TICK_WIDTH, 'ytick.major.width': TICK_WIDTH,
        'xtick.major.size': TICK_LENGTH, 'ytick.major.size': TICK_LENGTH,
        'pdf.fonttype': 42, 'ps.fonttype': 42,
        'savefig.facecolor': 'white',
    })

    def style_axes(ax, *, heatmap=False):
        ax.grid(False)
        if not heatmap:
            ax.set_facecolor('white')
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_linewidth(FRAME_WIDTH)
            spine.set_color('#26323B')
        ax.tick_params(axis='both', which='major', direction='in',
                       top=True, right=True, width=TICK_WIDTH,
                       length=TICK_LENGTH, pad=3)

    specs = [('armchair', 'strain', 10, 'Armchair ribbon: tension'),
             ('zigzag', 'compression', 7, 'Zigzag ribbon: compression')]
    data = df[(df.integration_method == 'linear_full') &
              (df.system == 'ribbons') & (df.magnitude_pct <= 14) &
              (((df.orientation == 'armchair') & (df['mode'] == 'strain')) |
               ((df.orientation == 'zigzag') & (df['mode'] == 'compression')))]
    flags = pd.read_csv(out / 'electronic_thermo_display.csv').set_index(['path', 'temperature_K'])
    if not all(len(data[(data.orientation == o) & (data['mode'] == m)]) == 15 * len(TEMPS)
               for o, m, _, _ in specs):
        return

    # Same Viridis treatment as the previous thermodynamic-response heatmap:
    # positive quantities use a logarithmic normalization and screened cells
    # are pale gray with an explicit cross marker.
    fig, axs = plt.subplots(3, 2, figsize=(7.2, 7.2), sharex='col', sharey=True)
    fig.subplots_adjust(left=.09, right=.865, bottom=.125, top=.93,
                        hspace=PANEL_GAP_Y, wspace=PANEL_GAP_X)
    metrics = [
        ('S_el_kB_C', r'$S_{\rm el}/N_C$ ($k_{\rm B}$)', 'S'),
        ('C_el_kB_C', r'$C_{\rm el}/N_C$ ($k_{\rm B}$)', 'C'),
        ('delta_F_band_meV_C', r'$\delta F_{\rm band}/N_C$ (meV)', 'F'),
    ]
    for ir, (metric, label, flag) in enumerate(metrics):
        values = data[metric].to_numpy(float)
        if flag == 'S':
            norm = LogNorm(vmin=1e-7, vmax=max(.04, float(np.nanmax(values))))
        elif flag == 'C':
            norm = LogNorm(vmin=1e-7, vmax=max(1e-6, float(np.nanmax(values))))
        else:
            norm = Normalize(vmin=float(np.nanmin(values)), vmax=float(np.nanmax(values)))
        cmap = plt.colormaps['viridis' if flag != 'F' else 'viridis_r'].copy()
        cmap.set_bad('#E4E7EB')
        for j, (o, m, peak, title) in enumerate(specs):
            ax = axs[ir, j]
            z = data[(data.orientation == o) & (data['mode'] == m)].sort_values(['magnitude_pct', 'temperature_K']).copy()
            grid = z.pivot(index='temperature_K', columns='magnitude_pct', values=metric)
            z['screen'] = [flags.loc[(r.path, r.temperature_K), flag + '_screen_pass_half']
                           for r in z.itertuples()]
            valid = z.pivot(index='temperature_K', columns='magnitude_pct', values='screen').reindex(
                index=grid.index, columns=grid.columns).to_numpy(dtype=bool)
            strain = z.groupby('magnitude_pct').actual_strain_pct.first().reindex(grid.columns).to_numpy()
            raw = grid.to_numpy(dtype=float)
            if flag != 'F':
                raw = np.maximum(raw, 1e-7)
            ax.set_facecolor('#E4E7EB')
            im = ax.pcolormesh(strain, grid.index,
                               np.ma.array(raw, mask=~valid), shading='nearest',
                               cmap=cmap, norm=norm, rasterized=True)
            iy, ix = np.where(~valid)
            ax.scatter(strain[ix], grid.index.to_numpy()[iy], marker='x',
                       s=13, linewidths=.8, color='#526277', zorder=4)
            px = z[z.magnitude_pct == peak].actual_strain_pct.iloc[0]
            ax.axvline(px, color='white', ls=':', lw=1.1)
            if j == 1:
                ax.invert_xaxis()
            ax.set_title(f'({chr(97 + 2*ir + j)})  ' + (title if ir == 0 else label),
                         loc='left', fontsize=TITLE_SIZE, fontweight='normal', color='black', pad=7)
            if j == 0:
                ax.set_ylabel('Temperature (K)')
            if ir == 2:
                ax.set_xlabel('Strain (%)')
            style_axes(ax, heatmap=True)
        # Individual colorbar for each physical quantity, shared by both branches.
        cax = fig.add_axes([.895, .68 - ir*.265, .018, .205])
        cb = fig.colorbar(im, cax=cax)
        cb.set_label(label, fontsize=8, color='black', labelpad=2)
        cb.ax.tick_params(labelsize=7.5, width=TICK_WIDTH, length=3,
                          direction='in', colors='black')
        cb.outline.set_linewidth(FRAME_WIDTH)
        cb.outline.set_edgecolor('#26323B')
    fig.text(.5, .050, 'Gray cells (×) fail the full-versus-half-path sensitivity screen; white dotted lines mark path-gap maxima.',
             ha='center', fontsize=7.5, color='black')
    fig.text(.5, .026, 'Fixed-spectrum electronic corrections at fixed geometry; no phonons or thermal band renormalization.',
             ha='center', fontsize=7.5, color='black')
    save(fig, 'electronic_thermo_maps_v2', plt, EXPORT_DPI)

    # Keep the scientific comparison and its dashed SCF24 series (a data
    # encoding, not a decorative reference/grid line).
    fig, axs = plt.subplots(2, 3, figsize=(7.2, 4.8), sharex=True)
    fig.subplots_adjust(left=.09, right=.985, bottom=.18, top=.91,
                        wspace=PANEL_GAP_X, hspace=PANEL_GAP_Y)
    colors = {'linear_full': '#087F8C', 'linear_half': '#C16C31',
              'linear_quarter': '#7262A3', 'SCF24_discrete': '#8B929B'}
    labels = {'linear_full': 'Full path, linear', 'linear_half': 'Every second point',
              'linear_quarter': 'Every fourth point', 'SCF24_discrete': 'Original 24-point SCF'}
    for ir, (o, m, peak, title) in enumerate(specs):
        for j, nom in enumerate([0, peak, 14]):
            ax = axs[ir, j]
            z = df[(df.system == 'ribbons') & (df.orientation == o) &
                   (df['mode'] == m) & (df.magnitude_pct == nom)]
            for method in colors:
                q = z[z.integration_method == method].sort_values('temperature_K')
                ax.plot(q.temperature_K, q.S_el_kB_C, color=colors[method], lw=1.2,
                        label=labels[method], ls='--' if method == 'SCF24_discrete' else '-')
            ax.set_title(f'({chr(97 + ir*3 + j)})  {o.capitalize()}, nominal {nom}%',
                         loc='left', fontsize=TITLE_SIZE, fontweight='normal', color='black', pad=7)
            ax.set_xticks([100, 400, 800])
            if j == 0:
                ax.set_ylabel(r'$S_{\rm el}/N_C$ ($k_{\rm B}$)')
            if ir == 1:
                ax.set_xlabel('Temperature (K)')
            style_axes(ax)
    handles, legend_labels = axs[0, 0].get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc='lower center', ncol=2, frameon=False,
               bbox_to_anchor=(.5, .015), fontsize=7.7,
               handlelength=2.0, handletextpad=.5, columnspacing=1.2, labelspacing=.35)
    save(fig, 'electronic_thermo_k_sensitivity_v2', plt, EXPORT_DPI)


def save(fig, name, plt, dpi=600):
    (BASE / 'figures').mkdir(parents=True, exist_ok=True)
    for ext in ('pdf', 'png', 'jpg'):
        b = io.BytesIO()
        kwargs = {'format': ext, 'facecolor': 'white', 'bbox_inches': 'tight'}
        if ext != 'pdf':
            kwargs['dpi'] = dpi
        if ext == 'jpg':
            kwargs['pil_kwargs'] = {'quality': 95, 'subsampling': 0}
        fig.savefig(b, **kwargs)
        p = BASE / 'figures' / f'{name}.{ext}'
        tmp = p.with_suffix(p.suffix + '.tmp')
        tmp.write_bytes(b.getvalue())
        tmp.replace(p)
    plt.close(fig)


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--repo',type=Path);ap.add_argument('--principal-only',action='store_true');ap.add_argument('--figures-only',action='store_true');args=ap.parse_args();out=BASE/'data'
    if args.figures_only:
        figures(pd.read_csv(out/'electronic_thermo_results.csv'),out);return
    if args.repo:
        runs=pd.read_csv(out/'canonical_band_runs.csv').query("system != 'sheet'").to_dict('records')
        runs.sort(key=lambda r:(not principal(r),r['path']))
        if args.principal_only:runs=[r for r in runs if principal(r)]
        manifest=import_cache(args.repo,runs,out)
    else:
        manifest=json.loads((out/'electronic_thermo_manifest.json').read_text())
    df=calculate(manifest,out);figures(df,out)


if __name__=='__main__':main()
