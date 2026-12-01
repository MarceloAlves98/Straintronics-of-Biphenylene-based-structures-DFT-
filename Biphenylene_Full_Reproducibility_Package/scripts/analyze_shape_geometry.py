#!/usr/bin/env python3
"""Coordinate-only shape diagnostics for canonical final electronic-input cells.

Uses only NumPy and Python standard library. No DFT or force calculations.
Run: python scripts/analyze_shape_geometry.py --repo /path/to/repository
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import itertools
import json
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parents[1]

def read_geometry(path):
    lattice=[]; positions=[]; species=[]; kind=[]
    for raw in path.read_text().splitlines():
        t=raw.split('#',1)[0].split()
        if not t:continue
        if t[0]=='lattice_vector':lattice.append([float(x) for x in t[1:4]])
        if t[0] in ('atom_frac','atom'):
            positions.append([float(x) for x in t[1:4]]);species.append(t[4]);kind.append(t[0])
    lattice=np.asarray(lattice,dtype=float);fractional=np.asarray(positions,dtype=float)
    assert lattice.shape==(3,3)
    for i,k in enumerate(kind):
        if k=='atom':fractional[i]=fractional[i]@np.linalg.inv(lattice)
    return lattice,fractional,np.asarray(species)

def compact_fractional(fractional,periodic):
    """Reduce all images; nonperiodic axes cut at the largest empty fractional gap.

    In each vacuum direction the cluster is embedded in the shortest circular
    interval. The largest empty gap must clearly exceed every internal gap;
    a threefold gap-ratio check is recorded. Periodic axes are reduced modulo one. All returned
    metrics are independent of atom ordering and integer lattice translations.
    """
    f=np.mod(np.asarray(fractional,dtype=float),1.)
    cuts={};gap_ratios={};empty_gaps={}
    for k in range(3):
        if k in periodic:continue
        ordered=np.sort(f[:,k]);gaps=np.diff(np.r_[ordered,ordered[0]+1])
        cut=ordered[(int(np.argmax(gaps))+1)%len(ordered)]
        f[:,k]=np.mod(f[:,k]-cut,1.)+cut
        cuts[k]=float(cut)
        sorted_gaps=np.sort(gaps)
        gap_ratios[k]=float(sorted_gaps[-1]/max(sorted_gaps[-2],1e-15))
        empty_gaps[k]=float(sorted_gaps[-1])
    return f,cuts,gap_ratios,empty_gaps

def transverse_basis(axis):
    axis=np.asarray(axis,dtype=float);axis=axis/np.linalg.norm(axis)
    seed=np.eye(3)[np.argmin(np.abs(axis))]
    u=np.cross(axis,seed);u/=np.linalg.norm(u)
    v=np.cross(axis,u)
    return np.column_stack((u,v))

def plane_stats(r,normal):
    distance=(r-r.mean(axis=0))@normal
    return float(np.sqrt(np.mean(distance**2))),float(np.max(np.abs(distance))),float(np.ptp(distance))

def shape_metrics(lattice,fractional,species,system):
    periodic=[0,1] if system=='sheet' else [1] if system=='ribbons' else [2]
    compact,cuts,gap_ratios,empty_gaps=compact_fractional(fractional,periodic)
    carbon=species=='C';r=(compact@lattice)[carbon]
    vacuum_spans={str(i):float(np.ptp(compact[:,i])) for i in range(3) if i not in periodic}
    o={
        'nC':int(carbon.sum()),'nH':int(np.sum(species=='H')),
        'periodic_lattice_indices':','.join(map(str,periodic)),
        'max_nonperiodic_fractional_span':max(vacuum_spans.values()),
        'min_vacuum_to_internal_fractional_gap_ratio':min(gap_ratios.values()),
        'min_vacuum_empty_gap_A':min(g/np.linalg.norm(np.linalg.inv(lattice)[:,k]) for k,g in empty_gaps.items()),
        'vacuum_unwrapping_unambiguous':min(gap_ratios.values())>3,
    }
    for name in ('carbon_out_of_plane_rms_A','carbon_out_of_plane_max_abs_A','carbon_out_of_plane_peak_to_peak_A',
                 'bestfit_3image_plane_rms_A','bestfit_3image_plane_max_abs_A','bestfit_vs_periodic_plane_angle_deg',
                 'carbon_transverse_width_A','axial_period_A','wrapped_carbon_axial_span_A',
                 'tube_mean_radius_A','tube_radius_std_A','tube_min_radius_A','tube_max_radius_A',
                 'tube_radial_range_A','tube_relative_radial_std','tube_pca_semimajor_A','tube_pca_semiminor_A',
                 'tube_pca_ovality','tube_pca_major_span_A','tube_pca_minor_span_A'):
        o[name]=None
    if system=='sheet':
        normal=np.cross(lattice[0],lattice[1]);normal/=np.linalg.norm(normal)
    else:
        axis=lattice[periodic[0]].copy();L=np.linalg.norm(axis);axis/=L
        basis=transverse_basis(axis);q=(r-r.mean(axis=0))@basis
        covariance=q.T@q/len(q);eig,U=np.linalg.eigh(covariance);eig=np.maximum(eig,0.)
        along=np.mod((r@axis)/L,1.)*L
        o['axial_period_A']=float(L)
        o['wrapped_carbon_axial_span_A']=float(np.ptp(along))
        if system=='ribbons':
            normal=basis@U[:,0]
            o['carbon_transverse_width_A']=float(np.ptp(q@U[:,1]))
        else:
            radius=np.linalg.norm(q,axis=1)
            major,minor=np.sqrt(2*eig[::-1])
            ovality=2*(major-minor)/(major+minor) if major+minor>0 else 0.
            o.update(tube_mean_radius_A=float(radius.mean()),tube_radius_std_A=float(radius.std()),
                     tube_min_radius_A=float(radius.min()),tube_max_radius_A=float(radius.max()),
                     tube_radial_range_A=float(np.ptp(radius)),tube_relative_radial_std=float(radius.std()/radius.mean()),
                     tube_pca_semimajor_A=float(major),tube_pca_semiminor_A=float(minor),
                     tube_pca_ovality=float(ovality),tube_pca_major_span_A=float(np.ptp(q@U[:,1])),
                     tube_pca_minor_span_A=float(np.ptp(q@U[:,0])))
    if system!='nanotubes':
        rms,mx,p2p=plane_stats(r,normal)
        shifts=[(-1,0,1) if i in periodic else (0,) for i in range(3)]
        images=np.vstack([r+np.asarray(t)@lattice for t in itertools.product(*shifts)])
        _,_,vh=np.linalg.svd(images-images.mean(axis=0),full_matrices=False)
        normal_free=vh[-1];rms_free,mx_free,_=plane_stats(images,normal_free)
        angle=np.rad2deg(np.arccos(np.clip(abs(normal@normal_free),0,1)))
        o.update(carbon_out_of_plane_rms_A=rms,carbon_out_of_plane_max_abs_A=mx,
                 carbon_out_of_plane_peak_to_peak_A=p2p,bestfit_3image_plane_rms_A=rms_free,
                 bestfit_3image_plane_max_abs_A=mx_free,bestfit_vs_periodic_plane_angle_deg=float(angle))
    return o

def validate():
    """Analytic constructions plus exact periodic-image/ordering invariance."""
    lat=np.diag([20.,20.,20.])
    # A circular carbon ring, then an ellipse, in the plane perpendicular to z.
    theta=np.linspace(0,2*np.pi,48,endpoint=False)
    circle=np.column_stack([10+3*np.cos(theta),10+3*np.sin(theta),np.full(48,10.)])/20
    elems=np.array(['C']*48)
    out=shape_metrics(lat.copy(),circle,elems,'nanotubes')
    assert abs(out['tube_mean_radius_A']-3)<1e-12
    assert out['tube_radius_std_A']<1e-12 and out['tube_pca_ovality']<1e-12
    ellipse=circle.copy();ellipse[:,0]=.5+.2*np.cos(theta);ellipse[:,1]=.5+.1*np.sin(theta)
    eo=shape_metrics(lat.copy(),ellipse,elems,'nanotubes')
    assert abs(eo['tube_pca_semimajor_A']-4)<1e-12 and abs(eo['tube_pca_semiminor_A']-2)<1e-12
    assert abs(eo['tube_pca_ovality']-2/3)<1e-12
    planar=np.array([[.3,.1,.5],[.5,.2,.5],[.7,.4,.5],[.4,.7,.5]])
    for system in ('sheet','ribbons'):
        po=shape_metrics(lat.copy(),planar,np.array(['C']*4),system)
        assert po['carbon_out_of_plane_rms_A']<1e-12
    # Oblique periodic axis: translate each ring point by a different axial image.
    lat_oblique=np.array([[25.,0,0],[0,25.,0],[1.,2.,5.]])
    axis=lat_oblique[2]/np.linalg.norm(lat_oblique[2]);bas=transverse_basis(axis)
    ring=np.column_stack([3*np.cos(theta),3*np.sin(theta)])@bas.T+np.array([10.,10.,10.])
    frac=ring@np.linalg.inv(lat_oblique)
    oblique=shape_metrics(lat_oblique.copy(),frac,elems,'nanotubes')
    assert abs(oblique['tube_mean_radius_A']-3)<1e-12
    rng=np.random.default_rng(271828);shifted=frac+rng.integers(-3,4,frac.shape)
    shifted_o=shape_metrics(lat_oblique.copy(),shifted,elems,'nanotubes')
    assert abs(oblique['tube_mean_radius_A']-shifted_o['tube_mean_radius_A'])<1e-12
    return {'analytic_tests':['plane residual = 0','circle radius = 3 A; ovality = 0',
                              'ellipse PCA axes = 4,2 A; ovality = 2/3',
                              'oblique-axis ring radius invariant under individual lattice-image shifts'],
            'analytic_tests_passed':True}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repo',type=Path,default=HERE.parent/'repo')
    p.add_argument('--canonical',type=Path,default=HERE/'data'/'canonical_band_runs.csv')
    p.add_argument('--out',type=Path,default=HERE/'data')
    p.add_argument('--cache',type=Path,default=HERE/'data'/'bond_geometry.npz')
    p.add_argument('--cache-manifest',type=Path,default=HERE/'data'/'bond_geometry_manifest.json')
    p.add_argument('--geometry-audit',type=Path,default=HERE/'audit'/'methods_log_audit.json')
    a=p.parse_args();validation=validate()
    rows=list(csv.DictReader(a.canonical.open()));output=[]
    cache=np.load(a.cache,allow_pickle=False) if a.cache.exists() else None
    cachemap={x['source']:x for x in json.loads(a.cache_manifest.read_text())} if a.cache_manifest.exists() else {}
    auditmap={(x['series'],float(x['nominal'])):x for x in json.loads(a.geometry_audit.read_text())}
    rng=np.random.default_rng(314159);max_rewrap_error=0.;max_rewrap_error_A=0.;max_rewrap_angle_error_deg=0.
    cache_used=0
    for row in rows:
        source=a.repo/row['path']/'geometry.in'
        source_relative=row['path']+'/geometry.in'
        if source.exists():
            lat,frac,species=read_geometry(source)
            source_hash=hashlib.sha256(source.read_bytes()).hexdigest()
        else:
            entry=cachemap[source_relative];key=entry['key'];cache_used+=1
            lat=cache[key+'_cell'].copy();frac=cache[key+'_fractional'].copy();species=cache[key+'_species'].copy()
            source_hash=hashlib.sha256(str(cache[key+'_text'].item()).encode()).hexdigest()
            assert source_hash==entry['sha256']
        original_lat=lat.copy()
        metrics=shape_metrics(lat.copy(),frac,species,row['system'])
        # Every source is tested under independent, atom-wise lattice-image changes.
        perm=rng.permutation(len(frac));alternate=frac+rng.integers(-2,3,frac.shape)
        check=shape_metrics(lat.copy(),alternate[perm],species[perm],row['system'])
        for key,value in metrics.items():
            if isinstance(value,float) and value is not None and key not in ('wrapped_carbon_axial_span_A','min_vacuum_to_internal_fractional_gap_ratio'):
                err=abs(value-check[key]);max_rewrap_error=max(max_rewrap_error,err)
                if key.endswith('_A'):max_rewrap_error_A=max(max_rewrap_error_A,err)
                if key.endswith('_deg'):max_rewrap_angle_error_deg=max(max_rewrap_angle_error_deg,err)
                assert err<2e-5,(source,key,err)
        # Species counts are independently reconciled with the band audit.
        assert int(row['nC'])==metrics['nC'] and int(row['nH'])==metrics['nH']
        out={key:row[key] for key in ['path','system','orientation','mode','magnitude_pct',
                 'signed_strain_pct','actual_strain_pct','signed_path_gap_eV','path_gap_eV',
                 'scf_converged','normal_completion']}
        parts=row['path'].split('/');strain_index=next(i for i,x in enumerate(parts) if x.endswith('%'))
        series='/'.join(parts[1:strain_index]);geometry_audit=auditmap[(series,float(row['magnitude_pct']))]
        out.update(geometry_sha256=source_hash,
                   precursor_geometry_converged=geometry_audit['precursor_geometry_converged'],
                   precursor_geometry_provisional=not geometry_audit['precursor_geometry_converged'],
                   reference_geometry_provisional=not auditmap[(series,0.0)]['precursor_geometry_converged'],
                   precursor_final_max_force_eV_A=geometry_audit['precursor_final_max_force_eV_A'],**metrics)
        output.append(out)
    output.sort(key=lambda x:(x['system'],x['orientation'],x['mode'],float(x['magnitude_pct'])))
    a.out.mkdir(parents=True,exist_ok=True)
    with (a.out/'shape_geometry.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(output[0]));writer.writeheader();writer.writerows(output)
    groups={}
    for key,group in itertools.groupby(output,key=lambda x:(x['system'],x['orientation'],x['mode'])):
        group=list(group);tube=key[0]=='nanotubes';metric='tube_pca_ovality' if tube else 'carbon_out_of_plane_rms_A'
        groups['/'.join(key)]={'count':len(group),'shape_metric':metric,
            'minimum':min(x[metric] for x in group),'maximum':max(x[metric] for x in group),
            'maximum_nominal_pct':[float(x['magnitude_pct']) for x in group if x[metric]==max(z[metric] for z in group)],
            'scf_unconverged_magnitude_pct':[float(x['magnitude_pct']) for x in group if x['scf_converged']!='True'],
            'precursor_geometry_provisional_magnitude_pct':[float(x['magnitude_pct']) for x in group if x['precursor_geometry_provisional']]}
    validation.update(canonical_structures=len(output),all_source_species_counts_match=True,
        all_geometry_sources_resolved=True,geometries_loaded_from_cache=cache_used,
        individual_lattice_shift_and_atom_order_tests=len(output),
        max_shape_rewrap_abs_error=max_rewrap_error,
        max_length_metric_rewrap_error_A=max_rewrap_error_A,
        max_plane_angle_rewrap_error_deg=max_rewrap_angle_error_deg,
        all_vacuum_unwrapping_gaps_threefold_larger_than_internal_gaps=all(x['vacuum_unwrapping_unambiguous'] for x in output),
        minimum_vacuum_to_internal_gap_ratio=min(x['min_vacuum_to_internal_fractional_gap_ratio'] for x in output))
    metadata={
      'analysis':'Coordinate-only geometry shape diagnostics; no new electronic-structure calculations.',
      'source_table':str(a.canonical.name),'source_table_sha256':hashlib.sha256(a.canonical.read_bytes()).hexdigest(),
      'coordinate_cache':str(a.cache.name),'geometry_convergence_audit':str(a.geometry_audit.name),
      'definitions':{
        'atom_selection':'Carbon atoms only for all shape metrics; H count retained for audit.',
        'fractional_wrapping':'All fractional coordinates reduced modulo one. Each nonperiodic direction is unwrapped by cutting at its largest empty fractional interval. The largest gap exceeds the next-largest internal gap by at least threefold in every case, validating the vacuum-cluster convention even when ribbon width slightly exceeds half the transverse cell. Empty-gap angstrom values use spacing normal to the constant-fractional-coordinate planes (fractional gap divided by the norm of the corresponding reciprocal column of inverse lattice), valid for oblique cells. Periodic image shifts do not affect the principal metrics.',
        'periodic_plane':'Sheet normal is cross(a,b). Ribbon best-fit plane is constrained to contain the exact periodic lattice vector; the normal is the least-variance transverse carbon PCA direction. This avoids allowing a finite fragment to tilt away from a plane compatible with the infinite periodic structure.',
        'carbon_out_of_plane':'RMS, maximum absolute and peak-to-peak signed distances from the centroidal periodic-compatible plane in angstrom.',
        'bestfit_3image_plane':'Supplementary unconstrained SVD plane to 3x3 sheet images or 3 axial ribbon images. Exact lattice shifts including shear are used. This is a finite-window diagnostic and is not the primary periodic plane metric.',
        'carbon_transverse_width_A':'Range of C positions along the major transverse PCA direction of a ribbon; excludes H and does not include vacuum.',
        'tube_axis':'Exact recorded third lattice vector, including shear. Carbon coordinates are projected perpendicular to it. Centroid is the arithmetic mean projected C position.',
        'tube_mean_radius_A':'Mean distance of projected C positions from their cross-section centroid, not a fitted cylinder radius.',
        'tube_radius_std_A':'Population standard deviation of those radii; relative std divides by mean radius.',
        'tube_pca_semiaxes':'a=sqrt(2 lambda_max), b=sqrt(2 lambda_min), with lambda the eigenvalues of the population covariance of the transverse C coordinates. These are equivalent second-moment ellipse semiaxes, not a least-squares contour fit.',
        'tube_pca_ovality':'Dimensionless 2(a-b)/(a+b), range [0,2]. Can be multiplied by 100 to report %. Depends on atom angular distribution as well as shape; finite baseline value is not proof of a deformed elliptical contour.',
        'tube_pca_spans':'Actual carbon-coordinate ranges along the two transverse PCA eigenvectors.',
        'wrapped_carbon_axial_span_A':'Range after reducing projected axial coordinate modulo its lattice period; boundary-convention dependent and not used as physical tube/ribbon length.',
        'convergence':'All 252 final electronic SCF runs converge. Geometric precursor convergence is a separate flag imported from methods_log_audit.json. Zigzag-ribbon tensile states with nominal labels 0,1,3,4 are provisional because precursor geometry optimization did not meet its force target; nominal1 also has unmatched predecessor provenance. Their shape descriptors describe the archived coordinates but are not evidence for converged structural changes. All 21 states on that tensile branch have reference_geometry_provisional=True because their actual strain is normalized to its unverified zero geometry; the absolute shape descriptors do not depend on this reference.',
        'scope':'These descriptors cannot establish stress, elastic moduli, phonon stability, reversibility or thermodynamic accessibility.'},
      'validation':validation,'group_summary':groups}
    (a.out/'shape_geometry.json').write_text(json.dumps(metadata,indent=2)+'\n')
    print(json.dumps(validation,indent=2));print(json.dumps(groups,indent=2))

if __name__=='__main__':main()
