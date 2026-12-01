#!/usr/bin/env python3
"""Reproducible geometry-only analysis of the 252 archived biphenylene states.

Run --repo PATH once to archive exact geometry.in texts. Subsequent runs require
only bundled CSV/NPZ data. No DFT or force evaluation is performed.

C-C reference graph: explicit periodic image edges within 1.80 A in each branch's
zero geometry. The same image-aware edges are tracked after continuous fractional
unwrapping. Hoppe ECN uses ONLY these reference C neighbors, not a dynamic bonding
assignment. New contacts / long reference edges use an explicit diagnostic 1.85 A
threshold. Neither is a bond-order, bond-rupture, or stability determination.

Rings: chordless, simple, zero-winding cycles of length 4/6/8 in the lifted periodic
graph, deduplicated under cyclic order, reversal, and lattice translations. Rings
are reference labels and are tracked even when the current geometry is distorted.
"""
from pathlib import Path
import argparse, csv, json, hashlib, itertools, math
from collections import Counter, defaultdict
import numpy as np

BASE=Path(__file__).resolve().parents[1]
REF_CUTOFF=1.80
CONTACT_CUTOFF=1.85
ECN_TOL=1e-12
ECN_MAXITER=1000

def read_csv(path):
 with path.open() as f:return list(csv.DictReader(f))

def write_csv(path,rows):
 fields=list(dict.fromkeys(k for r in rows for k in r))
 with path.open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)

def parse_geometry(text):
 lines=[x.split('#')[0].split() for x in text.splitlines()];lines=[x for x in lines if x]
 H=np.array([[float(v) for v in x[1:4]] for x in lines if x[0]=='lattice_vector'])
 a=[x for x in lines if x[0] in ('atom','atom_frac')]
 if H.shape!=(3,3):raise ValueError('Expected three lattice vectors')
 f=np.array([[float(v) for v in x[1:4]] for x in a])
 for i,x in enumerate(a):
  if x[0]=='atom':f[i]=f[i]@np.linalg.inv(H)
 return H,f,[x[4] for x in a]

def shifts_for(axes):
 return list(itertools.product(*[(-1,0,1) if k in axes else (0,) for k in range(3)]))

def canonical_edge(i,j,t):
 a=(int(i),int(j),*map(int,t));b=(int(j),int(i),*map(int,-np.array(t)))
 return min(a,b)

def make_edges(H,f,species,axes,cutoff=REF_CUTOFF,include_h=False):
 edges=set();idx=[i for i,s in enumerate(species) if s=='C' or include_h]
 for i in idx:
  for j in idx:
   if species[i]!='C' and species[j]!='C':continue
   threshold=cutoff if species[i]==species[j]=='C' else 1.25
   for t in shifts_for(axes):
    if i==j and t==(0,0,0):continue
    d=np.linalg.norm((f[j]+np.array(t)-f[i])@H)
    if 1e-6<d<threshold:edges.add(canonical_edge(i,j,t))
 return sorted(edges)

def directed_graph(edges):
 d=defaultdict(list)
 for i,j,*t in edges:
  t=tuple(t);d[i].append((j,t));d[j].append((i,tuple(-np.array(t))))
 return d

def edge_vectors(H,f,edges):
 return np.array([(f[j]+np.array(t)-f[i])@H for i,j,*t in edges])

def cycle_key(nodes):
 choices=[]
 for seq in (nodes,list(reversed(nodes))):
  for j in range(len(seq)):
   z=seq[j:]+seq[:j];offset=np.array(z[0][1:]);choices.append(tuple((x[0],*map(int,np.array(x[1:])-offset)) for x in z))
 return min(choices)

def find_rings(edges,carbon_indices):
 adj=directed_graph(edges);edge_set=set(edges);rings=set()
 def has_edge(a,b):return canonical_edge(a[0],b[0],np.array(b[1:])-np.array(a[1:])) in edge_set
 def chordless(nodes):
  n=len(nodes)
  return not any(has_edge(nodes[i],nodes[j]) for i in range(n) for j in range(i+1,n) if j-i not in (1,n-1))
 for start_i in carbon_indices:
  start=(start_i,0,0,0)
  def visit(path,visited):
   last=path[-1]
   for j,t in adj[last[0]]:
    nxt=(j,*map(int,np.array(last[1:])+np.array(t)))
    if nxt==start:
     if len(path) in (4,6,8) and chordless(path):rings.add(cycle_key(path))
    elif len(path)<8 and nxt not in visited:
     # Any edge from a new vertex to an earlier non-start vertex would be a chord.
     if any(has_edge(nxt,q) for q in path[1:-1]):continue
     visit(path+[nxt],visited|{nxt})
  visit([start],{start})
 return sorted(rings,key=lambda x:(len(x),x))

def hoppe_ecns(distances):
 d=np.array(distances,float)
 if len(d)==0:return (0.,float('nan'),0,False)
 mean=float(d.min())
 for it in range(1,ECN_MAXITER+1):
  w=np.exp(1-(d/mean)**6);new=float(np.dot(w,d)/w.sum())
  if abs(new-mean)<ECN_TOL:
   mean=new;return (float(np.exp(1-(d/mean)**6).sum()),mean,it,True)
  mean=new
 return (float(np.exp(1-(d/mean)**6).sum()),mean,it,False)

def angles_at_vertices(x):
 u=np.roll(x,1,axis=0)-x;v=np.roll(x,-1,axis=0)-x
 return np.rad2deg(np.arccos(np.clip(np.sum(u*v,axis=1)/(np.linalg.norm(u,axis=1)*np.linalg.norm(v,axis=1)),-1,1)))

def local_angles(H,f,adj,i):
 vec=np.array([(f[j]+np.array(t)-f[i])@H for j,t in adj[i]])
 out=[]
 for a,b in itertools.combinations(vec,2):out.append(np.rad2deg(np.arccos(np.clip(np.dot(a,b)/np.linalg.norm(a)/np.linalg.norm(b),-1,1))))
 return np.array(out)

def poav(H,f,adj,i):
 vec=np.array([(f[j]+np.array(t)-f[i])@H for j,t in adj[i]])
 if len(vec)!=3:return float('nan')
 u=vec/np.linalg.norm(vec,axis=1)[:,None];axis=np.cross(u[1]-u[0],u[2]-u[0]);norm=np.linalg.norm(axis)
 if norm<1e-12:return float('nan')
 axis/=norm
 return float(np.rad2deg(np.arcsin(np.clip(abs(np.dot(axis,u[0])),0,1))))

def metrics(values,prefix):
 a=np.array(values,float);a=a[np.isfinite(a)]
 if not len(a):return {prefix+k:float('nan') for k in ['mean','std','min','max','median','q25','q75']}
 return {prefix+'mean':float(a.mean()),prefix+'std':float(a.std()),prefix+'min':float(a.min()),prefix+'max':float(a.max()),prefix+'median':float(np.median(a)),prefix+'q25':float(np.quantile(a,.25)),prefix+'q75':float(np.quantile(a,.75))}

def main():
 p=argparse.ArgumentParser();p.add_argument('--repo',type=Path);p.add_argument('--output-dir',type=Path,default=BASE/'data');args=p.parse_args();out=args.output_dir;out.mkdir(exist_ok=True,parents=True)
 rows=read_csv(BASE/'data/canonical_band_runs.csv');archive=BASE/'data/bond_geometry.npz';manifest=[]
 if args.repo:
  packed={}
  for idx,r in enumerate(rows):
   key=f'g{idx:03d}';txt=(args.repo/r['path']/'geometry.in').read_text();H,f,s=parse_geometry(txt)
   packed[key+'_text']=np.array(txt);packed[key+'_cell']=H;packed[key+'_fractional']=f;packed[key+'_species']=np.array(s)
   manifest.append({'key':key,'source':r['path']+'/geometry.in','sha256':hashlib.sha256(txt.encode()).hexdigest(),'system':r['system'],'orientation':r['orientation'],'mode':r['mode'],'magnitude_pct':float(r['magnitude_pct'])})
  np.savez_compressed(archive,**packed);(BASE/'data/bond_geometry_manifest.json').write_text(json.dumps(manifest,indent=2))
 else:manifest=json.loads((BASE/'data/bond_geometry_manifest.json').read_text())
 packed=np.load(archive,allow_pickle=False);by_path={x['source'].removesuffix('/geometry.in'):x for x in manifest}
 groups=defaultdict(list)
 for r in rows:groups[(r['system'],r['orientation'],r['mode'])].append(r)
 summary=[];atom_rows=[];ring_rows=[];edge_rows=[];graph_archive={};checks=[];all_ecn_converged=True
 for family,rs in groups.items():
  rs=sorted(rs,key=lambda r:float(r['magnitude_pct']));r0=rs[0];mk=by_path[r0['path']]['key'];H0=packed[mk+'_cell'];f0=packed[mk+'_fractional'];species=list(packed[mk+'_species']);C=[i for i,s in enumerate(species) if s=='C'];axes=[0,1] if family[0]=='sheet' else [int(r0['axial_lattice_index'])-1]
  # Canonical periodic fractional gauge. Nonperiodic coordinates remain untouched.
  f0=f0.copy();f0[:,axes]%=1
  edges=make_edges(H0,f0,species,axes);sigma_edges=make_edges(H0,f0,species,axes,include_h=True);adj=directed_graph(edges);sigma=directed_graph(sigma_edges);rings=find_rings(edges,C);deg=Counter(len(adj[i]) for i in C)
  vectors0=edge_vectors(H0,f0,edges);lengths0=np.linalg.norm(vectors0,axis=1)
  excluded=[e for e in make_edges(H0,f0,species,axes,cutoff=3.0) if e not in set(edges)]
  nearest_excluded=float(np.linalg.norm(edge_vectors(H0,f0,excluded),axis=1).min())
  cutoff_robust=all(make_edges(H0,f0,species,axes,cutoff=c)==edges for c in [1.60,2.00])
  axis=H0[int(r0['axial_lattice_index'])-1];axis=axis/np.linalg.norm(axis);cos2=(vectors0@axis/lengths0)**2
  orientation=np.where(cos2>=.75,'axial_0to30deg',np.where(cos2<=.25,'transverse_60to90deg','oblique_30to60deg'))
  angles0={i:local_angles(H0,f0,adj,i) for i in C};ringref=[]
  for ring in rings:
   x=np.array([(f0[i]+np.array(t))@H0 for i,*t in ring]);ringref.append((np.linalg.norm(np.roll(x,-1,axis=0)-x,axis=1),angles_at_vertices(x)))
  ecn0={i:hoppe_ecns([np.linalg.norm((f0[j]+np.array(t)-f0[i])@H0) for j,t in adj[i]])[0] for i in C}
  fk='__'.join(family);graph_archive[fk]={'periodic_axes_zero_based':axes,'reference_source':r0['path']+'/geometry.in','reference_fractional_gauge':'periodic components modulo one','reference_cutoff_A':REF_CUTOFF,'maximum_reference_cc_length_A':float(lengths0.max()),'nearest_excluded_cc_contact_A':nearest_excluded,'graph_identical_cutoffs1p6_and2p0A':cutoff_robust,'cc_edges':[list(e) for e in edges],'sigma_edges':[list(e) for e in sigma_edges],'reference_rings':[[list(q) for q in ring] for ring in rings],'degree_counts':{str(k):v for k,v in deg.items()},'ring_counts':dict(Counter(str(len(r)) for r in rings)),'edge_orientation':list(orientation),'orientation_definition':'squared cosine relative to reference loading axis: axial >=.75; transverse <=.25; oblique otherwise'}
  ringcount=Counter(len(r) for r in rings);expected_edges=9 if family[0]=='sheet' else 72 if family[0]=='nanotubes' else 71 if family[1]=='armchair' else 70
  expected_rings={4:1,6:1,8:1} if family[0]=='sheet' else {4:8,6:8,8:8} if family[0]=='nanotubes' else {4:8,6:8,8:7} if family[1]=='armchair' else {4:7,6:8,8:7}
  checks.append({'family':fk,'reference_nC':len(C),'maximum_reference_cc_length_A':float(lengths0.max()),'nearest_excluded_cc_contact_A':nearest_excluded,'graph_identical_cutoffs1p6_and2p0A':cutoff_robust,'reference_edges':len(edges),'edge_count_pass':len(edges)==expected_edges,'reference_degree_counts':dict(deg),'ring_counts':dict(ringcount),'expected_bulk_ring_counts_pass':dict(ringcount)==expected_rings if expected_rings else None,'face_euler_count_pass':len(rings)==len(edges)-len(C),'sigma_degree3_all_C':all(len(sigma[i])==3 for i in C)})
  if len(edges)!=expected_edges or (expected_rings and dict(ringcount)!=expected_rings):raise RuntimeError(f'Reference graph/ring validation failed: {checks[-1]}')
  previous=f0.copy()
  for r in rs:
   item=by_path[r['path']];k=item['key'];H=packed[k+'_cell'];raw=packed[k+'_fractional'].copy()
   if list(packed[k+'_species'])!=species:raise ValueError('Atom species/order changed')
   f=raw.copy();f[:,axes]%=1;f[:,axes]+=np.rint(previous[:,axes]-f[:,axes]);step_shift=float(np.max(np.abs(f[:,axes]-previous[:,axes])));previous=f.copy()
   n=float(r['magnitude_pct']);provisional=family==('ribbons','zigzag','strain') and n in [0,1,3,4]
   info={'path':r['path'],'geometry_archive_key':k,'system':r['system'],'orientation':r['orientation'],'mode':r['mode'],'magnitude_pct':n,'actual_strain_pct':float(r['actual_strain_pct']),'signed_path_gap_eV':float(r['signed_path_gap_eV']),'precursor_force_provisional':provisional,'reference_geometry_provisional':family==('ribbons','zigzag','strain')}
   vectors=edge_vectors(H,f,edges);lengths=np.linalg.norm(vectors,axis=1);strain=100*(lengths/lengths0-1)
   angular=np.concatenate([local_angles(H,f,adj,i)-angles0[i] for i in C])
   # New contacts use the same unwrapped gauge, so image-edge IDs remain comparable.
   current_edges=make_edges(H,f,species,axes,CONTACT_CUTOFF);new=set(current_edges)-set(edges)
   s=dict(info);s.update(nC=len(C),n_cc_reference_edges=len(edges),n_reference_rings=len(rings),cc_mean_A=float(lengths.mean()),cc_std_A=float(lengths.std()),cc_min_A=float(lengths.min()),cc_max_A=float(lengths.max()),cc_CV_pct=float(100*lengths.std()/lengths.mean()),bond_strain_mean_pct=float(strain.mean()),bond_strain_std_pct=float(strain.std()),bond_strain_min_pct=float(strain.min()),bond_strain_max_pct=float(strain.max()),cc_angle_change_rms_deg=float(np.sqrt(np.mean(angular**2))),cc_angle_change_maxabs_deg=float(np.max(abs(angular))),n_new_cc_contacts_lt1p85A=len(new),n_reference_cc_edges_gt1p85A=int(np.sum(lengths>CONTACT_CUTOFF)),maximum_fractional_axial_step=step_shift)
   for name in ['axial_0to30deg','transverse_60to90deg','oblique_30to60deg']:
    mask=orientation==name;s['n_bonds_'+name]=int(mask.sum());s['bond_strain_'+name+'_mean_pct']=float(strain[mask].mean()) if mask.any() else float('nan');s['bond_strain_'+name+'_std_pct']=float(strain[mask].std()) if mask.any() else float('nan')
   s['bond_strain_cos2_weighted_pct']=float(np.average(strain,weights=cos2)) if cos2.sum()>0 else float('nan');s['bond_strain_sin2_weighted_pct']=float(np.average(strain,weights=1-cos2)) if (1-cos2).sum()>0 else float('nan')
   # Existing-network non-affine bond-length residual relative to the full cell affine map.
   affine=np.array([(f0[j]+np.array(t)-f0[i])@H for i,j,*t in edges]);nonaffine=lengths-np.linalg.norm(affine,axis=1);s['nonaffine_bond_length_rms_A']=float(np.sqrt(np.mean(nonaffine**2)))
   current_atoms=[]
   for i in C:
    ds=[np.linalg.norm((f[j]+np.array(t)-f[i])@H) for j,t in adj[i]];ecn,dav,it,ok=hoppe_ecns(ds);all_ecn_converged &= ok
    cls='edge' if len(adj[i])==2 else 'interior' if len(adj[i])==3 else 'other'
    a=dict(info);a.update(atom_index_1based=i+1,reference_carbon_degree=len(adj[i]),environment=cls,ecn_fixed_reference=ecn,ecn_change=ecn-ecn0[i],weighted_cc_mean_A=dav,ecn_iterations=it,ecn_converged=ok,poav_abs_deg=poav(H,f,sigma,i),poav_reference_sigma_degree=len(sigma[i]));atom_rows.append(a);current_atoms.append(a)
   for cls in ['all','edge','interior']:
    aa=[a for a in current_atoms if cls=='all' or a['environment']==cls]
    s['nC_'+cls]=len(aa)
    for field,label in [('ecn_fixed_reference','ecn'),('ecn_change','ecn_change'),('weighted_cc_mean_A','weighted_cc_A'),('poav_abs_deg','poav_deg')]:s.update(metrics([a[field] for a in aa],cls+'_'+label+'_'))
   summary.append(s)
   for b,(edge,L,L0,eps,orient) in enumerate(zip(edges,lengths,lengths0,strain,orientation)):
    e=dict(info);e.update(reference_edge_id=b,atom_i_1based=edge[0]+1,atom_j_1based=edge[1]+1,image_x=edge[2],image_y=edge[3],image_z=edge[4],reference_length_A=float(L0),length_A=float(L),relative_bond_strain_pct=float(eps),reference_orientation=orient,reference_cos2=float(cos2[b]));edge_rows.append(e)
   all_ring_angle_changes=[]
   for size in [4,6,8]:
    indices=[i for i,ring in enumerate(rings) if len(ring)==size];dl=[];da=[];length_samples=[];angle_samples=[]
    for idx in indices:
     ring=rings[idx];x=np.array([(f[i]+np.array(t))@H for i,*t in ring]);ll=np.linalg.norm(np.roll(x,-1,axis=0)-x,axis=1);aa=angles_at_vertices(x);l0,a0=ringref[idx];dl.extend(100*(ll/l0-1));da.extend(aa-a0);length_samples.extend(ll);angle_samples.extend(aa)
    q=dict(info);q.update(ring_size=size,n_reference_rings=len(indices),ring_bond_length_mean_A=float(np.mean(length_samples)) if indices else float('nan'),ring_bond_length_std_A=float(np.std(length_samples)) if indices else float('nan'),ring_bond_strain_mean_pct=float(np.mean(dl)) if indices else float('nan'),ring_bond_strain_std_pct=float(np.std(dl)) if indices else float('nan'),ring_angle_mean_deg=float(np.mean(angle_samples)) if indices else float('nan'),ring_angle_change_rms_deg=float(np.sqrt(np.mean(np.square(da)))) if indices else float('nan'),ring_angle_change_maxabs_deg=float(np.max(np.abs(da))) if indices else float('nan'));ring_rows.append(q)
    s[f'ring{size}_angle_change_rms_deg']=q['ring_angle_change_rms_deg']
    s[f'ring{size}_bond_strain_mean_pct']=q['ring_bond_strain_mean_pct']
    all_ring_angle_changes.extend(da)
   s['reference_ring_angle_change_rms_deg']=float(np.sqrt(np.mean(np.square(all_ring_angle_changes))))
   # Validation under arbitrary per-atom periodic translations and repeated gauge recovery.
   if n in [0,7,9,10,20]:
    rng=np.random.default_rng(712+int(n));translated=raw.copy();translated[:,axes]+=rng.integers(-3,4,size=(len(raw),len(axes)));recovered=translated.copy();recovered[:,axes]%=1;recovered[:,axes]+=np.rint(f[:,axes]-recovered[:,axes]);error=float(np.max(abs(np.linalg.norm(edge_vectors(H,recovered,edges),axis=1)-lengths)))
    if error>1e-10:raise RuntimeError('Periodic translation invariance failed')
    checks.append({'path':r['path'],'periodic_translation_max_bond_error_A':error})
  # Hoppe ECN scale invariance is structural to its normalized-distance definition.
  maxerr=0.;maxdaverr=0.
  for i in C:
   dd=[np.linalg.norm((f0[j]+np.array(t)-f0[i])@H0) for j,t in adj[i]];e,d,_,_=hoppe_ecns(dd)
   for scale in [.8,1.2,2.]:
    es,ds,_,_=hoppe_ecns(np.array(dd)*scale);maxerr=max(maxerr,abs(e-es));maxdaverr=max(maxdaverr,abs(ds-scale*d))
  checks.append({'family':fk,'ecn_uniform_scale_max_error':maxerr,'weighted_length_scale_max_error_A':maxdaverr})
 zeros=[s for s in summary if s['magnitude_pct']==0];zeroerr=max(max(abs(s['bond_strain_mean_pct']),abs(s['bond_strain_std_pct']),abs(s['cc_angle_change_rms_deg']),abs(s['all_ecn_change_mean'])) for s in zeros)
 if zeroerr>1e-10 or not all_ecn_converged:raise RuntimeError('Zero-reference or ECN convergence check failed')
 write_csv(out/'bond_summary.csv',summary);write_csv(out/'bond_atoms.csv',atom_rows);write_csv(out/'bond_rings.csv',ring_rows);write_csv(out/'bond_edges.csv',edge_rows)
 (out/'bond_reference_graphs.json').write_text(json.dumps(graph_archive,indent=2))
 validation={'n_states':len(summary),'n_atom_rows':len(atom_rows),'n_ring_family_rows':len(ring_rows),'n_reference_edge_rows':len(edge_rows),'all_ecn_iterations_converged':all_ecn_converged,'zero_reference_max_error':zeroerr,'checks':checks,'definitions':{'reference_cc_cutoff_A':REF_CUTOFF,'geometric_contact_threshold_A':CONTACT_CUTOFF,'ecn':'Iterative fixed-reference carbon-only Hoppe: initialize dbar=min(d), repeatedly weighted average with exp[1-(d/dbar)^6], tol1e-12A, max1000; then sum final weights.','ecn_neighbor_policy':'Reference zero-state carbon neighbors, image indexed; new contacts excluded from ECN but separately counted.','poav':'Absolute equal-angle POAV pyramidalization from three reference sigma-neighbor vectors, including bonded H at edges; not orbital hybridization or bond-order analysis.','ring_policy':'Chordless simple zero-winding 4/6/8 cycles in lifted reference graph; reference labels retained under deformation.','reference_ring_angle_change_rms':'RMS over all vertices of all reference 4/6/8 rings, equivalently ring-size/count-weighted RMS of family-specific angular changes.','cc_angle_change_rms':'RMS over every unordered reference C-C neighbor-vector pair about each carbon; degree3 contributes3 angles and edge degree2 contributes1 angle. Ring angles are separate polygon-vertex angles.','atom_identity':'Original geometry.in atom sequence, preserved as 1-based IDs; no sorting or matching by nearest current atom.','std':'population standard deviation (ddof=0)','unwrapping':'Periodic fractional components modulo one, then integer images chosen closest to preceding strain state, independently per atom.','nonaffine_length':'RMS of tracked bond length minus length under reference-fractional/full-current-cell affine map; cell vacuum axes are fixed in one-dimensional sweeps.','geometry_flags':'Four zigzag-ribbon tensile precursors nominal0,1,3,4 are provisional; all21 members inherit a provisional zero geometry for relative descriptors. Carbon-only edges/interiors defined by reference carbon degree2/3; hydrogen termination separately enters POAV.'}}
 (out/'bond_validation.json').write_text(json.dumps(validation,indent=2));print(json.dumps({'states':len(summary),'zero_error':zeroerr,'graph_counts':[c for c in checks if 'reference_nC' in c],'max_fractional_step':max(s['maximum_fractional_axial_step'] for s in summary)},indent=2))
if __name__=='__main__':main()
