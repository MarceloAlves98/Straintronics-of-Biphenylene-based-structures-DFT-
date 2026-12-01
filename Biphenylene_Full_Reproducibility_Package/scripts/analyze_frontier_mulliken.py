#!/usr/bin/env python3
"""Indexed frontier Mulliken analysis of archived SCF-grid states (not fat bands).

--repo PATH imports original Mulliken.out files once. Without it, all summaries
are regenerated from the compact cache. The six base states n-2,...,n+3 are
retained, expanding the atom/l cache wherever needed to contain their COMPLETE
contiguous near-degenerate clusters at 1 meV on each SCF k point. All SCF
energies/occupations are cached. Signed Mulliken weights are never clipped,
occupation-multiplied, or interpreted as probabilities. No IPR or weighted
geometric averages are computed. Group geometry statistics are unweighted.
"""
from pathlib import Path
import argparse,csv,json,re,hashlib,subprocess,bisect,itertools
from collections import defaultdict,Counter
from concurrent.futures import ThreadPoolExecutor,as_completed
import numpy as np

BASE=Path(__file__).resolve().parents[1]
ATOM_RE=re.compile(rb'(?m)^Atom number\s+(\d+):[ \t]*$')
K_RE=re.compile(rb'(?m)^k point number:\s+(\d+):\s*\(([^)]*)\s*\);\s*weight:\s*([^\s]+)')
ROW_RE=re.compile(rb'(?m)^[ \t]+(\d+)[ \t]+([-+.\dEe]+)[ \t]+([-+.\dEe]+)[ \t]+[^\r\n]+$')
UUID_RE=re.compile(rb'aims_uuid\s*:\s*([A-Fa-f0-9-]+)')

def readcsv(p):
 with p.open() as f:return list(csv.DictReader(f))
def writecsv(p,rows):
 fields=list(dict.fromkeys(k for r in rows for k in r))
 with p.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def cluster(E,j,tol):
 lo=hi=int(j)
 while lo>0 and E[lo]-E[lo-1]<=tol+1e-10:lo-=1
 while hi+1<len(E) and E[hi+1]-E[hi]<=tol+1e-10:hi+=1
 return np.arange(lo,hi+1,dtype=int)
def stats(vals,prefix):
 a=np.array(vals,float)
 return {prefix+'mean':float(a.mean()),prefix+'std':float(a.std()),prefix+'min':float(a.min()),prefix+'max':float(a.max())} if len(a) else {prefix+k:float('nan') for k in ['mean','std','min','max']}

def final_aims_table(txt):
 # FHI-aims prints the final eigenvalue table at the first SCF k point.
 p=txt.rfind('Writing Kohn-Sham eigenvalues.')
 if p<0:return None
 s=txt[p:];km=re.search(r'K-point:\s+(\d+)\s+at\s+([-+.\dEe]+)\s+([-+.\dEe]+)\s+([-+.\dEe]+)',s)
 head=s.find('State    Occupation')
 if not km or head<0:return None
 out={};started=False
 for line in s[head:].splitlines()[1:]:
  v=line.split()
  if len(v)==4 and v[0].isdigit():out[int(v[0])]=(float(v[1]),float(v[3]));started=True
  elif started:break
 return np.array([float(km[k]) for k in [2,3,4]]),out

def read_band_endpoints(path):
 with path.open('rb') as f:
  first=f.readline();f.seek(0,2);size=f.tell();f.seek(max(0,size-30000));tail=f.read().splitlines();last=tail[-1]
 return [np.fromstring(x.decode(),sep=' ') for x in [first,last]]

def import_one(repo,r,key):
 rel=r['path']+'/Mulliken.out';p=repo/rel
 if p.exists() and p.stat().st_size:
  raw=p.read_bytes();origin='working-tree file'
 else:
  raw=subprocess.check_output(['git','show','HEAD:'+rel],cwd=repo);origin='exact git HEAD blob (local missing/empty)'
 if not raw:raise ValueError('Empty source')
 atom_matches=list(ATOM_RE.finditer(raw));nat=int(r['natoms']);n=int(r['occupied_bands'])
 if len(atom_matches)!=nat:raise ValueError(f'{nat=} vs {len(atom_matches)=}')
 atom_ids=np.array([int(m[1]) for m in atom_matches]);assert np.array_equal(atom_ids,np.arange(1,nat+1))
 allk=list(K_RE.finditer(raw));first_end=atom_matches[1].start() if nat>1 else len(raw)
 firstk=[m for m in allk if m.start()<first_end];nk=len(firstk)
 nstate=int(r['n_states']);E=np.full((nk,nstate),np.nan);O=E.copy();K=np.zeros((nk,3));kw=np.zeros(nk)
 for pos,m in enumerate(firstk):
  ik=int(m[1])-1;K[ik]=np.fromstring(m[2].decode(),sep=' ');kw[ik]=float(m[3]);end=firstk[pos+1].start() if pos+1<nk else first_end
  for q in ROW_RE.finditer(raw,m.end(),end):j=int(q[1])-1;E[ik,j]=float(q[2]);O[ik,j]=float(q[3])
 if np.isnan(E).any() or np.isnan(O).any():raise ValueError('Incomplete first-atom SCF table')
 base=np.arange(n-3,n+3) # zero-based: 1-based n-2,...,n+3
 needed=set(base)
 for ik in range(nk):
  for j in base:needed.update(cluster(E[ik],j,.001).tolist())
 lo,hi=min(needed),max(needed);states=np.arange(lo,hi+1);ns=len(states)
 maxl=max(int(m) for m in re.findall(rb'l=(\d+)',raw));P=np.zeros((nk,ns,nat,maxl+2));seen=np.zeros((nk,ns,nat),bool)
 atom_starts=[m.start() for m in atom_matches];k_starts=[m.start() for m in allk]
 indices=b'|'.join(str(j+1).encode() for j in states)
 selected=re.compile(rb'(?m)^[ \t]+('+indices+rb')[ \t]+([^\r\n]+)$')
 er=orr=0.
 for m in selected.finditer(raw):
  ia=bisect.bisect_right(atom_starts,m.start())-1;km=allk[bisect.bisect_right(k_starts,m.start())-1];ik=int(km[1])-1;j=int(m[1])-1;v=np.fromstring(m[2].decode(),sep=' ')
  er=max(er,abs(v[0]-E[ik,j]));orr=max(orr,abs(v[1]-O[ik,j]));weights=v[2:];P[ik,j-lo,ia,:len(weights)]=weights;seen[ik,j-lo,ia]=True
 if not seen.all():raise ValueError('Incomplete selected populations')
 # Source/run identity and independent printed eigenvalue checks.
 aims=(repo/r['path']/'aims.out').read_text(errors='replace');mu=UUID_RE.search(raw)[1].decode().upper();au=re.findall(r'^\s*aims_uuid\s*:\s*([A-Fa-f0-9-]+)',aims,re.M)[-1].upper()
 table=final_aims_table(aims);aerr=aocc=float('nan')
 if table:
  kp,t=table;ik=int(np.argmin(np.linalg.norm(K-kp,axis=1)))
  if np.linalg.norm(K[ik]-kp)>1e-7:raise ValueError('Printed aims k point absent in Mulliken')
  common=[j for j in t if 1<=j<=nstate];aerr=max(abs(E[ik,j-1]-t[j][1]) for j in common);aocc=max(abs(O[ik,j-1]-t[j][0]) for j in common)
 ef=float(r['fermi_eV']);berr=0.;bcount=0
 for ib in range(int(r['band_files'])):
  for line in read_band_endpoints(repo/r['path']/f'band1{ib+1:03d}.out'):
   ds=np.linalg.norm(K-line[1:4],axis=1);ik=int(np.argmin(ds))
   if ds[ik]<1e-7:
    be=line[5::2];berr=max(berr,float(np.max(abs(E[ik,states]-ef-be[states]))));bcount+=1
 sums=P[:,:,:,0].sum(axis=2);normerr=float(np.max(abs(sums-1)));lsumerr=float(np.max(abs(P[:,:,:,1:].sum(axis=3)-P[:,:,:,0])))
 header_kerr=max(float(np.max(abs(np.fromstring(m[2].decode(),sep=' ')-K[int(m[1])-1]))) for m in allk)
 info={'key':key,'source':rel,'source_sha256':hashlib.sha256(raw).hexdigest(),'source_bytes':len(raw),'source_origin':origin,'mulliken_uuid':mu,'aims_runtime_uuid':au,'uuid_matches':mu==au,'n_kpoints':nk,'n_all_states':nstate,'base_states_1based':(base+1).tolist(),'cached_states_1based':(states+1).tolist(),'n_atoms':nat,'component_names':['total']+[f'l{l}' for l in range(maxl+1)],'SCF_energy_replication_max_error_eV':er,'occupation_replication_max_error':orr,'final_aims_table_energy_max_error_eV':aerr,'final_aims_table_occupation_max_error':aocc,'dense_band_endpoint_energy_max_error_eV':berr,'dense_band_endpoints_checked':bcount,'kpoint_coordinate_replication_max_error':header_kerr,'kweight_sum':float(kw.sum()),'state_total_sum_max_abs_error':normerr,'state_total_sum_rounding_bound':nat*.5e-5+1e-8,'atom_lsum_total_max_error':lsumerr,'atom_lsum_rounding_bound':(maxl+2)*.5e-5+1e-8,'min_atomic_total':float(P[:,:,:,0].min()),'min_l_population':float(P[:,:,:,1:].min())}
 info['source_validated']=bool(mu==au and er<1e-10 and orr<1e-10 and aerr<=1.1e-5 and aocc<=5.1e-6 and berr<=2e-5 and normerr<=info['state_total_sum_rounding_bound'] and lsumerr<=info['atom_lsum_rounding_bound'])
 arrays={key+'_energies_eV':E,key+'_occupations':O,key+'_kpoints':K,key+'_kweights':kw,key+'_states_1based':states+1,key+'_populations':P,key+'_atom_ids_1based':atom_ids}
 print(json.dumps({'imported':rel,'valid':info['source_validated'],'cache_states':[int(lo)+1,int(hi)+1],'sumerr':normerr,'aims_error':aerr,'endpoint_error':berr}),flush=True)
 return info,arrays

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--repo',type=Path);ap.add_argument('--workers',type=int,default=3);ap.add_argument('--principal-only',action='store_true');args=ap.parse_args();out=BASE/'data'
 rows=readcsv(out/'canonical_band_runs.csv');by_path={r['path']:r for r in rows};archive=out/'mulliken_frontier.npz';manifest_file=out/'mulliken_manifest.json'
 if args.repo:
  tree=set(subprocess.check_output(['git','ls-tree','-rz','--name-only','HEAD'],cwd=args.repo).decode().split('\0'));available=[r for r in rows if r['path']+'/Mulliken.out' in tree];avail=[]
  for r in rows:avail.append({**{k:r[k] for k in ['path','system','orientation','mode','magnitude_pct']},'mulliken_available':r in available})
  writecsv(out/'mulliken_availability.csv',avail)
  primary=lambda r:(0 if r['system']=='ribbons' and ((r['orientation']=='armchair' and r['mode']=='strain' and float(r['magnitude_pct']) in [0,10,14]) or (r['orientation']=='zigzag' and r['mode']=='compression' and float(r['magnitude_pct']) in [0,7,14])) else 1,r['path'])
  available=sorted(available,key=primary)
  if args.principal_only:available=[r for r in available if primary(r)[0]==0]
  manifest=[];packed={}
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
   futures={pool.submit(import_one,args.repo,r,f'm{i:03d}'):r for i,r in enumerate(available)}
   for f in as_completed(futures):
    info,arrays=f.result();manifest.append(info);packed.update(arrays)
  manifest=sorted(manifest,key=lambda x:x['key']);np.savez_compressed(archive,**packed);manifest_file.write_text(json.dumps(manifest,indent=2))
 else:manifest=json.loads(manifest_file.read_text())
 z=np.load(archive,allow_pickle=False);geom=readcsv(out/'bond_atoms.csv');bond=readcsv(out/'bond_edges.csv');graphs=json.loads((out/'bond_reference_graphs.json').read_text());gm=json.loads((out/'bond_geometry_manifest.json').read_text());gz=np.load(out/'bond_geometry.npz',allow_pickle=False);species_by_path={x['source'].removesuffix('/geometry.in'):list(gz[x['key']+'_species']) for x in gm}
 atomgeom=defaultdict(dict)
 for a in geom:atomgeom[a['path']][int(a['atom_index_1based'])-1]=a
 lens=defaultdict(lambda:defaultdict(list))
 for e in bond:
  for idcol in ['atom_i_1based','atom_j_1based']:lens[e['path']][int(e[idcol])-1].append(float(e['length_A']))
 allstates=[];roles=[];roleatoms=[];groupgeo=[];runrows=[]
 for m in manifest:
  path=m['source'].removesuffix('/Mulliken.out');r=by_path[path];k=m['key'];E=z[k+'_energies_eV'];O=z[k+'_occupations'];K=z[k+'_kpoints'];kw=z[k+'_kweights'];P=z[k+'_populations'];states=z[k+'_states_1based']-1;col={int(j):i for i,j in enumerate(states)};n=int(r['occupied_bands']);ef=float(r['fermi_eV']);species=species_by_path[path];carbon=np.array([s=='C' for s in species]);hydrogen=np.array([s=='H' for s in species]);ag=atomgeom[path];edge=np.array([i in ag and ag[i]['environment']=='edge' for i in range(len(species))]);interior=carbon&~edge
  reference_provisional=r['system']=='ribbons' and r['orientation']=='zigzag' and r['mode']=='strain';point_provisional=reference_provisional and float(r['magnitude_pct']) in [0,1,3,4]
  info={name:r[name] for name in ['path','system','orientation','mode','magnitude_pct','actual_strain_pct','signed_path_gap_eV']};info.update(source_validated=m['source_validated'],precursor_force_provisional=point_provisional,reference_geometry_provisional=reference_provisional)
  graph=graphs['__'.join([r['system'],r['orientation'],r['mode']])];rc=defaultdict(Counter)
  for ring in graph['reference_rings']:
   for atom,*shift in ring:rc[atom][len(ring)]+=1
  labels=[]
  for i,s in enumerate(species):
   labels.append('H' if s=='H' else 'C_degree'+ag[i]['reference_carbon_degree']+f'_r4x{rc[i][4]}_r6x{rc[i][6]}_r8x{rc[i][8]}')
  classes=sorted(set(labels));masks={lab:np.array([x==lab for x in labels]) for lab in classes}
  for lab,mask in masks.items():
   ids=np.flatnonzero(mask);rr=dict(info);rr.update(siteclass=lab,n_atoms=len(ids),fraction_of_all_atoms=len(ids)/len(species),fraction_of_C_atoms=len(ids)/carbon.sum() if lab!='H' else 0.)
   if lab!='H':rr.update(stats([float(ag[i]['ecn_fixed_reference']) for i in ids],'unweighted_ecn_'));rr.update(stats([float(ag[i]['weighted_cc_mean_A']) for i in ids],'unweighted_Hoppe_cc_A_'));rr.update(stats([np.mean(lens[path][i]) for i in ids],'unweighted_mean_cc_A_'))
   groupgeo.append(rr)
  def describe(ik,j,idxs=None,tol=None):
   idxs=np.array([j]) if idxs is None else np.array(idxs);pp=P[ik,[col[int(x)] for x in idxs]].mean(axis=0);t=pp[:,0];l=pp[:,1:];rr=dict(info)
   rr.update(k_index_1based=int(ik)+1,kx=float(K[ik,0]),ky=float(K[ik,1]),kz=float(K[ik,2]),k_weight=float(kw[ik]),spin_channel=1,state_1based=int(j)+1,state_offset_from_n=int(j)+1-n,energy_eV=float(E[ik,j]),energy_relative_Ef_eV=float(E[ik,j]-ef),occupation=float(O[ik,j]),character_energy_mean_eV=float(E[ik,idxs].mean()),character_occupation_mean=float(O[ik,idxs].mean()),character_cluster_states_1based=';'.join(str(x+1) for x in idxs),character_cluster_size=len(idxs),character_cluster_span_eV=float(np.ptp(E[ik,idxs])),character_cluster_tolerance_eV=tol if tol is not None else 0.,state_sum_total=float(t.sum()),C_edge_total=float(t[edge].sum()),C_interior_total=float(t[interior].sum()),H_total=float(t[hydrogen].sum()),C_edge_fraction_of_C_atoms=float(edge.sum()/carbon.sum()),minimum_atomic_total=float(t.min()),negative_atomic_total_count=int(np.sum(t<0)),negative_atomic_total_mass=float(-t[t<0].sum()),minimum_l_weight=float(l.min()),negative_l_count=int(np.sum(l<0)),negative_l_mass=float(-l[l<0].sum()),l_sum_minus_total=float(l.sum()-t.sum()))
   for il in range(l.shape[1]):
    rr[f'all_l{il}']=float(l[:,il].sum());rr[f'C_l{il}']=float(l[carbon,il].sum());rr[f'H_l{il}']=float(l[hydrogen,il].sum())
   for label,mask in masks.items():rr['siteclass_'+label]=float(t[mask].sum())
   for tolerance,label in [(.0001,'0p1meV'),(.001,'1meV')]:
    ix=cluster(E[ik],j,tolerance);rr[f'degenerate_{label}_size']=len(ix);rr[f'degenerate_{label}_states']=';'.join(str(x+1) for x in ix);rr[f'degenerate_{label}_complete_in_cache']=all(int(x) in col for x in ix)
   return rr,pp
  for ik in range(len(K)):
   for j in range(n-3,n+3):rr,_=describe(ik,j);allstates.append(rr)
  iv=int(np.argmax(E[:,n-1]));ic=int(np.argmin(E[:,n]));gamma=int(np.argmin(np.linalg.norm(K,axis=1)));wanted=[('Gamma_n',gamma,n-1),('Gamma_np1',gamma,n),('SCF_n_max',iv,n-1),('SCF_np1_min',ic,n)]
  if r['system']!='sheet':
   target=np.zeros(3);target[int(r['axial_lattice_index'])-1]=.5;iz=int(np.argmin(np.linalg.norm(K-target,axis=1)));assert np.linalg.norm(K[iz]-target)<1e-7;wanted.extend([('Z_n',iz,n-1),('Z_np1',iz,n)])
  for label,ik,j in wanted:
   for tol,tname in [(0.,'single'),(.0001,'cluster0p1meV'),(.001,'cluster1meV')]:
    idxs=np.array([j]) if tol==0 else cluster(E[ik],j,tol)
    if not all(int(x) in col for x in idxs):raise ValueError('Required cluster truncated')
    rr,pp=describe(ik,j,idxs,tol);rr.update(role=label,character_variant=tname);roles.append(rr)
    if tname=='cluster1meV':
     for ia in range(len(species)):
      aa={**info,'role':label,'k_index_1based':ik+1,'state_1based':j+1,'character_cluster_states_1based':rr['character_cluster_states_1based'],'atom_index_1based':ia+1,'species':species[ia],'reference_siteclass':labels[ia],'Mulliken_total':float(pp[ia,0])}
      for il in range(pp.shape[1]-1):aa[f'Mulliken_l{il}']=float(pp[ia,il+1])
      if ia in ag:aa.update(geometry_ecn=float(ag[ia]['ecn_fixed_reference']),geometry_Hoppe_cc_mean_A=float(ag[ia]['weighted_cc_mean_A']),geometry_arithmetic_cc_mean_A=float(np.mean(lens[path][ia])))
      roleatoms.append(aa)
  runrow={**info,**{k:v for k,v in m.items() if not isinstance(v,(list,dict))}};runrow.update(scf_indexed_separation_eV=float(E[ic,n]-E[iv,n-1]),scf_n_max_k=' '.join(map(str,K[iv])),scf_np1_min_k=' '.join(map(str,K[ic])),scf_indexed_n_max_eV=float(E[iv,n-1]),scf_indexed_np1_min_eV=float(E[ic,n]));runrows.append(runrow)
 writecsv(out/'mulliken_states.csv',allstates);writecsv(out/'mulliken_extrema.csv',roles);writecsv(out/'mulliken_extrema_atoms.csv',roleatoms);writecsv(out/'mulliken_group_geometry.csv',groupgeo);writecsv(out/'mulliken_runs.csv',runrows)
 validation={'available_runs':len(manifest),'all_source_validated':all(m['source_validated'] for m in manifest),'all_atom_sums_within_print_rounding':all(m['state_total_sum_max_abs_error']<=m['state_total_sum_rounding_bound'] for m in manifest),'any_negative_atomic_totals':any(m['min_atomic_total']<0 for m in manifest),'any_negative_l_components':any(m['min_l_population']<0 for m in manifest),'max_state_sum_error':max(m['state_total_sum_max_abs_error'] for m in manifest),'max_aims_eigenvalue_error_eV':max(m['final_aims_table_energy_max_error_eV'] for m in manifest),'max_band_endpoint_eigenvalue_error_eV':max(m['dense_band_endpoint_energy_max_error_eV'] for m in manifest),'definitions':{'population':'Signed normalized eigenstate Mulliken contribution, not occupation-weighted charge or probability.','cache':'All SCF energies/occupations, six base states n-2..n+3 atom/l populations expanded to contain their complete1meV clusters at eachk.','state_selection':'Fixed electron-count n=N_e/2 and n+1, never occupation threshold.','cluster':'Contiguous sorted-energy states linked by adjacent differences <=tolerance; unweighted average of complete state populations. Tolerances0.1 and1meV. Near-degenerate averages are character summaries, not exact degeneracy assertions.','orbital_scope':'Angular momentum l only; l0=s and l1=totalp. No px/py/pz, pi/sigma, bonds or transport inferred.','geometry':'Unweighted distribution of ECN and C-C lengths within fixed zero-state disjoint ring-incidence/degree classes; signed group populations reported separately.','k_scope':'Original SCF grids (24 full-zone points in1D), not dense150/200-point band paths.','provenance':'aims runtime UUID and final printed eigenvalue table plus matching dense-band endpoints checked; only first SCFk eigenvalues are printed independently in aims.out.','negative_weights':'Retained without clipping, absolute-value conversion, normalization changes, or IPR.'}}
 validation.update(base_state_k_records=len(allstates),selected_role_records=len(roles),
  cached_state_count_min=min(len(m['cached_states_1based']) for m in manifest),cached_state_count_max=max(len(m['cached_states_1based']) for m in manifest),
  max_complete_1meV_cluster_size=max(r['degenerate_1meV_size'] for r in allstates),
  all_base_1meV_clusters_complete=all(r['degenerate_1meV_complete_in_cache'] for r in allstates),
  runs_with_negative_atomic_totals=sum(m['min_atomic_total']<0 for m in manifest),
  base_state_k_records_with_negative_atomic_totals=sum(r['negative_atomic_total_count']>0 for r in allstates),
  base_state_k_records_with_negative_l_components=sum(r['negative_l_count']>0 for r in allstates),
  max_group_partition_sum_error=max(abs(sum(v for k,v in r.items() if k.startswith('siteclass_'))-r['state_sum_total']) for r in allstates),
  kweight_sum_min=min(m['kweight_sum'] for m in manifest),kweight_sum_max=max(m['kweight_sum'] for m in manifest))
 (out/'mulliken_validation.json').write_text(json.dumps(validation,indent=2));print(json.dumps(validation,indent=2))
if __name__=='__main__':main()
