from pathlib import Path
import numpy as np,re,json,collections,argparse
ap=argparse.ArgumentParser();ap.add_argument('repo',type=Path);ap.add_argument('--out',type=Path,default=Path('methods_log_audit.json'));args=ap.parse_args()
r=args.repo/'AIMS-run';series=['nanotubes/armchair/compression','nanotubes/armchair/strain','nanotubes/zigzag/compression','nanotubes/zigzag/strain','ribbons/armchair/compression','ribbons/armchair/strain','ribbons/zigzag/compression','ribbons/zigzag/strain','compress/Compress-x','compress/Compress-y','strain/Strain-x','strain/Strain-y']
def g(txt):
 rows=[]
 for l in txt.splitlines():
  t=l.split()
  if t and t[0] in ('lattice_vector','atom_frac','atom'):rows.append([float(x) for x in t[1:4]])
 return np.array(rows)
rows=[]
for s in series:
 for n in range(21):
  q=r/s/f'{n}.0%'; sheet=s.startswith(('compress/','strain/')); level='tight' if sheet else 'inter'
  p=q/f'input_files_HSE06_{level}/input_files'; text=(p/'aims.out').read_text(errors='replace')
  try: echo=text.split('Parsing geometry.in (first pass')[1].split('Completed first pass over input file geometry.in')[0];x=g(echo);y=g((p/'geometry.in').read_text());match=x.shape==y.shape and np.max(abs(x-y))<1e-8
  except:match=False
  stage='HSE06_light' if sheet else 'pbe_light'; pt=q/f'input_files_{stage}/input_files'; txt=(pt/'aims.out').read_text(errors='replace') if (pt/'aims.out').exists() else ''
  forces=re.findall(r'Maximum force component is\s+([\d.E+-]+)\s+eV/A',txt)
  spin=re.findall(r'Number of spin channels\s*:\s*(\d+)',text)
  smearing=re.findall(r'Adjusted the occupation broadening.*New value:\s*([\d.]+)',text)
  density=re.findall(r'chose sc_accuracy_rho =\s*([\d.E+-]+)',text)
  rows.append({'series':s,'nominal':n,'final_echo_matches_input':bool(match),'final_normal_termination':'Have a nice day.' in text,'final_spin_channels':spin[-1] if spin else None,'default_density_threshold':density[-1] if density else None,'adjusted_smearing_eV':smearing[-1] if smearing else None,'precursor_stage':stage,'precursor_normal_termination':'Have a nice day.' in txt,'precursor_geometry_converged':'Present geometry is converged.' in txt,'precursor_final_max_force_eV_A':float(forces[-1]) if forces else None})
args.out.write_text(json.dumps(rows,indent=2))
for s in series:
 a=[d for d in rows if d['series']==s]
 print(s,'matches',sum(d['final_echo_matches_input'] for d in a),'finalnice',sum(d['final_normal_termination'] for d in a),'precursornice',sum(d['precursor_normal_termination'] for d in a),'precursorconverged',sum(d['precursor_geometry_converged'] for d in a))
 for d in a:
  if not d['precursor_geometry_converged'] or not d['final_echo_matches_input'] or not d['final_normal_termination']:print(d)
print('spin',collections.Counter(d['final_spin_channels'] for d in rows))
print('smearing',collections.Counter(d['adjusted_smearing_eV'] for d in rows))
print('density',collections.Counter(d['default_density_threshold'] for d in rows))
