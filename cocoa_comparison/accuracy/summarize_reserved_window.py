"""Report only completed five-evaluation rows from the reserved window."""
import argparse
import json
from pathlib import Path
import numpy as np

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('directory',type=Path)
a=p.parse_args(); rows=[]; groups={}
for f in sorted(a.directory.glob('*.json')):
    if '.partial.' in f.name: continue
    if f.name in ('window.json','summary.json'): continue
    d=json.loads(f.read_text())
    if 'evaluations' not in d: continue
    if len(d['evaluations']) != 5: raise ValueError('Expected exactly five evaluations: '+str(f))
    threads=int(f.stem.rsplit('_',1)[1])
    if d.get('provenance',d)['openmp_max_threads'] != threads: raise ValueError('Wrong OpenMP count')
    if d['busy_machine_override']: raise ValueError('Busy-machine timing')
    with np.load(d['vectors']) as z: vectors=dict(z)
    engine='ccl' if f.stem.startswith('ccl_') else 'cocoa_'+d['pt']
    groups.setdefault((engine,d['space']),[]).append((threads,vectors))
    scopes=(('fourier','fourier_total_s'),('real','model_total_s')) if engine=='ccl' else ((d['space'],'model_total_s'),)
    for space,field in scopes:
        times=[v[field] for v in d['evaluations']]
        rows.append(dict(engine=engine,space=space,threads=threads,evaluations=5,
            mean_s=float(np.mean(times)),median_s=float(np.median(times)),
            min_s=float(np.min(times)),max_s=float(np.max(times)),
            source=f.name,scope='Fourier stage of combined evaluation' if engine=='ccl' and space=='fourier' else 'complete prediction'))
checks=[]
for (engine,space),cases in groups.items():
    cases.sort(key=lambda x:x[0]); base=cases[0][1]
    for threads,trial in cases:
        if base.keys()!=trial.keys(): raise ValueError('Different saved-vector layouts')
        maximum=max(float(np.linalg.norm(trial[k]-base[k])/max(np.linalg.norm(base[k]),np.finfo(float).tiny)) for k in base)
        if maximum>1e-8: raise ValueError('Prediction changes across thread counts')
        checks.append(dict(engine=engine,space=space,threads=threads,reference_threads=cases[0][0],relative_l2=maximum))
for row in rows:
    reference=next((x for x in rows if x['engine']==row['engine'] and x['space']==row['space'] and x['threads']==1),None)
    row['speedup']=reference['mean_s']/row['mean_s'] if reference else None
report=dict(rows=rows,thread_consistency=checks,completed_matrix=len(rows)==18)
(a.directory/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
lines=['| engine | space | OpenMP threads | mean seconds/model (5 evaluations) | min–max |', '|---|---|---:|---:|---:|']
for r in sorted(rows,key=lambda x:(x['engine'],x['space'],x['threads'])):
    lines.append('| {engine} | {space} | {threads} | {mean_s:.5f} | {min_s:.5f}–{max_s:.5f} |'.format(**r))
(a.directory/'summary.md').write_text('\n'.join(lines)+'\n')
print('\n'.join(lines))
