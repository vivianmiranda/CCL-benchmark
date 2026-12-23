"""Bounded quiet-window matrix; CCL Fourier stage and real total share a run.

Run in the active adjacent CoCoA environment. No job may exceed the supplied
window. Two warmups and five measured cosmologies per row; these short runs
are preliminary performance measurements, not precision timing estimates.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import numpy as np

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('output', type=Path)
p.add_argument('inputs', nargs='+', type=Path)
p.add_argument('--seconds', type=int, default=780)
p.add_argument('--resume', action='store_true', help='Skip completed five-evaluation rows')
a = p.parse_args()
s = Path(__file__).resolve().parent
out = a.output.resolve(); out.mkdir(parents=True, exist_ok=True)
inputs = [str(x.resolve()) for x in a.inputs]
if len(inputs) != 5: p.error('Exactly five saved cosmologies are required')
start = time.time(); deadline = start+a.seconds
state = dict(start_epoch=start, deadline_epoch=deadline, completed=[], interrupted=None,
             samples_per_row=5, warmups=2, preliminary=True,
             fourier_scope='CCL intermediate Fourier stage on the real transform grid')
with np.load(s.parents[1]/'archive/cocoa_comparison/accuracy/results/20261126/ccl_fid_matched_high_inputs.npz') as z:
    np.savetxt(out/'fourier_ell.txt', z['ell'], fmt='%.17g')
jobs = []
for threads in (1,4,8):
    for pt in ('cfastpt',):
        for space in ('real','fourier'):
            name=f'cocoa_{pt}_{space}_{threads}'
            cmd=[sys.executable,str(s/'time_cocoa.py'),*inputs,'--pt',pt,'--space',space,
                 '--rounds','1','--quiet-machine-confirmed','--output',str(out/(name+'.json'))]
            if space=='fourier': cmd += ['--ell-file',str(out/'fourier_ell.txt')]
            jobs.append((name, threads, cmd, False))
for threads in (8,4,1):
    name=f'ccl_both_{threads}'
    jobs.append((name,threads,[str(s.parents[1]/'.local/bin/python'),str(s/'ccl_model.py'),
        *inputs,'--profile','baseline','--settings',str(s/'matched.json'),'--space','both',
        '--timing-rounds','1','--quiet-machine-confirmed','--output',str(out/(name+'.json'))],True))
for threads in (1,4,8):
    for space in ('real','fourier'):
        name=f'cocoa_fastpt_{space}_{threads}'
        cmd=[sys.executable,str(s/'time_cocoa.py'),*inputs,'--pt','fastpt','--space',space,
             '--rounds','1','--quiet-machine-confirmed','--output',str(out/(name+'.json'))]
        if space=='fourier': cmd += ['--ell-file',str(out/'fourier_ell.txt')]
        jobs.append((name,threads,cmd,False))
for name,threads,cmd,is_ccl in jobs:
    report_path=out/(name+'.json')
    if a.resume and report_path.exists():
        existing=json.loads(report_path.read_text())
        if len(existing.get('evaluations',[]))==5:
            state['completed'].append(name)
            continue
    remaining=deadline-time.time()
    if remaining < 5: state['interrupted']=name; break
    env=dict(os.environ,OMP_NUM_THREADS=str(threads),OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    if is_ccl: env.pop('PYTHONPATH',None)
    print(f'Starting {name}; {remaining:.0f}s left',flush=True)
    try:
        with (out/(name+'.log')).open('w') as log:
            subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=remaining)
    except subprocess.TimeoutExpired:
        state['interrupted']=name; break
    except KeyboardInterrupt:
        state['interrupted']=name; break
    except subprocess.CalledProcessError:
        state['failed']=name; break
    state['completed'].append(name)
    (out/'window.json').write_text(json.dumps(state,indent=2)+'\n')
    print(f'Finished {name}',flush=True)
state['end_epoch']=time.time()
(out/'window.json').write_text(json.dumps(state,indent=2)+'\n')
print(json.dumps(state),flush=True)
