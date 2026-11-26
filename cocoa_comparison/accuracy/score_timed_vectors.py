"""Check the actual five timed models against CoCoA using the fixed mask."""
import argparse
import json
from pathlib import Path
import numpy as np
from score import load, quadratic

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('directory',type=Path)
a=p.parse_args(); reports=[]
for n in (1,4,8):
    path=a.directory/f'ccl_both_{n}.json'
    if not path.exists(): continue
    ccl=json.loads(path.read_text())
    cocoa=json.loads((a.directory/f'cocoa_cfastpt_real_{n}.json').read_text())
    with np.load(ccl['vectors']) as cc, np.load(cocoa['vectors']) as co:
        for i, item in enumerate(ccl['inputs']):
            ref=load(item['path']); mask=ref['mask'].astype(bool); precision=ref['icov']
            if precision.shape[0]==len(mask): precision=precision[np.ix_(mask,mask)]
            delta=(cc[f'round0_point{i}_dv']-co[f'round0_point{i}_dv'])[mask]
            value=quadratic(delta,precision)
            reports.append(dict(threads=n,point=ref['meta']['model'],delta_chi2=value,passes=value<.2))
            if value>=.2: raise ValueError('Timed vector failed accuracy requirement')
(a.directory/'accuracy_timed_vectors.json').write_text(json.dumps(reports,indent=2)+'\n')
print(json.dumps(reports))
