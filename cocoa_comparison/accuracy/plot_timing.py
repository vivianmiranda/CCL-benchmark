"""Plot the five-evaluation quiet-machine means, ranges and speedups."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('directory',type=Path)
a=p.parse_args()
d=json.loads((a.directory/'summary.json').read_text())
if not d['completed_matrix']: raise ValueError('Complete the timing matrix before plotting')
fig,axes=plt.subplots(2,2,figsize=(11,7),sharex=True)
labels={'ccl':'CCL + Python FAST-PT','cocoa_cfastpt':'CoCoA + CFASTPT','cocoa_fastpt':'CoCoA + Python FAST-PT'}
for col,space in enumerate(('fourier','real')):
    for engine,label in labels.items():
        rows=sorted([x for x in d['rows'] if x['engine']==engine and x['space']==space],key=lambda x:x['threads'])
        x=np.array([r['threads'] for r in rows]); y=np.array([r['mean_s'] for r in rows])
        errors=np.array([y-np.array([r['min_s'] for r in rows]),np.array([r['max_s'] for r in rows])-y])
        axes[0,col].errorbar(x,y,yerr=errors,marker='o',capsize=3,label=label)
        axes[1,col].plot(x,y[0]/y,'o-',label=label)
    axes[0,col].set_yscale('log')
    axes[0,col].set_title('Fourier point spectra' if space=='fourier' else 'Real-space data vector')
    axes[0,col].set_ylabel('Mean seconds / model (log scale)')
    axes[1,col].plot([1,4,8],[1,4,8],'k--',alpha=.4,label='Ideal scaling')
    axes[1,col].set_ylabel('Speedup relative to one thread')
    axes[1,col].set_xlabel('OpenMP threads; BLAS fixed at 1')
    for ax in axes[:,col]: ax.set_xticks([1,4,8]); ax.grid(alpha=.2)
axes[0,0].legend(fontsize=8)
axes[1,0].legend(fontsize=8)
fig.suptitle('LSST Y1 TATT: five measured cosmologies after two warm-ups\nFAST-PT/CFASTPT included; CAMB excluded; error bars span the five models',fontsize=12)
fig.tight_layout(rect=(0,0.025,1,.92))
fig.text(.5,.01,'CCL Fourier time is the intermediate stage of the same evaluation used for its real-space total.',ha='center',fontsize=9)
fig.savefig(a.directory/'timing.png',dpi=160)
