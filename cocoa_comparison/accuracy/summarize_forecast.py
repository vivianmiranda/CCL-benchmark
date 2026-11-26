"""Validate and summarize the direct 540-bandpower forecast comparison."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.linalg import cholesky, solve_triangular

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    a=p.parse_args(); root=a.directory
    inputs={}
    def load(name):
        path=root/name
        inputs[name]=hashlib.sha256(path.read_bytes()).hexdigest()
        with np.load(path,allow_pickle=False) as z: return dict(z)
    original=load('original_1.npz')
    covariance=original['covariance']
    np.testing.assert_allclose(covariance,covariance.T,rtol=1e-12,atol=0)
    chol=cholesky(covariance,lower=True)
    def score(x,y):
        residual=solve_triangular(chol,np.asarray(x)-np.asarray(y),lower=True)
        if residual.shape!=(540,) or not np.isfinite(residual).all():
            raise ValueError('Invalid 540-bandpower residual')
        return float(residual@residual)
    high=load('cocoa_high/point0.npz')['bandpowers']
    rows=[]; accuracy=[]; native_rows=[]; prior_vectors={}
    for threads in (1,4,8):
        orig=load(f'original_{threads}.npz'); om=json.loads(str(orig['meta']))
        ccl=load(f'ccl_good_{threads}.npz'); cm=json.loads(str(ccl['meta']))
        cp=cm['provenance']
        assert cp['openmp_max_threads']==threads
        assert om['provenance']['openmp_max_threads']==threads
        assert cp['threads']['OPENBLAS_NUM_THREADS']=='1'
        assert om['provenance']['threads']['OPENBLAS_NUM_THREADS']=='1'
        assert len(om['times_s'])==5 and len(cm['evaluations'])==5 and cm['timing_requested']
        assert om['warmups']==2 and cm['warmups']==2
        native=[]; with_camb=[]
        for i in range(5):
            co=load(f'cocoa_good_{threads}/point{i}.npz'); meta=json.loads(str(co['meta']))
            assert meta['timing_requested'] and int(meta['threads'])==threads
            assert meta['original_point']==om['points'][i]
            native.append(meta['prediction_including_cfastpt_s'])
            with_camb.append(meta['with_camb_s'])
            current=dict(original=orig['predictions'][i],ccl=ccl[f'point{i}'],cocoa=co['bandpowers'])
            for name,vector in current.items():
                if threads==1: prior_vectors[name,i]=vector
                else: np.testing.assert_allclose(vector,prior_vectors[name,i],rtol=1e-9,atol=1e-18)
            cross=score(current['ccl'],current['cocoa'])
            assert cross<.2, (threads,i,cross)
            accuracy.append(dict(threads=threads,point=i,ccl_vs_cocoa_frozen=cross,
                original_vs_good_ccl=score(current['original'],current['ccl'])))
        rows.append(dict(threads=threads,original_mean_s=float(np.mean(om['times_s'])),
            original_samples_s=om['times_s'],good_ccl_mean_s=cm['mean_s'],
            good_ccl_samples_s=[r['model_total_s'] for r in cm['evaluations']]))
        native_rows.append(dict(threads=threads,cocoa_mean_s=float(np.mean(native)),
            samples_s=native,with_camb_mean_s=float(np.mean(with_camb)),with_camb_samples_s=with_camb))
    fid=dict(original_vs_high_cocoa=score(prior_vectors['original',0],high),
             good_ccl_vs_high_cocoa=score(prior_vectors['ccl',0],high),
             original_vs_good_ccl=score(prior_vectors['original',0],prior_vectors['ccl',0]),
             cocoa_frozen_vs_high=score(prior_vectors['cocoa',0],high))
    assert fid['good_ccl_vs_high_cocoa']<.2 and fid['cocoa_frozen_vs_high']<.2
    report=dict(fiducial_delta_chi2=fid,timing=rows,cocoa_timing=native_rows,
        accuracy_all_timed_vectors=accuracy,inputs_sha256=inputs,
        accurate_ell_grid=original['ell'][(original['ell']>=2)&np.any(original['weights']!=0,axis=0)].tolist(),
        scope='540 Firecrown tester bandpowers and its covariance; full model difference between two CCL configurations',
        interpretation='The tester factory is not treated as CCL-recommended defaults. The 0.2 numerical agreement target applies to the matched benchmark CCL-CoCoA calculation.',
        timing_boundary='Firecrown tester includes EH/halofit and likelihood; benchmark CCL TATT includes FASTPT but excludes external CAMB and likelihood')
    (root/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    lines=['| calculation | Δχ² vs strict CoCoA | 1 thread (s) | 4 threads (s) | 8 threads (s) |',
           '|---|---:|---:|---:|---:|']
    for name,key,chi in [('Firecrown tester (as configured)','original_mean_s',fid['original_vs_high_cocoa']),
                         ('Benchmark TATT preset (CCL + FAST-PT)','good_ccl_mean_s',fid['good_ccl_vs_high_cocoa'])]:
        lines.append(f'| {name} | {chi:.6g} | '+' | '.join(f'{r[key]:.5f}' for r in rows)+' |')
    (root/'summary.md').write_text('\n'.join(lines)+'\n\nDirect Firecrown tester versus benchmark TATT: Δχ² = '+f"{fid['original_vs_good_ccl']:.6f}.\n\n"+report['interpretation']+'\n')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(11,4),layout='constrained')
    for label,key,color in [('Firecrown tester','original_mean_s','#d88422'),('Benchmark TATT + FAST-PT','good_ccl_mean_s','#2566a1')]:
        axes[0].plot([r['threads'] for r in rows],[r[key] for r in rows],'o-',label=label,color=color)
    axes[0].set(yscale='log',xticks=[1,4,8],xlabel='OpenMP threads',ylabel='Seconds per model (mean of five)',title='Same 540 bandpowers, same M2 Pro')
    axes[0].legend(); axes[0].grid(alpha=.2)
    values=[fid['original_vs_high_cocoa'],fid['good_ccl_vs_high_cocoa']]
    axes[1].bar(['Firecrown tester','Benchmark CCL TATT'],values,color=['#d88422','#2566a1'])
    axes[1].axhline(.2,color='black',linestyle='--',label='Benchmark target 0.2')
    for i,value in enumerate(values): axes[1].text(i,value*1.3,f'{value:.4g}',ha='center')
    axes[1].set(yscale='log',ylim=(.01,2000),ylabel=r'$\Delta\chi^2$ against strict CoCoA',title='Firecrown tester covariance')
    axes[1].legend(); axes[1].grid(axis='y',alpha=.2)
    fig.suptitle('Two CCL configurations; the tester is not presented as CCL-recommended defaults',fontsize=10)
    fig.savefig(root/'comparison.png',dpi=180)
    print((root/'summary.md').read_text())

if __name__=='__main__': main()
