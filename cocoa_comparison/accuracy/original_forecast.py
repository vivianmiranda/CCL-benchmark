"""Run the posted Firecrown 1.16.2 forecast without changing its factory.

Export its actual SACC ordering, windows, covariance and five theory vectors.
Time five distinct cosmologies after two warmups. The timer includes CCL's
EH/halofit cosmology preparation and likelihood evaluation, but not imports,
file reads or copying the already computed theory vector into a SACC object.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import numpy as np
import sacc
from firecrown.likelihood import NamedParameters
from firecrown.updatable import ParamsMap
from ccl_model import provenance, ccl

HERE=Path(__file__).resolve().parent
FORECAST=HERE.parents[2]/'firecrown_3x2pt_forecast'

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args(); a.output.parent.mkdir(parents=True,exist_ok=True)
    sys.path.insert(0,str(FORECAST))
    from forecast_3x2pt import build_likelihood
    from generate_data import FIDUCIAL
    source=FORECAST/'forecast_3x2pt_srd_y1.sacc'
    observed=sacc.Sacc.load_fits(str(source))
    likelihood,tools=build_likelihood(NamedParameters({'sacc_file':str(source)}))
    points=[dict(FIDUCIAL),dict(FIDUCIAL,Omega_c=FIDUCIAL['Omega_c']-.005),
            dict(FIDUCIAL,Omega_c=FIDUCIAL['Omega_c']+.005),
            dict(FIDUCIAL,sigma8=FIDUCIAL['sigma8']-.005),
            dict(FIDUCIAL,sigma8=FIDUCIAL['sigma8']+.005)]
    times=[]; predictions=[]
    for i,point in enumerate(points[:2]+points):
        params=ParamsMap(point)
        start=time.perf_counter()
        tools.update(params); tools.prepare(); likelihood.update(params)
        likelihood.compute_loglike(tools)
        elapsed=time.perf_counter()-start
        prediction=np.asarray(likelihood.make_realization(observed,add_noise=False).mean).copy()
        likelihood.reset(); tools.reset()
        if i>=2: times.append(elapsed); predictions.append(prediction)
    covariance=np.asarray(observed.covariance.dense)
    ell=np.asarray(observed.data[0].tags['window'].values)
    weights=[]; pairs=[]; kinds=[]
    for row in observed.data:
        window=row.tags['window']
        if not np.array_equal(ell,window.values): raise ValueError('Different window ell grids')
        weights.append(window.weight[:,row.tags['window_ind']])
        pairs.append(row.tracers); kinds.append(row.data_type)
    tracers={}
    for prefix in ('lens','src'):
        z=observed.tracers[prefix+'0'].z
        nz=[]
        for i in range(5):
            t=observed.tracers[f'{prefix}{i}']
            if not np.array_equal(z,t.z): raise ValueError('Tracer grids differ')
            nz.append(t.nz)
        tracers[prefix+'_z']=z; tracers[prefix+'_nz']=np.array(nz)
    delta=predictions[0]-observed.mean
    replay_chi2=float(delta@np.linalg.solve(covariance,delta))
    meta=dict(provenance=provenance(),points=points,source=str(source),
              ccl_ia_normalization=5e-14*ccl.physical_constants.RHO_CRITICAL,
              source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
              factory_sha256=hashlib.sha256((FORECAST/'forecast_3x2pt.py').read_bytes()).hexdigest(),
              measured_evaluations=5,warmups=2,times_s=times,mean_s=float(np.mean(times)),
              original_fiducial_replay_delta_chi2=replay_chi2,
              timing_scope='EH/halofit cosmology preparation + original likelihood',
              includes_fastpt=False,threads=os.environ.get('OMP_NUM_THREADS'))
    np.savez_compressed(a.output,ell=ell,weights=np.array(weights),pairs=np.array(pairs),
        kinds=np.array(kinds),covariance=covariance,original_mean=observed.mean,
        predictions=np.array(predictions),**tracers,meta=json.dumps(meta))
    a.output.with_suffix('.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(dict(mean_s=meta['mean_s'],replay_delta_chi2=replay_chi2)))

if __name__=='__main__': main()
