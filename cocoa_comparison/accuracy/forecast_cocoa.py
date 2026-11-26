"""Accurate CoCoA prediction on the original forecast's 540 bandpowers.

Use only the adjacent compiled CoCoA. Match its n(z), cosmology, lens bias,
magnification and leading IA term. Add the LSST golden-test A2/bTA terms
required by the full TATT comparison. All settings and raw tables are saved.
"""
import argparse
import ctypes
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import types
import numpy as np
from export_cocoa import COCOA, native_batch, revision

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('forecast',type=Path)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--timing',action='store_true')
    p.add_argument('--accuracy',choices=['frozen','high'],default='high')
    a=p.parse_args(); output=a.output.resolve(); output.mkdir(parents=True,exist_ok=True)
    forecast_path=a.forecast.resolve()
    with np.load(a.forecast,allow_pickle=False) as z: data=dict(z)
    fm=json.loads(str(data['meta']))
    if Path(os.environ.get('ROOTDIR','')).resolve()!=COCOA.resolve(): p.error('Activate adjacent CoCoA')
    os.chdir(COCOA); sys.path.insert(0,str(COCOA/'projects/lsst_y1/tests'))
    import cocoa_test_utils as u
    import cosmolike_lsst_y1_interface as ci
    u.verify_frozen()
    info=u.load_frozen_info('example2',tatt=True,high_accuracy=a.accuracy=='high')
    name='lsst_y1.combo_3x2pt'; settings=info['likelihood'][name]
    settings.update(adopt_limber_gg=0,adopt_limber_gs=0,nonlimber_tolerance_gg=0.,
                    nonlimber_tolerance_gs=0.,photoz_interpolation_type=1,photoz_zmid_convention=1)
    info['params']['mnu']=0.
    for i in range(1,6): info['params'][f'LSST_BMAG_{i}']=-2.
    info['timing']=True
    captured={}; native_set=ci.set_cosmology
    def capture(**kwargs):
        captured.update({k:np.array(v,copy=True) for k,v in kwargs.items()})
        return native_set(**kwargs)
    ci.set_cosmology=capture
    model=u.make_model(info); lik=model.likelihood[name]
    model.add_requirements({'Hubble':{'z':lik.z_interp_1D},'sigma8':None})
    lik.external_nz_modeling=True
    lik.lens_nz=np.column_stack((data['lens_z'],data['lens_nz'].T))
    lik.source_nz=np.column_stack((data['src_z'],data['src_nz'].T))
    lib=ctypes.CDLL(ci.__file__)
    lib.zmean.argtypes=[ctypes.c_int];lib.zmean.restype=ctypes.c_double
    use=(data['ell']>=2)&np.any(data['weights']!=0,axis=0)
    ell=data['ell'][use].astype(float); windows=data['weights'][:,use]
    precision=np.linalg.inv(data['covariance'])
    latest={}
    def prediction(self,**params):
        latest['effective_nuisance']={k:float(v) for k,v in params.items() if k.startswith('LSST_')}
        self.set_cosmo_related(); self.set_lens_related(**params); self.set_source_related(**params)
        ee,bb=ci.C_ss_tomo_limber(l=ell); gg=ci.C_gg_tomo(l=ell)
        gs=native_batch(lib,'C_gs_tomo_ells',ell,25)
        bands=[]
        for w,pair,kind in zip(windows,data['pairs'],data['kinds']):
            left,right=pair
            if kind=='galaxy_density_cl': cl=gg[:,int(left[4:]),int(right[4:])]
            elif kind=='galaxy_shear_cl_ee': cl=ee[:,int(left[3:]),int(right[3:])]
            elif kind=='galaxy_shearDensity_cl_e':
                lens=left if left.startswith('lens') else right
                source=right if right.startswith('src') else left
                cl=gs[5*int(lens[4:])+int(source[3:])]
            else: raise ValueError(kind)
            bands.append(w@cl)
        latest.update(bandpowers=np.array(bands),ee=ee,bb=bb,gs=gs,gg=gg)
        delta=latest['bandpowers']-data['original_mean']
        return -.5*float(delta@precision@delta)
    # The CCL IA normalization at the original amplitude=1, expressed in
    # CoCoA's A1 convention. This constant is exported with the forecast.
    ratio=fm['ccl_ia_normalization']/0.01389
    original_points=fm['points'] if a.timing else fm['points'][:1]
    points=[]
    for original in original_points:
        point=u.load_frozen_point('example2')
        point={k:v for k,v in point.items() if k in model.parameterization.sampled_params()}
        for key,value in u.TATT_POINT.items():
            if key in point: point[key]=value
        for k in point:
            if '_DZ_' in k or k.startswith('LSST_M') or '_PM' in k: point[k]=0.
        point.update(omegam=original['Omega_c']+original['Omega_b'],omegab=original['Omega_b'],
            H0=100*original['h'],ns=original['n_s'],w=original['w0'],w0pwa=original['w0']+original['wa'],
            LSST_A1_1=ratio*original['ia_bias'],LSST_A1_2=original['alphaz'])
        for i in range(5): point[f'LSST_B1_{i+1}']=original[f'lens{i}_bias']
        # Match sigma8 exactly by a single linear-amplitude rescaling of As.
        lik.logp=types.MethodType(lambda self,**params:0.,lik)
        model.logposterior(point,cached=False)
        point['As_1e9'] *= (original['sigma8']/model.provider.get_param('sigma8'))**2
        points.append(point)
    lik.logp=types.MethodType(prediction,lik)
    sequence=points[:2]+points if a.timing else points
    records=[]
    for index,point in enumerate(sequence):
        before=lik.timer.time_sum; start=time.perf_counter()
        post=model.logposterior(point,cached=False)
        total=time.perf_counter()-start; projection=lik.timer.time_sum-before
        if not np.isfinite(post.loglikes).all(): raise ValueError('Invalid CoCoA prediction')
        point_index=index-2 if a.timing else index
        if point_index<0: continue
        original=original_points[point_index]
        actual_sigma8=float(model.provider.get_param('sigma8'))
        if abs(actual_sigma8/original['sigma8']-1)>1e-5: raise ValueError('sigma8 normalization mismatch')
        delta=latest['bandpowers']-data['predictions'][point_index]
        meta=dict(accuracy=a.accuracy,point=point,original_point=original,likelihood=settings,
            effective_nuisance=latest['effective_nuisance'],
            forecast_input=str(forecast_path),forecast_sha256=hashlib.sha256(forecast_path.read_bytes()).hexdigest(),
            measured_sigma8=actual_sigma8,delta_chi2=float(delta@precision@delta),
            threads=os.environ.get('OMP_NUM_THREADS'),timing_requested=a.timing,
            prediction_including_cfastpt_s=projection,with_camb_s=total,
            native_pair_workload='15 shear pairs, 25 ggl pairs, 5 gg autos; selects original 27 spectra',
            core_commit=revision(COCOA/'external_modules/code/cosmolike_core'),
            interface_sha256=hashlib.sha256(Path(ci.__file__).read_bytes()).hexdigest())
        nz_z=np.linspace(0.,float(settings['nonlimber_zmax']),12001)
        native_nz={}
        for kind in ('source','lens'):
            f=getattr(lib,'nz_'+kind+'_photoz');f.argtypes=[ctypes.c_double,ctypes.c_int];f.restype=ctypes.c_double
            native_nz['nz_'+kind]=np.array([[f(z,i) for z in nz_z] for i in range(5)])
        np.savez_compressed(output/f'point{point_index}.npz',ell=ell,
            **{k:v for k,v in latest.items() if k!='effective_nuisance'},nz_z=nz_z,**native_nz,
            h_over_h0=np.asarray(model.provider.get_Hubble(captured['z_1D']))/point['H0'],
            **{'raw_'+k:v for k,v in captured.items()},lens_zmean=np.array([lib.zmean(i) for i in range(5)]),meta=json.dumps(meta))
        records.append(meta)
        print(json.dumps(dict(point=point_index,delta_chi2=meta['delta_chi2'],sigma8=actual_sigma8)),flush=True)
    report=dict(evaluations=records,accuracy=a.accuracy,mean_prediction_s=float(np.mean([r['prediction_including_cfastpt_s'] for r in records])),
                mean_with_camb_s=float(np.mean([r['with_camb_s'] for r in records])),timing_requested=a.timing)
    (output/'report.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__': main()
