"""Accuracy-configured CCL TATT on the original forecast's 540 bandpowers."""
import argparse
import hashlib
import json
from pathlib import Path
import time
import numpy as np
from ccl_model import HERE, evaluate, provenance

def converted(path,forecast):
    with np.load(path,allow_pickle=False) as z: native=dict(z)
    meta=json.loads(str(native['meta']));p=meta['point'];h=p['H0']/100
    point={**p,**meta['effective_nuisance']}
    zp=native['raw_z_2D'].ravel();k=10**native['raw_log10k_2D'].ravel()*h
    zg=native['raw_z_G'].ravel();g=native['raw_G'].ravel()
    growth=(g/(1+zg)/g[0])[::-1];ag=1/(1+zg[::-1])
    pairs=[]
    for pair,kind in zip(forecast['pairs'],forecast['kinds']):
        if kind=='galaxy_shearDensity_cl_e':
            lens=next(x for x in pair if x.startswith('lens'))
            source=next(x for x in pair if x.startswith('src'))
            item=(int(lens[4:]),int(source[3:]))
            if item not in pairs: pairs.append(item)
    pars=dict(omegam=p['omegam'],omegab=p['omegab'],H0=p['H0'],As=p['As_1e9']*1e-9,
              ns=p['ns'],mnu=0.,w=p['w'],wa=p['w0pwa']-p['w'],omnuh2=0.)
    data=dict(meta=dict(point=point,pars=pars,likelihood=meta['likelihood']),
        a_pk=1/(1+zp[::-1]),k_pk=k,a_bg=1/(1+native['raw_z_1D'].ravel()[::-1]),
        chi_bg=native['raw_chi'].ravel()[::-1]/h,h_over_h0=native['h_over_h0'][::-1],
        a_growth=ag,growth=growth,growth_rate=np.gradient(np.log(growth),np.log(ag),edge_order=2),
        nz_z=native['nz_z'],nz_source=native['nz_source'],nz_lens=native['nz_lens'],
        lens_zmean=native['lens_zmean'],gs_pairs=np.array(pairs))
    for name in ('linear','nonlin'):
        key='raw_lnP_linear' if name=='linear' else 'raw_lnP_nonlinear'
        data['pk_'+name]=np.exp(native[key].reshape(len(zp),len(k),order='F')[::-1])/h**3
    return data

def contract(result,forecast,gs_pairs,use):
    ss=[(i,j) for i in range(5) for j in range(i,5)]
    bands=[]
    for weights,pair,kind in zip(forecast['weights'][:,use],forecast['pairs'],forecast['kinds']):
        if kind=='galaxy_density_cl': cl=result['gg'][int(pair[0][4:])]
        elif kind=='galaxy_shear_cl_ee': cl=result['ee'][ss.index(tuple(sorted(int(x[3:]) for x in pair)))]
        else:
            lens=next(x for x in pair if x.startswith('lens'));source=next(x for x in pair if x.startswith('src'))
            cl=result['gs'][gs_pairs.index((int(lens[4:]),int(source[3:])))]
        bands.append(weights@cl)
    return np.array(bands)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('forecast',type=Path);p.add_argument('cocoa_directory',type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--timing',action='store_true')
    a=p.parse_args();prov=provenance()
    with np.load(a.forecast,allow_pickle=False) as z: f=dict(z)
    settings={**json.loads((HERE/'profiles.json').read_text())['baseline'],**json.loads((HERE/'matched.json').read_text())}
    files=[a.cocoa_directory/f'point{i}.npz' for i in range(5 if a.timing else 1)]
    inputs=[converted(path,f) for path in files]
    use=(f['ell']>=2)&np.any(f['weights']!=0,axis=0);ell=f['ell'][use]
    sequence=inputs[:2]+inputs if a.timing else inputs
    records=[];vectors={}
    for index,data in enumerate(sequence):
        t=time.perf_counter();result=evaluate(data,settings,'fourier',ell=ell)
        bands=contract(result,f,list(map(tuple,data['gs_pairs'])),use)
        total=time.perf_counter()-t
        i=index-2 if a.timing else index
        if i<0: continue
        vectors[f'point{i}']=bands
        records.append(dict(point=i,model_total_s=total,includes_fastpt=True,**{k:v for k,v in result['timing'].items() if k!='model_total_s'}))
        print('Finished point',i,flush=True)
    report=dict(provenance=prov,settings=result['settings'],evaluations=records,
                timing_requested=a.timing,mean_s=float(np.mean([r['model_total_s'] for r in records])),
                camb_included=False,window_contraction_included=True,
                warmups=2 if a.timing else 0,
                inputs=[dict(path=str(path.resolve()),sha256=hashlib.sha256(path.read_bytes()).hexdigest()) for path in [a.forecast,*files]])
    a.output.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(a.output,**vectors,meta=json.dumps(report))
    a.output.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__': main()
