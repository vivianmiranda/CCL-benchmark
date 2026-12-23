"""Summarize the fresh October-regression predictions; no cosmology calls."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory', type=Path)
    a = p.parse_args()
    sources = {}

    def read(relative):
        path = a.directory / relative
        sources[relative] = hashlib.sha256(path.read_bytes()).hexdigest()
        return json.loads(path.read_text())

    rows, convergence = [], []
    for survey in ('lsst', 'roman'):
        for ia in ('nla', 'tatt'):
            for w, tag in ((-1., '1'), (-.9, '09')):
                if survey == 'lsst':
                    relative = f'lsst/ccl_{ia}_wm{tag}.json'
                    r = read(relative)
                    assert all(r['meta']['projections'][k]['real_space_l_limber'] == 199
                               for k in ('native', 'matched'))
                    scores = {k: r[k+'_vs_cocoa']['real_space']['delta_chi2']
                              for k in ('native', 'matched', 'limber')}
                    probes = r['matched_vs_cocoa']['real_space']
                    sub = probes['per_probe_zero_other_residuals']
                    per_probe = dict(shear=probes['combined_shear_zero_other_residuals'],
                                     gammat=sub['gs'], wtheta=sub['gg'])
                    meta = r['meta']['input_meta']
                    count = r['retained_points']
                    assert count == 959
                    if 'cocoa_frozen_vs_high' in r:
                        convergence.append(dict(survey=survey, ia=ia, w=w,
                            cocoa_frozen_vs_high=r['cocoa_frozen_vs_high']['hybrid']['delta_chi2'],
                            ccl_matched_vs_high=r['matched_vs_high_cocoa']['delta_chi2']))
                else:
                    relative = f'roman/roman_score_{ia}_m{tag}.json'
                    r = read(relative)
                    assert r['ccl_metadata']['diagnostics']['l_limber'] == 199
                    scores = {k: r['comparisons'][k]['3x2pt']
                              for k in ('native', 'matched', 'limber')}
                    per_probe = {k: r['comparisons']['matched'][k]
                                 for k in ('shear', 'gammat', 'wtheta')}
                    meta = r['co_metadata']
                    count = r['retained_points']
                    assert count == 1950
                    assert r['october_failed_pair']['retained_bins'] == 13
                    if 'cocoa_refinement' in r['comparisons']:
                        controls = dict(survey=survey, ia=ia, w=w,
                            cocoa_frozen_vs_high=r['comparisons']['cocoa_refinement']['3x2pt'],
                            ccl_matched_vs_high=r['comparisons']['matched_vs_high_cocoa']['3x2pt'])
                        if 'ccl_refinement' in r['comparisons']:
                            controls.update(ccl_matched_vs_refined=r['comparisons']['ccl_refinement']['3x2pt'],
                                refined_ccl_vs_frozen_cocoa=r['comparisons']['refined_ccl_vs_cocoa']['3x2pt'])
                        convergence.append(controls)
                assert meta['ia'] == ia and meta['pars']['w'] == w and meta['pars']['wa'] == 0.
                assert all(np.isfinite(list(scores.values())))
                rows.append(dict(survey=survey, ia=ia, w=w, retained=count, **scores,
                    matched_passes=scores['matched'] < .2, matched_per_probe=per_probe,
                    source=relative, commits=meta['commits']))

    quadrature = []
    auto_ladders = {}
    covariance_ladders = {}
    for case in ('original', 'narrow'):
        cc = read(f'limber/{case}_ccl.json')
        co = read(f'limber/{case}_cocoa.json')
        methods = cc['spectra']
        assert cc['independent_reference']['accepted']
        assert (methods['archive_qag']['rule'], methods['archive_qag']['epsrel']) == (4, 1e-4)
        assert (methods['readme_limber_qag']['rule'], methods['readme_limber_qag']['epsrel']) == (6, 1e-5)
        for key in ('archive_qag', 'readme_limber_qag'):
            assert methods[key]['replay']['status'] == 0
            assert methods[key]['native_matches_replay']
        quadrature.append(dict(case=case, ell=cc['ell'],
            qag41_signed_percent=100*methods['archive_qag']['primary_relative_error'],
            qag61_signed_percent=100*methods['readme_limber_qag']['primary_relative_error'],
            spline_signed_percent=100*methods['native_spline']['primary_relative_error']))
        auto_ladders[case] = co['ordinary_gg_auto_ladder']
        covariance_ladders[case] = co['covariance_ladder']

    report = dict(projections=rows, convergence=convergence, quadrature=quadrature,
        input_report_sha256=sources, threshold=.2,
        cocoa_ordinary_gg_auto_ladders=auto_ladders,
        cocoa_covariance_density_gg_ladders=covariance_ladders,
        scope='Fresh fixed-point accuracy runs, not performance measurements. All-Limber rows retain different finite-ell RSD approximations.',
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (a.directory/'summary.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    lines = ['| Survey | IA | w | Native FKEM | Matched reference | Both codes Limber |',
             '|---|---|---:|---:|---:|---:|']
    for row in rows:
        label = 'LSST Y1' if row['survey']=='lsst' else 'Roman-Real'
        lines.append(f"| {label} | {row['ia'].upper()} | {row['w']:g} | " +
                     ' | '.join(f"{row[key]:.6g}" for key in ('native','matched','limber'))+' |')
    lines += ['', 'All entries are full retained-vector Δχ² on the fixed mask against the corresponding frozen CoCoA prediction.',
              'Limber rows are diagnostic model comparisons, including different finite-ℓ RSD kernels.',
              '', '| Quadrature input | QAG 41-point / 1e−4 | QAG 61-point / 1e−5 | Spline at tested sampling |',
              '|---|---:|---:|---:|']
    for row in quadrature:
        lines.append('| '+row['case']+' | '+' | '.join(f"{row[key]:+.6g}%" for key in
            ('qag41_signed_percent','qag61_signed_percent','spline_signed_percent'))+' |')
    (a.directory/'summary.md').write_text('\n'.join(lines)+'\n')

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True, layout='constrained')
    for ax, survey, label in zip(axes, ('lsst','roman'), ('LSST Y1: 959 entries','Roman-Real: 1950 entries')):
        group = [r for r in rows if r['survey']==survey]
        x = np.arange(len(group))
        for shift, key, color, name in ((-.18,'native','#bd7425','Native FKEM reference'),
                                        (.18,'matched','#2673a3','Consistent lens-bin mean reference')):
            ax.bar(x+shift, [r[key] for r in group], width=.34, color=color, label=name)
        ax.axhline(.2, color='black', ls='--', label='Benchmark target 0.2')
        ax.set(yscale='log', ylim=(.002, .3), title=label, ylabel=r'$\Delta\chi^2$ against frozen CoCoA',
               xticks=x, xticklabels=[f"{r['ia'].upper()}\nw = {r['w']:g}" for r in group])
        ax.grid(axis='y', alpha=.2)
        ax.legend(fontsize=8)
    fig.savefig(a.directory/'projection_comparison.png', dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), layout='constrained')
    x = np.arange(2)
    for shift, key, name, color in ((-.18,'qag41_signed_percent','41-point QAG, 1e−4','#bd7425'),
                                    (.18,'qag61_signed_percent','61-point QAG, 1e−5','#2673a3')):
        axes[0].bar(x+shift, [abs(r[key]) for r in quadrature], width=.34, label=name,color=color)
    axes[0].set(yscale='log', xticks=x, xticklabels=['Original input','Narrow stress input'],
        title='CCL density cross-spectrum',ylabel='Absolute error against CQUAD (%)')
    axes[0].legend(fontsize=8); axes[0].grid(axis='y',alpha=.2)
    for case, label in (('original','Original input'),('narrow','Narrow stress input')):
        ladder=auto_ladders[case][:-1]
        axes[1].plot([r['nodes_per_panel_from_source'] for r in ladder],
            [100*r['maximum_absolute_relative_change'] for r in ladder],'o-',label=label)
    axes[1].set(xscale='log',yscale='log',xlabel='Gauss–Legendre nodes per panel',
        ylabel='Largest auto-spectrum change (%)',title='CoCoA gg autos with RSD')
    axes[1].legend(fontsize=8);axes[1].grid(alpha=.2)
    fig.suptitle('Independent quadrature controls; CoCoA auto reference: 16,384 nodes',fontsize=10)
    fig.savefig(a.directory/'quadrature_comparison.png',dpi=180)
    plt.close(fig)
    print((a.directory/'summary.md').read_text())


if __name__ == '__main__':
    main()
