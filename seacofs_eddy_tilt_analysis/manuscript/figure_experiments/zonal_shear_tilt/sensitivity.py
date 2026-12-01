"""Compare surface and upper-layer contrasts using the identical saved cohort."""
from pathlib import Path
from datetime import datetime, timezone
import json

import experiment as exp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / 'layer_mean_sensitivity'


def panel(ax, summary, settings, title, xlabel):
    for cyc, colour in exp.COLOURS.items():
        q = summary[summary.Cyc.eq(cyc)]
        supported = q.interval_shown
        ax.plot(q.shear_median_ms, q.tilt_median_km.where(supported),
                'o-', color=colour, label=cyc, markersize=5, lw=1.2)
        s = q[supported]
        ax.vlines(s.shear_median_ms, s.ci_low_km, s.ci_high_km, color=colour, lw=1)
        for bound in ['ci_low_km', 'ci_high_km']:
            ax.plot(s.shear_median_ms, s[bound], '_', color=colour, markersize=5)
        sparse = q[q.eddy_days.gt(0) & ~supported]
        ax.scatter(sparse.shear_median_ms, sparse.tilt_median_km,
                   edgecolor=colour, facecolor='none', s=26, zorder=3)
    ax.axhline(0, color='k', lw=.8)
    ax.axvline(0, color='k', lw=.8)
    ax.set(title=title, xlabel=xlabel, xlim=(settings['shear_edges_ms'][0], settings['shear_edges_ms'][-1]),
           xticks=[-.04, 0, .04, .08, .12, .16])
    ax.text(.03, .025, f"Open symbols: <{settings['minimum_eddies_for_interval']} eddies",
            transform=ax.transAxes, va='bottom', fontsize=8)


def run():
    settings = json.loads((HERE / 'settings.json').read_text())
    source = (HERE / settings['members']).resolve()
    # Protect both the original outputs and every existing experiment artifact.
    protected = [p for p in HERE.iterdir() if p.is_file()] + [source]
    before = [exp.identity(p) for p in protected]
    base_manifest = json.loads((HERE / 'manifest.json').read_text())
    recorded_source = next(p for p in base_manifest['inputs'] if p['path'] == str(source))
    if exp.identity(source) != recorded_source:
        raise ValueError('Saved input changed since the main experiment')
    d = pd.read_parquet(source)
    d = d[d.window_days.eq(settings['primary_window_days'])].copy()
    exp.pv.check_keys(d)
    d[exp.TILT] = exp.signed_zonal_tilt(d.TiltDis, d.TiltDir)
    d['upper_minus_deep_east_ms'] = d.u_200 - d.u_200_500
    if not np.isfinite(d[['upper_minus_deep_east_ms', exp.SHEAR, exp.TILT]]).all().all():
        raise ValueError('Sensitivity would require a different finite-value sample')
    np.testing.assert_allclose(d.upper_minus_deep_east_ms,
                               (500 / 300) * (d.u_200 - d.u_500), atol=1e-14)
    previous = pd.read_csv(HERE / 'members.csv').set_index(exp.KEYS).sort_index()
    current = d.set_index(exp.KEYS).sort_index()
    pd.testing.assert_index_equal(current.index, previous.index)
    np.testing.assert_allclose(current[exp.TILT], previous[exp.TILT], atol=1e-12)
    # Same function, cohort ordering, fixed edges, seeds and track draws for both
    # contrasts. Only predictor values and hence bin membership change.
    original_members, original = exp.bin_statistics(d, settings)
    baseline = pd.read_csv(HERE / 'bin_summary.csv')
    pd.testing.assert_frame_equal(original, baseline, check_dtype=False, atol=1e-12, rtol=1e-12)
    alternative = d.copy()
    alternative[exp.SHEAR] = alternative.upper_minus_deep_east_ms
    alternative_members, alternative_stats = exp.bin_statistics(alternative, settings)
    paired = d[exp.KEYS + ['Cyc', 'TiltDis', 'TiltDir', exp.TILT, exp.SHEAR, 'upper_minus_deep_east_ms']].copy()
    paired['surface_contrast_bin'] = original_members.shear_bin
    paired['layer_contrast_bin'] = alternative_members.shear_bin
    summaries = pd.concat([original.assign(contrast='surface_minus_200_500'),
                           alternative_stats.assign(contrast='0_200_minus_200_500')], ignore_index=True)
    for _, group in summaries.groupby('contrast'):
        assert group.groupby('Cyc').eddy_days.sum().equals(d.groupby('Cyc').size())
    assert summaries.loc[summaries.interval_shown, 'bootstrap_valid_replicates'].eq(5000).all()
    OUT.mkdir(exist_ok=True)
    paired.to_csv(OUT / 'paired_members.csv', index=False)
    summaries.to_csv(OUT / 'bin_comparison.csv', index=False)
    support = []
    for cyc, group in d.groupby('Cyc'):
        support.append(dict(Cyc=cyc, eddy_days=len(group), eddies=group.Eddy.nunique(),
                            surface_contrast_median_ms=group[exp.SHEAR].median(),
                            layer_contrast_median_ms=group.upper_minus_deep_east_ms.median(),
                            surface_negative_days=int(group[exp.SHEAR].lt(0).sum()),
                            layer_negative_days=int(group.upper_minus_deep_east_ms.lt(0).sum()),
                            predictor_pearson_r=group[exp.SHEAR].corr(group.upper_minus_deep_east_ms)))
    pd.DataFrame(support).to_csv(OUT / 'sample_summary.csv', index=False)
    with plt.rc_context(exp.matplotlib.rcParamsDefault), plt.style.context(settings['plot']['style']):
        fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharex=True, sharey=True, layout='constrained')
        panel(axes[0], original, settings, 'a) Surface contrast (current figure)',
              'Surface − 200–500 m zonal flow (m s$^{-1}$)')
        panel(axes[1], alternative_stats, settings, 'b) Layer-mean contrast (sensitivity)',
              '0–200 m − 200–500 m zonal flow (m s$^{-1}$)')
        axes[0].set_ylabel('Zonal tilt (km)')
        axes[1].legend(loc='upper right')
        for name, dpi in [('comparison.png', settings['plot']['dpi']),
                          ('preview.png', settings['plot']['preview_dpi'])]:
            fig.savefig(OUT / name, dpi=dpi, bbox_inches='tight')
        plt.close(fig)
    lines = ['Zonal shear: layer-mean sensitivity', '',
             'Only the predictor changes: surface minus 200–500 m versus 0–200 m minus 200–500 m.',
             'The original experiment and manuscript figure were not overwritten.',
             'Same deep-planetary directional days, whole-column signed zonal tilt and 91-day seasonal climatology.',
             'Same fixed 0.02 m/s bins, >=20 eddies for intervals, day weighting, 5000 whole-track bootstrap draws and seeds.',
             'All original bootstrap estimates reproduced from the saved data; no missing-value exclusions or data rebuild.',
             'Identical draws across contrasts do not imply identical bin membership.', '',
             'Population summaries (predictor correlations are descriptive, not independent-day significance tests):']
    for row in support:
        lines.append(f"{row['Cyc']}: {row['eddy_days']} days / {row['eddies']} eddies; "
                     f"median surface/layer contrast {row['surface_contrast_median_ms']:.5f}/{row['layer_contrast_median_ms']:.5f} m/s; "
                     f"predictor r={row['predictor_pearson_r']:.3f}.")
    lines += ['', 'Supported positive-shear bin medians [95% whole-track CI], km:']
    for contrast, table in summaries.groupby('contrast', sort=False):
        lines.append(contrast)
        for row in table[table.shear_left_ms.ge(0) & table.interval_shown].itertuples():
            lines.append(f'  {row.Cyc} [{row.shear_left_ms:.2f}, {row.shear_right_ms:.2f}) m/s: '
                         f'{row.tilt_median_km:.3f} [{row.ci_low_km:.3f}, {row.ci_high_km:.3f}]; '
                         f'{row.eddy_days} days / {row.eddies} eddies')
    lines += ['', 'Interpretation:',
              'Both definitions retain positive median zonal tilt across all supported positive-contrast bins.',
              'AE layer-contrast medians are similar across 0–0.06 m/s, then lower in 0.06–0.08 m/s.',
              'CE layer-contrast medians rise from 0–0.02 to 0.04–0.06 m/s, then fall in 0.06–0.08 m/s.',
              'The sensitivity does not show a sustained monotonic increase, but the modest CE rise is more apparent than for the surface contrast.',
              'It supports a broadly similar qualitative picture; it does not establish absence of association or exclude shear effects.',
              'Neither predictor represents event-specific shear or matches every profile\'s variable tilt depth support.',
              'The smaller range of layer contrasts leaves no supported bins above 0.08 m/s; compare the observed ranges rather than extrapolating.']
    (OUT / 'report.txt').write_text('\n'.join(lines) + '\n')
    if before != [exp.identity(p) for p in protected]:
        raise RuntimeError('An existing experiment artifact or source input changed')
    manifest = dict(created_utc=datetime.now(timezone.utc).isoformat(), settings=settings,
                    inputs=before, existing_artifacts_unchanged=True,
                    code=[exp.identity(__file__), exp.identity(exp.__file__)],
                    outputs=[exp.identity(OUT / f) for f in
                             ['paired_members.csv', 'bin_comparison.csv', 'sample_summary.csv',
                              'comparison.png', 'preview.png', 'report.txt']])
    (OUT / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    run()
