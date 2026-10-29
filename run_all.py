#!/usr/bin/env python
"""Single entry point: trial-level power CSV -> results/ and figures/.

    python run_all.py                                   # every stage, using config.toml
    python run_all.py --stages stats figures report checks

Stages (in order): table, stats, figures, report, versions, checks.
The input CSV is only ever opened for reading; its SHA-256 is checked before and after the run.
"""
import argparse
import json
import os
import platform
import subprocess
import sys
import tomllib

from pipeline import figures, manuscript, power_table, report
from pipeline.constants import BANDS, EXPECTED_BAND_COUNTS, REPO_ROOT, band_mask

STAGES = ['table', 'stats', 'figures', 'report', 'versions', 'checks']


def load_config(path):
    with open(path, 'rb') as f:
        cfg = tomllib.load(f)
    for k in ('derived_dir', 'results_dir', 'figures_dir'):
        cfg[k] = os.path.join(REPO_ROOT, cfg[k]) if not os.path.isabs(cfg[k]) else cfg[k]
    cfg['power_csv'] = os.path.expanduser(cfg['power_csv'])
    return cfg


def input_checksum(cfg, ctx):
    if 'sha256' not in ctx:
        ctx['sha256'] = power_table.sha256(cfg['power_csv'])
        expected = cfg.get('expected', {}).get('sha256')
        if expected and expected != ctx['sha256']:
            sys.exit(f'Input CSV checksum {ctx["sha256"]} does not match the expected {expected}')
    return ctx['sha256']


def stage_table(cfg, ctx):
    primary, acct, per_session = power_table.build(cfg['power_csv'], cfg.get('recall_rate_source', 'Subject_Recall'))
    acct['input_file'] = os.path.basename(cfg['power_csv'])
    acct['input_sha256'] = input_checksum(cfg, ctx)
    power_table.write(primary, acct, per_session, cfg['derived_dir'])
    print('table:', {k: v for k, v in acct.items() if not isinstance(v, (list, dict))})


def stage_stats(cfg, ctx):
    cmd = [cfg.get('rscript', 'Rscript'), str(REPO_ROOT / 'R' / 'analyses.R'), cfg['derived_dir'], cfg['results_dir'],
           '--cores', str(cfg.get('r_cores', 1)), '--power-csv', cfg['power_csv'], '--stamp', input_checksum(cfg, ctx)]
    if cfg.get('skip_figure2_grid'):
        cmd.append('--skip-fig2')
    subprocess.run(cmd, check=True)


def stage_figures(cfg, ctx):
    with open(os.path.join(cfg['results_dir'], 'stats_r.json')) as f:
        st = json.load(f)
    meta = {}
    cells = os.path.join(cfg['results_dir'], 'figure2_cells.csv')
    if os.path.exists(cells):
        paths, info = figures.figure2(cells, cfg['figures_dir'])
        meta['Figure_2'] = {'files': paths, **info}
    meta['Figure_3'] = {'files': figures.figure3(st['A4'], cfg['figures_dir'])}
    meta['Figure_4'] = {'files': figures.figure4(st['A5'], cfg['figures_dir'])}
    for m in meta.values():
        m['files'] = [os.path.relpath(p, REPO_ROOT) for p in m['files']]
        ok, details = figures.check_image(os.path.join(REPO_ROOT, m['files'][1]))
        m['tiff_check'] = {'ok': ok, **details}
    with open(os.path.join(cfg['results_dir'], 'figures_meta.json'), 'w') as f:
        json.dump(meta, f, indent=2)
    print('figures:', json.dumps({k: v['tiff_check'] for k, v in meta.items()}))


def stage_report(cfg, ctx):
    with open(os.path.join(cfg['results_dir'], 'stats_r.json')) as f:
        st = json.load(f)
    with open(os.path.join(cfg['derived_dir'], 'event_accounting.json')) as f:
        acct = json.load(f)
    figs_path = os.path.join(cfg['results_dir'], 'figures_meta.json')
    figs = json.load(open(figs_path)) if os.path.exists(figs_path) else {}
    desc = report.descriptives(os.path.join(cfg['derived_dir'], 'trial_primary.csv'))
    res = report.write_results(os.path.join(cfg['results_dir'], 'results.json'), acct, desc, st, figs)
    report.figure_notes(res, os.path.join(cfg['results_dir'], 'figure_notes.md'))
    manuscript.write(res, os.path.join(cfg['results_dir'], 'MANUSCRIPT_UPDATE.md'))
    print('report: wrote results.json, figure_notes.md, MANUSCRIPT_UPDATE.md')


def stage_versions(cfg, ctx):
    path = os.path.join(cfg['results_dir'], 'versions.txt')
    freeze = subprocess.run([sys.executable, '-m', 'pip', 'freeze'], capture_output=True, text=True).stdout
    r_info = subprocess.run([cfg.get('rscript', 'Rscript'), '-e',
                             'suppressPackageStartupMessages({library(lme4); library(lmerTest)}); '
                             'cat("R", as.character(getRversion()), "| lme4", as.character(packageVersion("lme4")), '
                             '"| lmerTest", as.character(packageVersion("lmerTest")), "\\n\\n"); print(sessionInfo())'],
                            capture_output=True, text=True).stdout
    with open(path, 'w') as f:
        f.write(f'Python {platform.python_version()} ({platform.platform()})\n\n# pip freeze\n{freeze}\n# R\n{r_info}')
    print('versions: wrote', path)


def _walk_p(obj, path=''):
    """Yield (path, dict) for every dict in obj that holds a key 'p'."""
    if isinstance(obj, dict):
        if 'p' in obj:
            yield path, obj
        for k, v in obj.items():
            yield from _walk_p(v, f'{path}.{k}' if path else k)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _walk_p(v, f'{path}[{i}]')


def stage_checks(cfg, ctx):
    res = json.load(open(os.path.join(cfg['results_dir'], 'results.json')))
    acc = res['event_accounting']
    exp = cfg.get('expected', {})
    checks = {
        'input CSV unchanged (SHA-256 before == after)': acc['input_sha256'] == input_checksum(cfg, ctx),
        'participants == %d' % exp.get('participants', 98): acc['n_participants_retained'] == exp.get('participants', 98),
        '48 frequencies, band masks %s' % EXPECTED_BAND_COUNTS:
            len(acc['frequencies_hz']) == 48 and {b: int(band_mask(b).sum()) for b in BANDS} == EXPECTED_BAND_COUNTS,
        'event accounting adds up': acc['n_rows_in_file'] == acc['n_events_retained'] + acc['n_rows_all_power_nan_dropped'],
        'every p has p_fdr and fdr_family': all('p_fdr' in d and 'fdr_family' in d for _, d in _walk_p(res['stats'])),
        'figures: TIFF RGB >= 300 dpi at print width':
            len(res['figures']) >= 2 and all(m['tiff_check']['ok'] for m in res['figures'].values()),
    }
    for key in ('sessions', 'retained_events'):
        if key in exp:
            got = acc['n_sessions_in_file'] if key == 'sessions' else acc['n_events_retained']
            checks[f'{key} == {exp[key]}'] = got == exp[key]
    for k, v in checks.items():
        print(('PASS ' if v else 'FAIL ') + k)
    with open(os.path.join(cfg['results_dir'], 'acceptance_checks.json'), 'w') as f:
        json.dump(checks, f, indent=2)
    if not all(checks.values()):
        sys.exit('Acceptance checks failed: ' + ', '.join(k for k, v in checks.items() if not v))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--stages', nargs='+', choices=STAGES, default=STAGES)
    ap.add_argument('--config', default=str(REPO_ROOT / 'config.toml'))
    a = ap.parse_args()
    cfg = load_config(a.config)
    ctx = {}
    for s in a.stages:
        globals()[f'stage_{s}'](cfg, ctx)


if __name__ == '__main__':
    main()
