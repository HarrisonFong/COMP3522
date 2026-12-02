"""Offline temperature revision efficiency; reads frozen parent CSVs only."""
from __future__ import annotations

import csv
import hashlib
import json
import math
from datetime import date, timedelta
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent
OUT = HERE / 'results'
PRODUCTS = ('hko', 'nearest', 'bilinear')
VARIABLES = ('tmax', 'tmin')
MODES = ('integer_c', 'native')
START = date(2025, 1, 1)
DAYS = tuple(START + timedelta(days=i) for i in range(365))
EPS = 1e-10
DRAWS = 2000
SEED = 3522
THRESHOLDS = (0.0, 0.5, 1.0, 2.0)
SOURCES = ('cases.csv', 'revision_pairs.csv', 'revision_summary.csv', 'scores.csv')
METRICS = (
    'mean_updates', 'final_mae_c', 'initial_mae_c', 'net_gain_c',
    'mean_gain_per_opportunity_c', 'gain_per_changed_update_c',
    'improved_pct_changed', 'worsened_pct_changed', 'tied_pct_changed',
    'mean_total_absolute_revision_c', 'gain_per_absolute_revision',
    'final_rmse_c', 'final_bias_c', 'mean_adjacent_changes_ge1c',
    'net_gain_ge1c_c', 'net_gain_sub1c_c',
)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def write_csv(name, rows):
    with (OUT / name).open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def rounded(values):
    x = np.asarray(values, dtype=float)
    return np.sign(x) * np.floor(np.abs(x) + 0.5)


def replay(path, threshold):
    """Read candidates chronologically; compare against LAST DISPLAY, not last candidate."""
    path = np.asarray(path, dtype=float)
    display = path.copy()
    for j in range(1, path.shape[1]):
        change = np.abs(path[:, j] - display[:, j - 1])
        emit = np.zeros(len(path), dtype=bool) if threshold is None else (
            (change > EPS) & (change >= threshold - EPS))
        display[:, j] = np.where(emit, path[:, j], display[:, j - 1])
    return display


def daily_metrics(path, observed):
    error = path - np.asarray(observed)[:, None]
    ae = np.abs(error)
    delta = np.diff(path, axis=1)
    changed = np.abs(delta) > EPS
    gain = ae[:, :-1] - ae[:, 1:]
    net = gain.sum(axis=1)
    if not np.allclose(net, ae[:, 0] - ae[:, -1], atol=1e-12, rtol=0):
        raise AssertionError('Non-telescoping gain')
    return dict(
        updates=changed.sum(axis=1).astype(float), final_ae=ae[:, -1],
        initial_ae=ae[:, 0], net_gain=net,
        improved=((gain > EPS) & changed).sum(axis=1).astype(float),
        worsened=((gain < -EPS) & changed).sum(axis=1).astype(float),
        tied=((np.abs(gain) <= EPS) & changed).sum(axis=1).astype(float),
        total_abs_change=np.abs(delta).sum(axis=1), final_se=error[:, -1] ** 2,
        final_error=error[:, -1], changes_ge1c=(np.abs(delta) >= 1 - EPS).sum(axis=1).astype(float),
        gain_ge1c=(gain * (np.abs(delta) >= 1 - EPS)).sum(axis=1),
        gain_sub1c=(gain * ((np.abs(delta) < 1 - EPS) & changed)).sum(axis=1),
    )


def bootstrap_weights(block):
    rng = np.random.default_rng(SEED)
    starts = rng.integers(0, 365, size=(DRAWS, math.ceil(365 / block)))
    draw = ((starts[:, :, None] + np.arange(block)) % 365).reshape(DRAWS, -1)[:, :365]
    weights = np.zeros((DRAWS, 365))
    for i, indices in enumerate(draw):
        weights[i] = np.bincount(indices, minlength=365) / 365
    return weights


def ratio(a, b):
    a, b = np.broadcast_arrays(a, b)
    return np.divide(a, b, out=np.full(a.shape, np.nan), where=b > 0)


def estimates(daily, weights):
    names = list(daily)
    m = weights @ np.column_stack([daily[k] for k in names])
    q = {k: m[..., j] for j, k in enumerate(names)}
    return dict(
        mean_updates=q['updates'], final_mae_c=q['final_ae'], initial_mae_c=q['initial_ae'],
        net_gain_c=q['net_gain'], mean_gain_per_opportunity_c=q['net_gain'] / 6,
        gain_per_changed_update_c=ratio(q['net_gain'], q['updates']),
        improved_pct_changed=100 * ratio(q['improved'], q['updates']),
        worsened_pct_changed=100 * ratio(q['worsened'], q['updates']),
        tied_pct_changed=100 * ratio(q['tied'], q['updates']),
        mean_total_absolute_revision_c=q['total_abs_change'],
        gain_per_absolute_revision=ratio(q['net_gain'], q['total_abs_change']),
        final_rmse_c=np.sqrt(q['final_se']), final_bias_c=q['final_error'],
        mean_adjacent_changes_ge1c=q['changes_ge1c'],
        net_gain_ge1c_c=q['gain_ge1c'], net_gain_sub1c_c=q['gain_sub1c'],
    )


def interval(values):
    x = np.asarray(values)
    x = x[np.isfinite(x)]
    return (None, None, 0) if not len(x) else (*map(float, np.quantile(x, [.025, .975])), len(x))


def summarize(daily, weights):
    point = estimates(daily, np.full(365, 1 / 365))
    draws = {block: estimates(daily, w) for block, w in weights.items()}
    row = dict(n_dates=365, n_opportunities=2190, n_updates=int(daily['updates'].sum()))
    for metric in METRICS:
        value = float(point[metric])
        row[metric] = value if np.isfinite(value) else None
        for block in weights:
            low, high, valid = interval(draws[block][metric])
            row[f'{metric}_ci{block}_low'] = low
            row[f'{metric}_ci{block}_high'] = high
            row[f'{metric}_ci{block}_valid_draws'] = valid
    return row, point, draws


def load_paths():
    cases = read_csv(SOURCE / 'cases.csv')
    keys = {}
    for r in cases:
        key = (r['variable'], r['valid_date'], int(r['lead_days']))
        if key in keys:
            raise AssertionError('Duplicate source case')
        if float(r['window_hours']) != 24 or r['operational_availability_verified'] != 'False':
            raise AssertionError('Source measurement contract changed')
        target = date.fromisoformat(r['valid_date'])
        from datetime import datetime, timezone
        left = datetime.fromisoformat(r['valid_start_utc'])
        right = datetime.fromisoformat(r['valid_end_exclusive_utc'])
        if (left.astimezone(timezone(timedelta(hours=8))).date() != target
                or left.hour != 16 or (right - left).total_seconds() != 86400):
            raise AssertionError('Wrong source day window')
        keys[key] = r
    if len(keys) != 5110:
        raise AssertionError('Expected complete 365 x 7 x 2 source cases')
    paths, truths = {}, {}
    for var in VARIABLES:
        truth = []
        for day in DAYS:
            rows = [keys[var, day.isoformat(), lead] for lead in range(7, 0, -1)]
            if len({r['observed'] for r in rows}) != 1:
                raise AssertionError('Truth differs across leads')
            truth.append(float(rows[0]['observed']))
        truths[var] = np.array(truth)
        for product in PRODUCTS:
            paths[var, product] = np.array([
                [float(keys[var, day.isoformat(), lead][product]) for lead in range(7, 0, -1)]
                for day in DAYS])
            if not np.isfinite(paths[var, product]).all():
                raise AssertionError('Non-finite source forecast')
    pairs = read_csv(SOURCE / 'revision_pairs.csv')
    pair_keys = set()
    for r in pairs:
        key = r['variable'], r['valid_date'], int(r['new_lead'])
        if key in pair_keys:
            raise AssertionError('Duplicate source pair')
        pair_keys.add(key)
        var, target, lead = key
        for p in PRODUCTS:
            old = float(keys[var, target, lead + 1][p])
            new = float(keys[var, target, lead][p])
            obs = float(keys[var, target, lead]['observed'])
            expected = (old, new, new - old, abs(old - obs) - abs(new - obs))
            for col, value in zip(('old', 'new', 'delta', 'gain'), expected):
                if not math.isclose(float(r[f'{p}_{col}']), value, abs_tol=1e-10):
                    raise AssertionError('Source pair differs from path')
    if len(pair_keys) != 4380:
        raise AssertionError('Incomplete source pairs')
    return paths, truths


def differences(a, b, draws_a, draws_b, identity, metrics, weights):
    rows = []
    for metric in metrics:
        row = identity | dict(metric=metric, estimate=float(a[metric] - b[metric]))
        for block in weights:
            low, high, valid = interval(draws_a[block][metric] - draws_b[block][metric])
            row.update({f'ci{block}_low': low, f'ci{block}_high': high, f'ci{block}_valid_draws': valid})
        rows.append(row)
    return rows


def make_plots(baselines, policies):
    import os
    import tempfile
    os.environ.setdefault('MPLCONFIGDIR', str(Path(tempfile.gettempdir()) / 'comp3522-mpl'))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    colors = dict(hko='#21689B', nearest='#C66B22', bilinear='#008987')
    labels = dict(hko='HKO', nearest='GFS nearest', bilinear='GFS bilinear')
    plt.rcParams.update({'font.size': 11, 'axes.spines.top': False, 'axes.spines.right': False,
                         'axes.labelcolor': '#193B50', 'text.color': '#193B50', 'svg.fonttype': 'none'})
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
    for ax, var in zip(axes, VARIABLES):
        for r in baselines:
            if r['mode'] != 'integer_c' or r['variable'] != var:
                continue
            p = r['product']; x, y = r['mean_updates'], r['final_mae_c']
            ax.errorbar(x, y, xerr=[[x-r['mean_updates_ci7_low']], [r['mean_updates_ci7_high']-x]],
                        yerr=[[y-r['final_mae_c_ci7_low']], [r['final_mae_c_ci7_high']-y]],
                        fmt='o', ms=7, capsize=3, color=colors[p])
            offset = (-8, 12) if p == 'hko' else ((18, 18) if p == 'nearest' else (18, -20))
            if var == 'tmin' and p == 'nearest':
                offset = (-105, 20)
            ax.annotate(labels[p], (x, y), xytext=offset, textcoords='offset points', fontsize=10,
                        color=colors[p], arrowprops=dict(arrowstyle='-', color=colors[p], lw=.6))
        ax.set(title=var.upper(), xlabel='Mean numerical revisions per target (D7 to D1)',
               ylabel='Final D1 MAE (°C)', xlim=(0, 3.8), ylim=(0, 3.3 if var=='tmax' else 1.25))
        ax.grid(alpha=.18)
        ax.text(.02, .97, 'Fewer revisions and lower error are preferred', transform=ax.transAxes, va='top', fontsize=9)
    fig.suptitle('Temperature: revision burden versus final accuracy\nAll forecast paths displayed at common integer precision', fontsize=15)
    fig.savefig(OUT / 'frequency_accuracy.png', dpi=180)
    fig.savefig(OUT / 'frequency_accuracy.svg')
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
    definitions = (('native', 'mean_updates', 'Native precision\nany change'),
                   ('integer_c', 'mean_updates', 'Integer display\nany change'),
                   ('native', 'mean_adjacent_changes_ge1c', 'Native adjacent\nchange ≥1°C'))
    for ax, var in zip(axes, VARIABLES):
        for i, p in enumerate(PRODUCTS):
            values = []
            for mode, metric, label in definitions:
                r = next(r for r in baselines if r['mode'] == mode and r['variable'] == var and r['product'] == p)
                values.append(r[metric])
            ax.bar(np.arange(3)+(i-1)*.24, values, width=.24, label=labels[p], color=colors[p])
        ax.set_xticks(range(3), [d[2] for d in definitions])
        ax.set(title=var.upper(), ylabel='Mean counted changes per target (maximum six)', ylim=(0, 6.8))
        ax.grid(axis='y', alpha=.15)
    axes[0].legend(frameon=False)
    fig.suptitle('Revision-frequency ranking depends on what counts as a change\nInteger-display changes are not equivalent to ≥1°C native changes', fontsize=15)
    fig.savefig(OUT / 'frequency_definitions.png', dpi=180)
    fig.savefig(OUT / 'frequency_definitions.svg')
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
    for ax, var in zip(axes, VARIABLES):
        for i, p in enumerate(PRODUCTS):
            rows = [r for r in policies if r['variable'] == var and r['product'] == p]
            rows.sort(key=lambda r: r['mean_updates'])
            ax.plot([r['mean_updates'] for r in rows], [r['final_mae_c'] for r in rows],
                    'o-', color=colors[p], label=labels[p], alpha=.85)
            for r in rows:
                if r['policy'] in ('all', 'threshold_1c', 'hold_D7'):
                    text = {'all': 'all', 'threshold_1c': '1°C', 'hold_D7': 'D7 held'}[r['policy']]
                    if p == 'hko' and r['policy'] == 'threshold_1c':
                        continue
                    if p == 'hko' and r['policy'] == 'all':
                        text = 'all = 1°C'
                    offsets = {
                        'hko': {'all': (10,-18), 'hold_D7': (8,-14)},
                        'nearest': {'all': (-20,-18), 'threshold_1c': (-12,18), 'hold_D7': (12,12)},
                        'bilinear': {'all': (-20,12), 'threshold_1c': (12,-18), 'hold_D7': (12,30)},
                    }
                    ax.annotate(text, (r['mean_updates'], r['final_mae_c']),
                                xytext=offsets[p][r['policy']], textcoords='offset points', fontsize=8, color=colors[p],
                                arrowprops=dict(arrowstyle='-', color=colors[p], lw=.5))
        ax.set(title=var.upper(), xlabel='Mean displayed numerical revisions per target',
               ylabel='Final displayed MAE (°C)', xlim=(-.15, 6.35), ylim=(0, 3.5 if var=='tmax' else 1.6))
        ax.grid(alpha=.18)
    axes[0].legend(frameon=False)
    fig.suptitle('Historical replay: withholding small changes\nOriginal precision; thresholds 0, 0.5, 1, 2°C and hold D7', fontsize=15)
    fig.savefig(OUT / 'threshold_replay.png', dpi=180)
    fig.savefig(OUT / 'threshold_replay.svg')
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(12, 7.4), constrained_layout=True)
    for i, var in enumerate(VARIABLES):
        for j, metric in enumerate(('mean_gain_per_opportunity_c', 'gain_per_changed_update_c')):
            ax = axes[i, j]
            rows = [r for r in baselines if r['mode'] == 'integer_c' and r['variable'] == var]
            for k, r in enumerate(rows):
                v = r[metric]
                ax.bar(k, v, color=colors[r['product']], width=.65)
                ax.errorbar(k, v, yerr=[[v-r[f'{metric}_ci7_low']], [r[f'{metric}_ci7_high']-v]],
                            color='#193B50', capsize=4, fmt='none')
            ax.set_xticks(range(3), [labels[r['product']] for r in rows])
            ax.set_ylabel('Absolute error removed (°C)')
            ax.set_title(var.upper() + ': ' + ('per daily opportunity' if j == 0 else 'per changed forecast'))
            ax.axhline(0, color='#193B50', lw=.7);ax.grid(axis='y', alpha=.15)
    fig.suptitle('Temperature revision benefit at common integer precision\nMarginal paired-calendar-block 95% intervals; different denominators answer different questions', fontsize=14)
    fig.savefig(OUT / 'revision_benefit.png', dpi=180)
    fig.savefig(OUT / 'revision_benefit.svg')
    plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True)
    before = {n: digest(SOURCE / n) for n in SOURCES}
    paths, truths = load_paths()
    weights = {b: bootstrap_weights(b) for b in (7, 14)}
    baselines, comparisons, policies, policy_comparisons, pareto, lead_rows = [], [], [], [], [], []
    bank = {}
    for mode in MODES:
        for var in VARIABLES:
            for p in PRODUCTS:
                path = rounded(paths[var, p]) if mode == 'integer_c' else paths[var, p]
                daily = daily_metrics(path, truths[var])
                row, point, draws = summarize(daily, weights)
                bank[mode, var, p] = point, draws
                baselines.append(dict(mode=mode, variable=var, product=p) | row)
                for j in range(6):
                    gain = np.abs(path[:, j] - truths[var]) - np.abs(path[:, j+1] - truths[var])
                    change = (np.abs(path[:, j+1] - path[:, j]) > EPS).astype(float)
                    r = dict(mode=mode, variable=var, product=p, old_lead=7-j, new_lead=6-j,
                             n_dates=365, n_changed=int(change.sum()), mean_gain_c=float(gain.mean()),
                             gain_per_changed_update_c=float(gain.sum()/change.sum()) if change.sum() else None)
                    for block, w in weights.items():
                        low, high, _ = interval(w @ gain)
                        r.update({f'ci{block}_low': low, f'ci{block}_high': high})
                    lead_rows.append(r)
            for a, b in (('nearest', 'hko'), ('bilinear', 'hko'), ('bilinear', 'nearest')):
                pa, da = bank[mode, var, a]; pb, db = bank[mode, var, b]
                comparisons += differences(pa, pb, da, db, dict(mode=mode, variable=var, contrast=a+'_minus_'+b),
                    ('mean_updates', 'final_mae_c', 'net_gain_c', 'mean_gain_per_opportunity_c',
                     'gain_per_changed_update_c', 'gain_per_absolute_revision', 'improved_pct_changed'), weights)
                comparisons += differences(pa, pb, da, db, dict(mode=mode, variable=var, contrast=a+'_minus_'+b),
                    ('mean_adjacent_changes_ge1c',), weights)
            for a in PRODUCTS:
                pa, _ = bank[mode, var, a]
                dominated_by = [b for b in PRODUCTS if b != a
                    and bank[mode, var, b][0]['mean_updates'] <= pa['mean_updates']
                    and bank[mode, var, b][0]['final_mae_c'] <= pa['final_mae_c']
                    and (bank[mode, var, b][0]['mean_updates'] < pa['mean_updates']
                         or bank[mode, var, b][0]['final_mae_c'] < pa['final_mae_c'])]
                pareto.append(dict(mode=mode, variable=var, product=a,
                                   count_definition='any_change',
                                   sample_dominated_by=';'.join(dominated_by), sample_frontier=not dominated_by))
                if mode == 'native':
                    dominated_by_ge1 = [b for b in PRODUCTS if b != a
                        and bank[mode, var, b][0]['mean_adjacent_changes_ge1c'] <= pa['mean_adjacent_changes_ge1c']
                        and bank[mode, var, b][0]['final_mae_c'] <= pa['final_mae_c']
                        and (bank[mode, var, b][0]['mean_adjacent_changes_ge1c'] < pa['mean_adjacent_changes_ge1c']
                             or bank[mode, var, b][0]['final_mae_c'] < pa['final_mae_c'])]
                    pareto.append(dict(mode=mode, variable=var, product=a, count_definition='adjacent_ge1c',
                                       sample_dominated_by=';'.join(dominated_by_ge1), sample_frontier=not dominated_by_ge1))
    for var in VARIABLES:
        for p in PRODUCTS:
            raw = paths[var, p]
            reference, reference_draws = bank['native', var, p]
            for threshold in (*THRESHOLDS, None):
                name = 'hold_D7' if threshold is None else ('all' if threshold == 0 else f'threshold_{threshold:g}c')
                display = replay(raw, threshold)
                if threshold == 0 and not np.array_equal(display, raw):
                    raise AssertionError('All-update replay not original')
                if threshold is None and not np.array_equal(display, np.repeat(raw[:, :1], 7, axis=1)):
                    raise AssertionError('Hold-D7 replay changed')
                row, point, draws = summarize(daily_metrics(display, truths[var]), weights)
                identity = dict(variable=var, product=p, policy=name, threshold_c=threshold)
                policies.append(identity | row)
                policy_comparisons += differences(point, reference, draws, reference_draws, identity,
                    ('mean_updates', 'final_mae_c', 'net_gain_c', 'mean_gain_per_opportunity_c'), weights)
    write_csv('baseline_summary.csv', baselines)
    write_csv('paired_product_contrasts.csv', comparisons)
    write_csv('sample_pareto.csv', pareto)
    write_csv('benefit_by_lead.csv', lead_rows)
    write_csv('policy_summary.csv', policies)
    write_csv('policy_contrasts.csv', policy_comparisons)
    make_plots(baselines, policies)
    after = {n: digest(SOURCE / n) for n in SOURCES}
    if before != after:
        raise AssertionError('Source files changed')
    settings = dict(analysis_date_hkt='2026-11-19', source_sha256=before,
        products=list(PRODUCTS), variables=list(VARIABLES), n_dates=365, opportunities_per_path=6,
        common_precision='integer Celsius, half away from zero; observations unchanged',
        native_change_tolerance_c=EPS, policy_thresholds_c=list(THRESHOLDS), forced_D1_refresh=False,
        bootstrap_draws=DRAWS, bootstrap_seed=SEED, calendar_blocks=[7, 14],
        numpy_version=np.__version__, source_files_unchanged=True,
        limits=['retrospective temperature reconstruction proxy', 'historical public availability unverified',
                'different forecast ages', 'one station, one year', 'marginal CIs, no multiplicity adjustment',
                'common integer display is analyst-created', 'thresholds not optimized or independently validated'])
    (OUT/'settings.json').write_text(json.dumps(settings, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(dict(status='complete', baseline_rows=len(baselines), contrast_rows=len(comparisons),
                         policy_rows=len(policies), policy_contrast_rows=len(policy_comparisons))))


if __name__ == '__main__':
    main()
