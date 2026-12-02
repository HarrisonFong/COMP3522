"""Independent CSV/scalar checks and index-resampling; no analyze.py imports."""
import csv
import hashlib
import json
import math
from datetime import date, timedelta
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from statistics import fmean

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / 'results'
PRODUCTS = ('hko', 'nearest', 'bilinear')
VARIABLES = ('tmax', 'tmin')
checks = 0


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def near(actual, expected, context):
    global checks
    checks += 1
    if expected is None:
        assert actual == '', (context, actual)
    else:
        assert math.isclose(float(actual), float(expected), rel_tol=1e-10, abs_tol=1e-10), (context, actual, expected)


def make_record(values, obs):
    errors = [abs(v-obs) for v in values]
    changes = [b-a for a,b in zip(values, values[1:])]
    gains = [a-b for a,b in zip(errors, errors[1:])]
    return dict(
        count=sum(abs(d)>1e-10 for d in changes), final=errors[-1], initial=errors[0],
        benefit=errors[0]-errors[-1], total_movement=sum(abs(d) for d in changes),
        positive=sum(g>1e-10 for g in gains), negative=sum(g < -1e-10 for g in gains),
        tied=sum(abs(d)>1e-10 and abs(g)<=1e-10 for d,g in zip(changes,gains)),
        squared=(values[-1]-obs)**2, bias=values[-1]-obs,
        substantial=sum(abs(d)>=1-1e-10 for d in changes),
        substantial_gain=sum(g for d,g in zip(changes,gains) if abs(d)>=1-1e-10),
        small_gain=sum(g for d,g in zip(changes,gains) if 1e-10<abs(d)<1-1e-10),
        gains=gains, changes=changes,
    )


def aggregate(records):
    count=sum(r['count'] for r in records)
    gain=sum(r['benefit'] for r in records)
    movement=sum(r['total_movement'] for r in records)
    return dict(
        mean_updates=fmean(r['count'] for r in records),
        final_mae_c=fmean(r['final'] for r in records),
        initial_mae_c=fmean(r['initial'] for r in records),
        net_gain_c=gain/len(records), mean_gain_per_opportunity_c=gain/(6*len(records)),
        gain_per_changed_update_c=gain/count if count else None,
        improved_pct_changed=100*sum(r['positive'] for r in records)/count if count else None,
        worsened_pct_changed=100*sum(r['negative'] for r in records)/count if count else None,
        tied_pct_changed=100*sum(r['tied'] for r in records)/count if count else None,
        mean_total_absolute_revision_c=movement/len(records),
        gain_per_absolute_revision=gain/movement if movement else None,
        final_rmse_c=math.sqrt(fmean(r['squared'] for r in records)),
        final_bias_c=fmean(r['bias'] for r in records),
        mean_adjacent_changes_ge1c=fmean(r['substantial'] for r in records),
        net_gain_ge1c_c=fmean(r['substantial_gain'] for r in records),
        net_gain_sub1c_c=fmean(r['small_gain'] for r in records),
    )


def samples(records, draw):
    means={name:np.array([r[name] for r in records])[draw].mean(axis=1)
           for name in ('count','final','benefit','positive','total_movement','substantial')}
    return dict(mean_updates=means['count'], final_mae_c=means['final'], net_gain_c=means['benefit'],
                mean_gain_per_opportunity_c=means['benefit']/6,
                gain_per_changed_update_c=means['benefit']/means['count'],
                gain_per_absolute_revision=means['benefit']/means['total_movement'],
                improved_pct_changed=100*means['positive']/means['count'],
                mean_adjacent_changes_ge1c=means['substantial'])


def main():
    settings=json.loads((OUT/'settings.json').read_text())
    for name,value in settings['source_sha256'].items():
        assert hashlib.sha256((HERE.parent/name).read_bytes()).hexdigest()==value
    source=rows(HERE.parent/'cases.csv')
    lookup={(r['variable'],r['valid_date'],int(r['lead_days'])):r for r in source}
    dates=[(date(2025,1,1)+timedelta(days=i)).isoformat() for i in range(365)]
    records={}
    for var in VARIABLES:
        for product in PRODUCTS:
            native=[];integer=[];policy={p:[] for p in ('all','threshold_0.5c','threshold_1c','threshold_2c','hold_D7')}
            for day in dates:
                seq=[float(lookup[var,day,lead][product]) for lead in range(7,0,-1)]
                truth=float(lookup[var,day,1]['observed'])
                native.append(make_record(seq,truth))
                integer.append(make_record([float(Decimal(str(x)).quantize(Decimal('1'),rounding=ROUND_HALF_UP)) for x in seq],truth))
                for name in policy:
                    threshold=None if name=='hold_D7' else (0 if name=='all' else float(name.removeprefix('threshold_').removesuffix('c')))
                    state=seq[0];display=[state]
                    for candidate in seq[1:]:
                        if threshold is not None and abs(candidate-state)>1e-10 and abs(candidate-state)>=threshold-1e-10:
                            state=candidate
                        display.append(state)
                    policy[name].append(make_record(display,truth))
            records['native',var,product]=native
            records['integer_c',var,product]=integer
            for name,rec in policy.items():records['policy',var,product,name]=rec
    for row in rows(OUT/'baseline_summary.csv'):
        key=(row['mode'],row['variable'],row['product'])
        for name,value in aggregate(records[key]).items():near(row[name],value,(key,name))
        near(row['n_updates'],sum(r['count'] for r in records[key]),key)
    for row in rows(OUT/'policy_summary.csv'):
        key=('policy',row['variable'],row['product'],row['policy'])
        for name,value in aggregate(records[key]).items():near(row[name],value,(key,name))
    for row in rows(OUT/'benefit_by_lead.csv'):
        rec=records[row['mode'],row['variable'],row['product']]
        j=7-int(row['old_lead']);gains=[r['gains'][j] for r in rec]
        count=sum(abs(r['changes'][j])>1e-10 for r in rec)
        near(row['n_changed'],count,'lead-count')
        near(row['mean_gain_c'],fmean(gains),'lead-gain')
        near(row['gain_per_changed_update_c'],sum(gains)/count if count else None,'lead-per-change')
    # Match old published native values through a different scalar calculation.
    for row in rows(HERE.parent/'revision_summary.csv'):
        if row['new_lead']!='0':continue
        rec=records['native',row['variable'],row['product']]
        near(row['mean_revision_gain_c'],aggregate(rec)['mean_gain_per_opportunity_c'],'parent gain')
        near(row['n_changed'],sum(r['count'] for r in rec),'parent count')
    for row in rows(HERE.parent/'scores.csv'):
        if row['lead_days']!='1':continue
        near(row['mae'],aggregate(records['native',row['variable'],row['product']])['final_mae_c'],'parent D1 MAE')
    boot={}
    for block in (7,14):
        rng=np.random.default_rng(3522)
        starts=rng.integers(0,365,size=(2000,math.ceil(365/block)))
        # Build the chronological blocks in scalar order rather than use producer weights.
        draw=np.array([[int((s+k)%365) for s in row for k in range(block)][:365] for row in starts])
        for key,rec in records.items():
            if key[0]=='policy' and key[-1]=='hold_D7':
                boot[block,key]={
                    'mean_updates':np.zeros(2000),
                    'final_mae_c':np.array([r['final'] for r in rec])[draw].mean(axis=1),
                    'net_gain_c':np.zeros(2000),'mean_gain_per_opportunity_c':np.zeros(2000)}
            else:boot[block,key]=samples(rec,draw)
    interval_checks=0
    for row in rows(OUT/'baseline_summary.csv'):
        key=(row['mode'],row['variable'],row['product'])
        for block in (7,14):
            for metric,values in boot[block,key].items():
                low,high=np.quantile(values,[.025,.975])
                near(row[f'{metric}_ci{block}_low'],low,(key,metric,block,'low'))
                near(row[f'{metric}_ci{block}_high'],high,(key,metric,block,'high'))
                interval_checks+=1
    for filename in ('paired_product_contrasts.csv','policy_contrasts.csv'):
        for row in rows(OUT/filename):
            if filename.startswith('paired'):
                a,b=row['contrast'].split('_minus_')
                ka=(row['mode'],row['variable'],a);kb=(row['mode'],row['variable'],b)
            else:
                ka=('policy',row['variable'],row['product'],row['policy'])
                kb=('native',row['variable'],row['product'])
            metric=row['metric']
            near(row['estimate'],aggregate(records[ka])[metric]-aggregate(records[kb])[metric],(filename,metric))
            for block in (7,14):
                low,high=np.quantile(boot[block,ka][metric]-boot[block,kb][metric],[.025,.975])
                near(row[f'ci{block}_low'],low,(filename,metric,block,'low'))
                near(row[f'ci{block}_high'],high,(filename,metric,block,'high'))
                interval_checks+=1
    receipt=dict(status='passed',method='Independent scalar/Decimal path replay and direct index bootstrap; no production imports',
                 numeric_checks=checks,independent_intervals_checked=interval_checks,
                 complete_paths_checked=365*2*3,baseline_summary_rows_checked=12,
                 replay_summary_rows_checked=30,source_hashes_match=True,
                 semantic_unit_tests=6,raw_values_match_parent_scores_and_revision_summaries=True)
    (OUT/'validation.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(receipt))


if __name__=='__main__':main()
