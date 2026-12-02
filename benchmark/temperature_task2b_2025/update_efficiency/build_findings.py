"""Build the Chinese research account from validated result tables."""
import csv
import hashlib
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
LABELS={'hko':'HKO','nearest':'GFS nearest','bilinear':'GFS bilinear'}


def read(name):
    with (OUT/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))


def num(value,digits=3):return f'{float(value):.{digits}f}'


def main():
    baseline=read('baseline_summary.csv')
    contrasts=read('paired_product_contrasts.csv')
    policies=read('policy_summary.csv')
    pc=read('policy_contrasts.csv')
    validation=json.loads((OUT/'validation.json').read_text())
    if validation['status']!='passed':raise ValueError('Unverified results')
    def b(mode,var,p):return next(r for r in baseline if (r['mode'],r['variable'],r['product'])==(mode,var,p))
    def endpoint(value):
        x=float(value)
        return f'{x:.3g}' if 0<abs(x)<0.001 else num(x)
    def ci(r):return f"{num(r['estimate'])} [{endpoint(r['ci7_low'])}, {endpoint(r['ci7_high'])}]"
    text=['# 2025 温度：修订次数、最终准确度与更新收益',
          '', '2026-11-19 HKT。Task 2b 温度补充；只读使用已提交数据，无新下载、数据库写入或幻灯片修改。',
          '', '**在统一整数显示口径下，HKO 兼具更少的数值修订和更低的 D1 MAE；但“更新更少”的排序依赖计数定义。GFS 的 Tmin 累计误差回收较多，并不意味着最终更准；收益差异还受数值精度影响。**',
          '', '只在同一目标日的 D7→D1 路径上比较：每变量 365 个共同日期、每条路径六次日更机会。HKO 与 GFS nearest／bilinear 使用父分析相同的 HKT [00:00, next 00:00) 观测日、选版和温度重建。这里的“更新”是数值变化，不是公告发布次数、机构真实更新频率、模型运行次数或计算成本。',
          '', '## 1. 如何衡量“尽量少更新，最终尽量准”',
          '', '同时考察平均修订次数和 D1 MAE，两者均越低越好。没有把 MAE/次数作为效率：固定误差时，这种比值会奖励更多更新；MAE×次数又会把从不更新的策略记为零。没有预设每次修订值多少误差成本，因此不强行给唯一综合分数。',
          '', '主口径先把所有产品整条预测路径转换为整数 °C（正负数均 half-away-from-zero，非 bankers rounding），不舍入观测。次数和误差在同一显示路径上计算。这是分析者设定的共同显示约定，不是声称 GFS 原产品以整数发布。',
          '', '| 变量 | 产品 | D7→D1 平均修订次数（最多6） | 最终 D1 MAE（°C） | D7 初始 MAE（°C） |',
          '|---|---|---:|---:|---:|']
    for var in ('tmax','tmin'):
        for p in LABELS:
            r=b('integer_c',var,p)
            text.append(f"| {var.upper()} | {LABELS[p]} | {num(r['mean_updates'],2)} | {num(r['final_mae_c'])} | {num(r['initial_mae_c'])} |")
    text += ['', '在这一定义下，两变量的 HKO 点估计均在“次数更少、误差更低”的方向。GFS−HKO 的配对次数差和 D1 MAE 差的七日／十四日 marginal CIs 均在零以上。这里是特定产品路径的比较，不是关于机构所有预报的排序；两个坐标的区间也不是联合置信区域。',
             '', '![数值修订与最终误差](results/frequency_accuracy.png)',
             '', '## 2. “数值发生改变”和“原始变动达到1°C”不是同一种计数',
             '', '| 变量 | 产品 | 原始值任意变化／目标日 | 整数显示变化／目标日 | 原始相邻变化 ≥1°C／目标日 |',
             '|---|---|---:|---:|---:|']
    for var in ('tmax','tmin'):
        for p in LABELS:
            r=b('native',var,p);s=b('integer_c',var,p)
            text.append(f"| {var.upper()} | {LABELS[p]} | {num(r['mean_updates'],2)} | {num(s['mean_updates'],2)} | {num(r['mean_adjacent_changes_ge1c'],2)} |")
    text += ['', '**只计原始相邻变动 ≥1°C 时，GFS 的次数反而更少。**例如 20.49→20.51°C 原始变化只有 0.02°C，但共同整数显示会从 20→21°C，因此属于显示修订、不属于原始 ≥1°C 变动。两种定义没有矛盾：分别衡量可见数字变化与原始变动幅度。',
             '', '因此，“HKO 更新更少”必须限定为本研究的任意原始变化或共同整数显示变化口径；不能写成所有合理门槛下都更少。原始 ≥1°C 计数也不意味着小幅更新被实际隐藏。',
             '', '![修订次数的定义敏感性](results/frequency_definitions.png)',
             '', '## 3. 更新收益：同等机会、每次改动与最终准确度',
             '', '`RevisionGain = |旧预测−实测| − |新预测−实测|`；正值表示误差减少。',
             '', '- **每次日更机会收益**：六次机会均计入，没改变数字时收益为零。用于比较固定观察日程下的平均改善。',
             '- **每次实际改动收益**：总收益除以数值修订总数，次数和收益使用相同精度路径。无修订时该比值未定义，不能设为无限效率或零误差。',
             '- **累计收益**：D7 MAE−D1 MAE。逐次收益会望远镜相消，因此它只取决于首尾误差，不能单独识别中间路径是否高效。',
             '', '| 变量 | 产品 | 每次机会收益（°C） | 每次实际改动收益（°C） | D7→D1 累计收益（°C） |',
             '|---|---|---:|---:|---:|']
    for var in ('tmax','tmin'):
        for p in LABELS:
            r=b('integer_c',var,p)
            text.append(f"| {var.upper()} | {LABELS[p]} | {num(r['mean_gain_per_opportunity_c'])} | {num(r['gain_per_changed_update_c'])} | {num(r['net_gain_c'])} |")
    text += ['', '**Tmax：**共同整数显示下，HKO 每次实际改动的净收益高于两种 GFS 方法；配对差的七日、十四日 CIs 均支持此方向。但每次日更机会的收益差仍不明确，不能把“单次改动较有效”替换成“同等机会下平均收益明确更高”。',
             '', '**Tmin：**GFS 回收的累计误差点估计较多，同时 D7 起点误差较大、D1 仍比 HKO 差。HKO 每次实际改动收益的点估计较高，但与 GFS 的配对差 CI 跨零，不能确定谁的单次改动收益更高。条件于不同产品发生改动的子样本，这个指标也不是改动的因果效果。',
             '', '### 配对收益差及精度敏感性',
             '', '以下均为 GFS−HKO；每次机会和每次实际改动的单位均为 °C，括号为七日块配对95% CI。',
             '', '| 精度 | 变量 | 比较 | 每次机会收益差 | 每次实际改动收益差 |',
             '|---|---|---|---|---|']
    for mode in ('integer_c','native'):
        for var in ('tmax','tmin'):
            for p in ('nearest','bilinear'):
                rr=[r for r in contrasts if (r['mode'],r['variable'],r['contrast'])==(mode,var,p+'_minus_hko')]
                opportunity=next(r for r in rr if r['metric']=='mean_gain_per_opportunity_c')
                changed=next(r for r in rr if r['metric']=='gain_per_changed_update_c')
                text.append(f"| {'共同整数' if mode=='integer_c' else '原始精度'} | {var.upper()} | {LABELS[p]}−HKO | {ci(opportunity)} | {ci(changed)} |")
    text += ['', '原始精度下，两种 GFS 的 Tmin 每次机会收益均比 HKO 高，配对区间不跨零；共同整数显示下 nearest 仍支持较高收益，bilinear 差值则不明确。**“GFS 的 Tmin 更新收益明确更高”不是完全不受显示精度影响的结论。**原始精度的 GFS 每次实际改动收益较低，部分来自几乎每个日更机会都有小数变化；不能把原始精度比值当成公平发布精度下的唯一排名。',
             '', '![更新收益的分母差异](results/revision_benefit.png)',
             '', '## 4. 如果实际减少展示更新，会付出多少最终误差？',
             '', '在原始精度下先展示 D7。之后每天只在候选值与**上一次已展示值**的差达到门槛时才替换；不使用实测决定，不强制在 D1 更新。固定门槛为 0、0.5、1、2°C，另含一直保留 D7。未搜索最有利门槛，未训练新模型，未验证真正运行成本或用户反应。',
             '', '这不同于只数“原始相邻变动≥1°C”：被压住的小变化会累积，与上次展示值比较后可能触发后续更新。',
             '', '| 变量 | 产品 | 原策略次数→1°C门槛次数 | 原策略最终MAE→门槛最终MAE（°C） | 误差增加及配对95% CI（°C） |',
             '|---|---|---|---|---|']
    for var in ('tmax','tmin'):
        for p in LABELS:
            original=next(r for r in policies if (r['variable'],r['product'],r['policy'])==(var,p,'all'))
            limited=next(r for r in policies if (r['variable'],r['product'],r['policy'])==(var,p,'threshold_1c'))
            delta=next(r for r in pc if (r['variable'],r['product'],r['policy'],r['metric'])==(var,p,'threshold_1c','final_mae_c'))
            text.append(f"| {var.upper()} | {LABELS[p]} | {num(original['mean_updates'],2)}→{num(limited['mean_updates'],2)} | {num(original['final_mae_c'])}→{num(limited['final_mae_c'])} | {ci(delta)} |")
    text += ['', '1°C门槛对 HKO 没有效果，因为原温度值为整数。对 GFS，它减少约81–85%的展示数值变化，但多数比较伴随较高的最终 MAE。Bilinear Tmax 的误差增加 CI 跨零：只能说代价仍不明确，不能说已经证明无损；没有预设可接受的误差损失界限，因此也未作非劣效或等效判定。',
             '', '原始路径的收益分解也显示，小于1°C的修订合计贡献了正的净收益点估计。例如 bilinear Tmax/Tmin 分别为约0.097/0.194°C／目标日。这是原路径上的算术分解，不等于在另一条压制更新路径中能保留或丢弃的因果收益。',
             '', '![减少展示更新的历史重放](results/threshold_replay.png)',
             '', '## 5. 报告可以采用的结论',
             '', '> 对2025年总部的回顾性温度路径，在共同整数显示口径下，HKO 用较少数值修订取得较低的最终误差；但修订频率排名会随计数门槛改变。GFS 的最低温累计误差回收较多，与其较大的初始误差并存，不能据此判定最终预测更好。每次修订收益和同等更新机会收益回答不同问题。阈值重放显示可以显著减少 GFS 的显示变动，但通常需承担一定准确度代价。',
             '', '不能据此声称 HKO 在所有更新策略下最优、GFS 小修订没有价值、减少展示变化会减少模型计算成本，或已找到最佳1°C门槛。若要选部署策略，需先确定每次更新的成本和可接受的误差损失，再用尚未探索的新时段验证。',
             '', '## 6. 不确定性、边界与复现',
             '', '- 七日／十四日日历 circular block bootstrap，2,000次，seed3522；同一目标日全部产品、leads一起抽样，所有比值在抽样内重算。区间为逐项 marginal CIs，未校正多重比较，不把坐标误差棒当联合置信区。',
             '- GFS 仍为三小时温度轨迹重建的日极值近似；historical public availability 未验证；HKO 与 GFS 选版的信息年龄不同。一次日更快照分析不能代表四个GFS daily runs的实际发布频率或所有HKO intraday bulletins。',
             '- 一站一年、回顾性探索；不能推论机构总体优越性。原始精度、共同整数显示与阈值展示策略是三个不同对象，不能交叉拼接次数和误差。',
             '- 父目录原结果与雨量研究未改动，数据库无需连接。输入SHA-256见 [settings](results/settings.json)。',
             '', f"独立核对通过：{validation['numeric_checks']:,}项数值核对、{validation['independent_intervals_checked']}个配对／边际区间重算、{validation['complete_paths_checked']:,}条完整产品路径；另有6项语义测试涵盖阈值累积、无强制最终更新、舍入及收益分母。核对读取实际源CSV，使用独立Decimal舍入、逐路径循环及直接index重采样，不导入主计算函数。见 [validation](results/validation.json)。",
             '', '从仓库根目录复现：', '', '```powershell',
             '.\\.venv\\Scripts\\python.exe -m unittest discover -s benchmark/temperature_task2b_2025/update_efficiency -p test_analysis.py -v',
             '.\\.venv\\Scripts\\python.exe benchmark/temperature_task2b_2025/update_efficiency/analyze.py',
             '.\\.venv\\Scripts\\python.exe benchmark/temperature_task2b_2025/update_efficiency/verify.py',
             '.\\.venv\\Scripts\\python.exe benchmark/temperature_task2b_2025/update_efficiency/build_findings.py',
             '```', '', '结果表：[频率与收益](results/baseline_summary.csv)、[产品配对差](results/paired_product_contrasts.csv)、[按提前天数的收益](results/benefit_by_lead.csv)、[阈值策略](results/policy_summary.csv)、[策略配对差](results/policy_contrasts.csv)、[样本Pareto关系](results/sample_pareto.csv)。图表同时提供 PNG／可编辑文字SVG。分析定义见 [PLAN](PLAN.md)，父实验定义见 [Task 2b 温度](../README.md)。', '']
    (HERE/'README.md').write_text('\n'.join(text),encoding='utf-8',newline='\n')
    manifest={str(p.relative_to(HERE)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest()
              for p in sorted(HERE.rglob('*')) if p.is_file() and '__pycache__' not in str(p)
              and p.name!='manifest.json'}
    (OUT/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'status':'complete','readme_lines':len(text),'manifest_files':len(manifest)}))


if __name__=='__main__':main()
