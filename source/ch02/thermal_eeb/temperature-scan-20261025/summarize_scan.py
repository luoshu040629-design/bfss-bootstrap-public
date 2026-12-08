"""Collect only passing source audits and draw temperature curves with missing-data gaps."""
from pathlib import Path
from decimal import Decimal,ROUND_FLOOR,ROUND_CEILING
import csv,json,time
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
OBJECTIVES=['bosonic','fermion','energy']


def main():
    fit=json.loads((HERE/'radius-fit.json').read_text());points=[r for r in fit['points'] if r['first_batch']]
    rows=[];sources=[];audits=[];count=0
    for point in points:
        folder=HERE/('T'+point['temperature'].replace('.','p'))
        for ch in [51,139]:
            path=folder/f'channels{ch}/results.json';report=json.loads(path.read_text()) if path.exists() else {'records':{}}
            row=dict(temperature=point['temperature'],channels=ch,x2=point['x2'],radius_exact=point['radius_exact'],passed_directions=0)
            for obj in OBJECTIVES:
                for direction in ['lower','upper']:
                    key=f'{obj}-{direction}';value=''
                    if key=='energy-lower':value='0'
                    r=report['records'].get(key)
                    if r and r['passed']:
                        a=json.loads(Path(r['audit_file']).read_text());assert a['passed'] and a['threshold']=='1e-7'
                        assert a['objective']==obj and a['constraints_replayed']==(12839 if ch==51 else 51722)
                        assert a['cones_replayed']==(188 if ch==51 else 292)
                        model=json.loads((Path(r['audit_file']).parent/'model-summary.json').read_text())
                        assert model['temperature']==point['temperature_exact'] and model['radius']==point['radius_exact']
                        assert a['direction']==direction and a['original_source_replay']
                        metrics=['equality_max','stationarity_max','absolute_gap','complementarity','kkt_identity','export_rounding_budget']
                        assert all(abs(Decimal(a[k]))<=Decimal('1e-7') for k in metrics)
                        assert a['primal_cones_pass'] and a['dual_cones_pass']
                        audits.append(dict(temperature=point['temperature'],channels=ch,objective=obj,direction=direction,
                                           **{k:a[k] for k in metrics},audit_file=r['audit_file']))
                        x=Decimal(a['accepted_bound'])
                        if key=='energy-lower':x=max(Decimal(0),x)
                        value=format(x.quantize(Decimal('0.00000001'),rounding=ROUND_FLOOR if direction=='lower' else ROUND_CEILING),'f')
                        row['passed_directions']+=1;count+=1;sources.append(dict(temperature=point['temperature'],channels=ch,objective=obj,direction=direction,**r))
                    row[key]=value
            rows.append(row)
    with (HERE/'energy-bounds.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    if audits:
        with (HERE/'audit-summary.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(audits[0]));writer.writeheader();writer.writerows(audits)
    energies={float(r['temperature']):r for r in csv.DictReader(Path('D:/CodexRuns/bfss-energy-20261008/literature-ungauged-energy.csv').open())}
    F2=[19.60,19.830,20.111,20.430,20.788,21.219]
    ts=np.array([float(p['temperature']) for p in points]);E=np.array([float(energies[t]['energy_per_N2']) for t in ts])
    mc={'energy':E,'bosonic':E/3+np.array(F2)/2,'fermion':2*E/3-np.array(F2)/2}
    with (HERE/'monte-carlo-comparison.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=['temperature','F2','energy','bosonic','fermion'])
        writer.writeheader()
        writer.writerows(dict(temperature=t,F2=F2[i],**{o:mc[o][i] for o in OBJECTIVES}) for i,t in enumerate(ts))
    fig,axes=plt.subplots(1,3,figsize=(13.2,4.1));labels={'bosonic':r'$(K+V)/(N^2\lambda^{1/3})$','fermion':r'$f/(N^2\lambda^{1/3})$','energy':r'$E/(N^2\lambda^{1/3})$'}
    for ax,obj in zip(axes,OBJECTIVES):
        for ch,color,style in [(51,'#4c78a8','--'),(139,'#c64b3c','-')]:
            group=[r for r in rows if r['channels']==ch]
            lo=np.array([float(r[obj+'-lower']) if r[obj+'-lower'] else np.nan for r in group]);hi=np.array([float(r[obj+'-upper']) if r[obj+'-upper'] else np.nan for r in group])
            ax.plot(ts,lo,style,color=color,marker='o',ms=3,label=f'{ch} channels, lower')
            ax.plot(ts,hi,style,color=color,marker='s',ms=3,label=f'{ch} channels, upper')
            if ch==139:ax.fill_between(ts,lo,hi,color=color,alpha=.1)
        ax.plot(ts,mc[obj],'k.',ms=6,label='Monte Carlo extrapolation')
        ax.set(xlabel=r'$T/\lambda^{1/3}$',ylabel=labels[obj],xlim=(.48,1.02));ax.grid(alpha=.15)
    axes[0].legend(fontsize=7,frameon=False);fig.tight_layout()
    fig.savefig(HERE/'BFSS-energy-temperature-radius-fit.png',dpi=180);fig.savefig(HERE/'BFSS-energy-temperature-radius-fit.pdf');plt.close(fig)
    data=dict(updated=time.strftime('%Y-%m-%d %H:%M:%S'),passed_directions=count,expected_directions=72,
              all_requested_directions_passed=count==72,rows=rows,sources=sources,
              fixed_fitted_radius=True,radius_uncertainty_propagated=False,threshold='1e-7',
              total_energy_lower_combined_with_explicit_positivity=True)
    (HERE/'results.json').write_text(json.dumps(data,indent=2))
    lines=[f"更新时间：{data['updated']}。已通过原始模型完整审计的方向：{count}/72。",'',
        '输入为 Berkowitz、Hanada、Rinaldi、Vranas，arXiv:1802.02985v2 表 2 的 ungauged、大 N、连续极限半径。温度范围 [0.5,1] 已有六个数据点，属于区间内插值。',
        '', '采用带论文误差权重的经验二次式，令 u=T−0.75：',
        'R²(T)=3.7389476393923875+0.20915592048534412 u+0.3050072350742002 u²，x₂(T)=R²(T)/9。',
        f"二次式 χ²/dof={fit['fit_comparison']['2']['chi2']:.6f}/3；线性式 χ²/dof={fit['fit_comparison']['1']['chi2']:.6f}/4。误差按论文给定值保留，未用很小的 χ² 缩小误差。",'',
        '线性拟合也与论文误差相容；二次式用于描述数据的平滑曲率，并非数据唯一决定的温度律。拟合参数的协方差不能代替模型选择误差。','',
        '这不是已知的精确解析半径公式。论文第 4.2.2 节式 (26) 给出的是低温 ungauged 与 gauged 半径之差的指数行为；它不能单独确定完整的 ungauged R²(T)。第 3 节 A+B exp(−C/T) 的绝对半径拟合针对纯玻色模型，不能直接作为超对称 BFSS 的精确公式。',
        '', 'Bootstrap 输入为拟合中心值；半径拟合的统计误差和模型选择误差尚未传播到能量界。radius-fit-grid.csv 给出半径的拟合标准误差（假设表中各温度误差独立），浅色半径带不是能量界的置信区间。',
        '', '模型：大 N、ungauged、普通正定热迹，矩阵对数 m=k=3；保留既有全部约束和 E≥0。能量除以 N²λ^(1/3)。每个温度重新代入原始系数，候选均经过原始等式、原始/对偶 PSD、驻点残差、差距、互补性、KKT 和舍入误差检查，统一阈值 10⁻⁷。',
        '', '| T | 通道 | x₂（拟合中心） | K+V | f | E | 通过方向 |',
        '|---:|---:|---:|---|---|---|---:|']
    for r in rows:
        intervals=[f"[{r[o+'-lower'] or '待定'}, {r[o+'-upper'] or '待定'}]" for o in OBJECTIVES]
        lines.append('| '+' | '.join([r['temperature'],str(r['channels']),f"{r['x2']:.10f}",*intervals,f"{r['passed_directions']}/6"])+' |')
    lines+=['','每个温度独立优化三种能量的上下界，共六个方向。总能量下界取已通过审计的对偶下界与 0 的较大值；在该方向尚未完成时，暂列显式非负性给出的 0。图中其他缺失数据保留空缺，未将失败候选连成界。',
        '', '图中的 MC 能量使用同文表 1；玻色/费米子中心值由表 2 的 F² 与表 1 的 E，利用 B=E/3+F²/2、f=2E/3−F²/2 推得。MC 能量和 F² 未作为 bootstrap 约束。',
        '', '结果为固定拟合半径条件下、既定容差的数值审计，不是无条件的精确代数证明。旧 T=0.5 点使用的是表中原始半径 3.707/9；本批在统一拟合半径下重新求解 T=0.5，旧半径的结果未混入本图。',
        '', '文件：radius-fit.json、radius-fit-grid.csv、BFSS-radius-temperature-fit.png/pdf、energy-bounds.csv、BFSS-energy-temperature-radius-fit.png/pdf、results.json。results.json 记录每个通过方向的原始审计文件。']
    lines+=['','为节省磁盘，已通过最终审计的部分中间乘子文件无损压缩为 .txt.gz，可通过 gzip 解压恢复。intermediate-archive.json 记录校验和；最终接受的证书直接保留在 source-normal 目录。']
    lines+=['','本批实际求解温度为 0.5、0.6、0.7、0.8、0.9、1.0；图中连线仅便于观察趋势，未证明相邻温度之间处处满足该线性插值界。半径公式可在整个区间内求值，任意新温度的能量界仍须单独求解。',
            '', 'audit-summary.csv 汇总每个接受结果的原始等式残差、对偶驻点残差、原始对偶差距、互补性及舍入误差；monte-carlo-comparison.csv 保存对比用的中心值。两种配置分别重放 12,839 / 51,722 条原始等式和 188 / 292 个正定锥。',
            '', '分能量的 MC 换算使用 V=F²/4 和热态维里关系 2K=4V+f，因此 B=E/3+F²/2、f=2E/3−F²/2。论文未提供这里所需的 E 与 F² 的协方差，图中只绘制分能量中心值，不构造其误差条。']
    (HERE/'results.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(json.dumps(dict(passed=count,total=72,updated=data['updated'])))


if __name__=='__main__':main()
