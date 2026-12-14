"""Write the report only after validating all figure and raw-data dependencies."""
from pathlib import Path as P
import json,sys,shutil,csv,statistics,os,zipfile
from PIL import Image
o=P(sys.argv[2]).resolve();os.chdir(sys.argv[1])
s=json.loads((o/'summary.json').read_text('utf8'))
S=s['funnel'];T=s['hits'];R=s['all_scores'];H=T[0]
target=s['target'];ref=s['reference']
f=[next(o.glob(prefix+'*.png')) for prefix in ['01_CNS','02_Top1','3D_01_','3D_02_','3D_03_','3D_04_','CNS_00_']]
for file in f:
 with Image.open(file) as im:im.verify()
for i in [0,6]:
 for ext in ['pdf','svg']:assert f[i].with_suffix('.'+ext).stat().st_size>1024
assert len(s['jobs'])==9 and not any(j['rc'] for j in s['jobs'])
assert len(T)==3 and all(v['entered']>v['retained'] for v in S)
shutil.copy('virtual_screening_cns.pse',o/'virtual_screening_cns.pse')
s['figures']=[p.name for p in f]
s['method']='LigPrep -i 1 -s 1; MW on input SMILES; ceiling of better half of scored HTVS, SP, MM-GBSA; require all Phase sites, then average SP, MM-GBSA, Shape and Phase ranks; MM-GBSA then name break ties'
s['phase_full_matches']=nph=sum(r['Phase'] is not None and r['matched']==len(s['features']) for r in R)
s['counts']=ns=[S[0]['entered']]+[r['retained'] for r in S]
s['plot_coordinates']=json.loads(P('projection.json').read_text())
s['report_seconds']=s.pop('invocation_seconds',s.get('report_seconds',0))
s['job_wall_span_approx_seconds']=round(P('jobs.jsonl').stat().st_mtime-P('raw.smi').stat().st_mtime,2)
s['feature_source']='s_phasehypo_SitesWithProj, CT atom coordinates and eph_features_table.csv (XP); no independent r_psp_Emol field used'
s['pose_sources']={'pharmacophore':'phase_hits.maegz + reference_crystal.pdb','complex':'SP_pv.maegz','scores':'prime_mmgbsa.maegz','shape':'shape_alignment.maegz','pharmshape':'pharm_shape_alignment.maegz'}
s['visual_scope']='Top1 is a computational prioritization. Surface uses 6.5 A residue selection, with front-facing atoms removed from display copy. No measured affinity or enrichment validation.'
(o/'summary.json').write_text(json.dumps(s,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf8')
with zipfile.ZipFile(o/'audit.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
 for fn in ['jobs.jsonl','projection.json','scene.json','eph_features_table.csv','raw.smi','sel_pv.maegz','kept.maegz','lib.maegz','chem.sdf','aligned.sdf','hit.sdf','crystal.sdf','rec.pdb','lid.png','pharmacophore.png','whole.png','contacts.png','cavity.png']:
  z.write(fn)
 for glob in ['*.in','*.log','*.stdout','*_alignment.json','*skip.csv']:
  for p in P('.').glob(glob):z.write(p)
def pic(i):return f'![{f[i].stem}]({f[i].name})'
def median(key):return statistics.median(r[key] for r in R if r[key]!=None)
spbest=min(R,key=lambda r:r['SP'] if r['SP']!=None else float('inf'))
md=f"""# {target} 双路线虚拟筛选 | {' → '.join(map(str,ns))}

**共识首位为 {H['name']}**，SP 得分 {H['SP']:.3f}，Prime ΔG Bind {H['MMGBSA']:.3f} kcal/mol。 在 {S[-1]['scored']} 个通过两条路线交叉条件的分子中，其 SP、Prime MM-GBSA、Phase 和三维形状名次依次为 {H['rank_SP']}、{H['rank_MMGBSA']}、{H['rank_Phase']}、{H['rank_Shape']}，平均名次 {H['mean_rank']:.2f}。SP 单项最优为 {spbest['name']}（{spbest['SP']:.3f}）。候选顺序受库组成和权重影响，不能推断实测亲和力或生物活性。

{pic(6)}

[下载总图 PDF]({f[6].stem}.pdf) · [可编辑 SVG]({f[6].stem}.svg) · [PyMOL 四场景会话](virtual_screening_cns.pse)

## 五级筛选

| 阶段 | 进入 | 有效或合格 | 留下 | 本轮淘汰 | 留存集合中位数 | 留存范围 |
|---|---:|---:|---:|---:|---:|---:|
"""
for r in S:
 md+=f"| {dict(LigPrep='LigPrep · 分子量 (Da)',HTVS='Glide HTVS',SP='Glide SP',MMGBSA='Prime MM-GBSA',Consensus='共识 · Phase')[r['stage']]} | {r['entered']} | {r['scored']} | {r['retained']} | {r['eliminated_pct']:.2f}% | {r['median']:.3f} | {r['minimum']:.3f} 至 {r['maximum']:.3f} |\n"
md+=f"""
{pic(0)}

1. 初始库按结构与名称去重。LigPrep 执行中和（-i 1）、每个名称取首个结构，未遍历全部质子化态和异构体。用薛定谔随附的 RDKit 对输入 SMILES 计算平均分子量，取 {s['screen_window'][0]:g}–{s['screen_window'][1]:g} Da 的片段窗口。这个范围针对本演示的小口袋，不能当作通用类药性标准。完整过滤记录见 [逐分子过滤表](00_library_filter.csv)。
2. HTVS 有 {ns[1]-S[1]['scored']} 个未出姿势{'，见 [跳过记录](07_htvs_unplaced.csv)' if (o/'07_htvs_unplaced.csv').exists() else ''}。HTVS、SP 和 Prime 各自在有分数者中按升序保留前半，向上取整。SP 每个分子取一个姿势。Prime 以局部最小化后的 ΔG Bind（kcal/mol）重排。表中末级统计的是入选三者的 Phase 分数。
3. 形状和 Phase 在 {ns[1]} 个分子上独立计算，{nph} 个匹配全部 {len(s['features'])} 个位点。取 Prime 前 {ns[4]} 名中同时有 Shape 和全位点 Phase 的分子，分别按 SP、Prime 升序和 Phase、Shape 降序等权平均名次。并列依次比较 Prime 与名称。PharmShape 单列，避免重复计权。
4. 左图宽度示意阶段顺序。右上每个点是一个有效分数，箱体表示四分位距，横向须线延伸到 1.5 倍四分位距以内的最远值，点仅纵向错开。全部 HTVS、全部 SP 与三强 SP 的中位数分别为 {median('HTVS'):.3f}、{median('SP'):.3f}、{statistics.median(r['SP'] for r in T):.3f}。各组有样本重叠且评分方法不同，未检验统计显著性。右下以 SP 和 Shape 的中位数划分象限，暖色为较低 SP 与较高 Shape 的交集。灰点未进 Prime，描边为三强，象限仅作对照。

## 三个优先候选

|排名|分子|HTVS|SP|Prime (kcal/mol)|Phase|Shape|PharmShape|平均名次|
|---:|---|---:|---:|---:|---:|---:|---:|---:|
"""
for r in T:md+=f"|{r['rank']}|{r['name']}|"+'|'.join(f"{r[k]:.3f}" for k in ['HTVS','SP','MMGBSA','Phase','Shape','PharmShape','mean_rank'])+'|\n'
md+=f"""
## 电子药效团与形状

{pic(2)}

共晶参照 {ref} 独立进行 Glide XP 重对接，得分 {s['xp_score']:.3f}。在受体坐标系中按重原子名对应、无额外拟合的 RMSD 为 {s['xp_rmsd']:.3f} Å。XP 只用于生成查询描述符，各版本对 XP 的支持以本次运行日志为准。灰色细棒和淡色表面来自共晶坐标，蓝色球棍采用 Phase 对齐构象，橙色复合物使用 SP 姿势。形状路线另存常规和药效特征两套坐标。

|位点|XP 贡献分值|X (Å)|Y (Å)|Z (Å)|来源|
|---|---:|---:|---:|---:|---|
"""
for r in s['features']:md+='|{Feature_label}|{Score}|{X}|{Y}|{Z}|{source}|\n'.format(**r)
md+=f"""
特征中心来自假说 CT 伪原子，矢量和分值读取自 s_phasehypo_SitesWithProj，与原生特征表交叉核对。原生假说未列独立 r_psp_Emol 字段。箭头只表示投影方向，球大小作示意，位点贡献不可相加当作结合自由能。

## 首位分子的 SP 姿势

{pic(3)}

{pic(4)}

Schrödinger 氢键几何判定的供体与受体重原子间距为 {'、'.join(f"{h['chain']} 链 {h['res']} {h['atom']} 与配体原子 {h['lig_index']} 相距 {h['distance']:.2f} Å" for h in s['hbonds'])}。其他标注为邻近侧链，4 Å 内最近重原子见 [接触表](05_top1_contacts.csv)。芳香残基邻近本身不足以证明 π 堆积。

{pic(5)}

口袋取距配体 6.5 Å 内的整残基。为露出埋藏的配体，在显示副本上剖去视线前方原子后绘制表面。褐色为疏水残基，蓝色为极性或带电残基，灰色为其他残基。颜色按残基类别划分，未计算静电势。局部只画部分侧链，绘图时多占位取主构象 A。原始网格与对接输出保持原样。

{pic(1)}

## 复核入口

[结构路线全表](01_funnel_screening_all_stages.csv) · [配体路线全表](02_shape_and_pharmacophore_scores.csv) · [共识排名](03_eligible_rankings.csv) · [Prime 原始分项](04_mmgbsa_energy_terms.csv) · [原始日志与绘图输入](audit.zip)

空白代表未评分或未匹配。全部 {len(s['jobs'])} 个薛定谔作业返回码均为 0，结构与配体路线有并行时段。会话包含 pharmacophore、whole、contacts、cavity 四景。PNG 总图为 600 dpi，PDF 和 SVG 保留矢量图表与文字，PyMOL 和原版 LID 使用栅格嵌图。
"""
(o/'结果汇总.md').write_text(md,encoding='utf8')
