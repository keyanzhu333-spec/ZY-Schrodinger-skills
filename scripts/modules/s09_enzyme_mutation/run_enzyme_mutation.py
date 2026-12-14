import sys as _sys
from pathlib import Path as _Path
_module_dir = _Path(__file__).resolve().parent
_sys.path[:0] = [str(_module_dir), str(_module_dir.parents[1])]
import common_env as _env

from core import *
a=start('scan disulfide')
s=next(st.StructureReader(str(a.input)))
if a.cmd=='scan':
 lines=[x.strip().rsplit(':',1) for x in a.mutations.split(';')]
 P('sites.txt').write_text(''.join(f'{r} {m}\n' for r,m in lines))
 if not a.reuse:
  s.write('input.maegz')
  cmd=[_env.program(S, 'run'),'residue_scanning_backend.py','input.maegz','-res_file','sites.txt','-JOBNAME','variant','-refine_mut','prime_residue','-calc','sasa_total','-HOST','localhost:1','-NJOBS','1','-WAIT']
  if evaluate_asl(s,a.ligand):cmd.extend(['-ligand_asl',a.ligand])
  if call('scan_log',*cmd):raise SystemExit(1)

if a.cmd=='disulfide':
 from scipy.spatial.distance import cdist
 from schrodinger.structutils import build
 from schrodinger.forcefield.minimizer import minimize_structure
 from schrodinger.application.prime.packages.mutation import prime_runner as pr
 from itertools import combinations
 lig=evaluate_asl(s,a.ligand)
 xyz=[s.atom[i].xyz for i in lig if s.atom[i].atomic_number>1]
 if not xyz:raise ValueError('Provide ligand ASL for pocket exclusion')
 items=[];audit=[];pairs=[]
 for pos,r in enumerate(s.residue):
  d={x.pdbname.strip():x.xyz for x in r.atom if x.atomic_number>1}
  if 'CB' in d and 'CA' in d:items.append((pos,r.chain,r.resnum,r.pdbres.strip(),d['CA'],d['CB'],cdist(list(d.values()),xyz).min()))
 for (i,c,n,u,x,y,z),(j,C,m,v,X,Y,Z) in combinations(items,2):
  ca,cb=np.linalg.norm(np.subtract(x,X)),np.linalg.norm(np.subtract(y,Y))
  if c!=C or j-i<10 or not (4<=ca<=7 and 3.4<=cb<=4.8):continue
  reason='Cys' if 'CYS' in (u,v) else 'pocket' if min(z,Z)<=6 else 'pass'
  rec=dict(pair=f'{c}:{u}{n}-{v}{m}',chain=c,n=n,m=m,gap=j-i,CA_A=ca,CB_A=cb,pocket_A=min(z,Z),filter=reason);audit.append(rec)
  if reason=='pass':pairs.append(rec)
 table('03_geometry_audit',audit)
 if not pairs:save({'candidates':[],'audit':audit},'# 二硫键初筛\n\n没有满足全部几何筛选条件的位点。')
 if not a.reuse and pairs:
  s.deleteAtoms(lig);models=[]
  def idx(t,r,k):return next(x.index for x in t.atom if x.chain==r[0] and x.resnum==r[1] and x.pdbname.strip()==k)
  for rec in [None]+pairs:
   t=s.copy()
   if rec:
    rs=[(rec['chain'],rec[k]) for k in ['n','m']]
    for r in rs:build.mutate(t,idx(t,r,'CA'),'CYS')
    t.deleteAtoms([h.index for r in rs for h in t.atom[idx(t,r,'SG')].bonded_atoms if h.atomic_number==1])
    t.addBond(*(idx(t,r,'SG') for r in rs),1);t.title=rec['pair']
   print('Minimizing',t.title,flush=True)
   from schrodinger.forcefield.ffld_options import MinimizationOptions
   minimize_structure(t,MinimizationOptions(max_step=a.max_steps));models.append(t)
   t.write('relaxed_%03d.maegz'%len(models))
   if rec:
    x,y=[idx(t,r,'SG') for r in rs]
    rec.update(SS_A=t.measure(x,y),chi3_deg=t.measure(idx(t,rs[0],'CB'),x,y,idx(t,rs[1],'CB')))
    rec['deviation_deg']=abs(abs(rec['chi3_deg'])-90)
  with st.StructureWriter('modeled.maegz') as out:
   for t in models:out.append(t)
  P('model_geometry.json').write_text(json.dumps(pairs,default=float))
  scored=pr.compute_energies(models,{})
  assert len(scored)==len(models)
  key='r_psp_Prime_Stability'
  with st.StructureWriter('crosslinked.maegz') as out:
   for rec,t in zip(pairs,scored[1:]):
    assert rec['pair']==t.title
    rec.update(Prime_stability=t.property[key],WT_stability=scored[0].property[key],delta_stability=t.property[key]-scored[0].property[key]);out.append(t)
  table('02_disulfide_engineering_candidates',sorted(pairs,key=lambda x:x['delta_stability']))
if a.cmd=='scan':
 rows=readcsv(next(P('.').glob('*-results.csv')))
 D='delta Stability';A='delta Affinity'
 for r in rows:
  r['quadrant']='仅稳定性' if A not in r else ('既稳又强' if r[A]<0 else '提稳定降亲和') if r[D]<0 else ('提亲和降稳定' if r[A]<0 else '双降淘汰') if A in r else '仅稳定性'
 rows.sort(key=lambda r:(r[D]>=0,r.get(A,0)>=0,r[D]))
 table('01_mutation_ddg_stability_affinity',rows)
 mods={t.property['s_bioluminate_Mutations']:t for t in st.StructureReader(str(next(P('.').glob('*-out.maegz'))))}
 with st.StructureWriter('mutants_refined.maegz') as out:
  for r in rows:out.append(mods[r['Mutations']])
 mods[rows[0]['Mutations']].write('best_mutant_complex.pdb')
 save({'method':'BioLuminate prime_residue','scan':rows},'# 单点突变扫描\n\n优先选择稳定性与亲和力评分同时降低的突变，再按稳定性变化排序。分数为模型预测，单位 kcal/mol。SASA 变化单位为 Å²。参考和突变体均按位点独立精修。负值有利，不能直接换算为熔点、实验结合常数或催化活性。\n\n'+md(rows,['Mutations',D,A,'delta SASA (total)','quadrant'])+'\n完整分项见 01 表。图中只显示部分亲和力项，正负值分开堆叠。\n')
 if A in rows[0]:
  fig,x,y=graph('单点突变   /   Prime 评分变化与亲和力分解')
  names=[r['Mutations'].replace('A:','').replace('->','→') for r in rows]
  x.axvline(0,color='#7a94a4');x.axhline(0,color='#7a94a4')
  for j,r in enumerate(rows):
   x.scatter(r[D],r[A],s=95,color='#008b80' if r[D]<0 else '#e77443')
   x.annotate(names[j],(r[D],r[A]),xytext=(0,10 if j%2==0 or r[A]<0 else -18),textcoords='offset points',ha='center',fontsize=9)
  x.margins(.21,.21);x.set(xlabel='ΔStability (kcal/mol)',ylabel='ΔAffinity (kcal/mol)',title='左下象限为双改善候选')
  pos=np.zeros(len(rows));neg=pos.copy()
  for k,color in zip(['Coulomb','Solv GB','vdW','Lipo','Hbond'],['#24537c','#0e988b','#f4af54','#c65a48','#8468ad']):
   v=np.array([r[A+' '+k] for r in rows]);y.barh(names,v,left=np.where(v>0,pos,neg),label=k,color=color,height=.6);pos+=v.clip(0);neg+=v.clip(max=0)
  y.axvline(0,color='#7a94a4');y.legend(ncol=3,loc='upper center',bbox_to_anchor=(.5,-.12),frameon=False);y.set(title='结合评分分项变化',xlabel='kcal/mol')
  render(fig,'01_突变亲和力与热稳定性四象限图')
if a.cmd=='disulfide' and pairs:
 rows=readcsv('02_disulfide_engineering_candidates.csv')
 good=[r for r in rows if 1.9<=r['SS_A']<=2.2 and r['deviation_deg']<=30]
 best=(good or rows)[0]
 t=next(t for t in st.StructureReader('crosslinked.maegz') if t.title==best['pair']);t.write('best_disulfide_mutant.pdb')
 save({'method':'OPLS minimization + Prime Stability','candidates':rows,'geometric_pass':len(good)},'# 双 Cys 交联候选\n\n筛选同链、序列间隔 ≥10、Cα 距离 4–7 Å、Cβ 距离 3.4–4.8 Å 的位点，去掉已有 Cys 和距配体 ≤6 Å 的残基。缺少 Cβ 的残基不参与。单一初始构象建模，删除巯基氢并连接 S–S，去配体后对野生型和所有模型做相同全结构最小化，再比较 Prime Stability 分数。此差值与单点扫描的参考状态不同，不合并排序。χ3 与 ±90° 的偏离为几何指标，不是应变能。\n\n'+f'几何复核条件为 S–S 1.9–2.2 Å 且偏离 ≤30°，{len(good)} 对通过。导出 {best["pair"]} 供检查。仅考虑几何通过且评分降低的候选，仍需排查局部构象和实验验证，不能据此认定耐热性提高。\n\n'+md(rows,['pair','CA_A','CB_A','pocket_A','SS_A','chi3_deg','deviation_deg','delta_stability']))
 fig,x,y=graph('工程化二硫键   /   初筛几何与交联模型复核')
 names=[str(int(r['n']))+'–'+str(int(r['m'])) for r in rows]
 for j,r in enumerate(rows):
  x.scatter(r['CA_A'],r['CB_A'],s=75,color='#137f87');x.annotate(names[j],(r['CA_A'],r['CB_A']),xytext=(5,5),textcoords='offset points',fontsize=9)
 x.set(xlabel='Cα–Cα (Å)',ylabel='Cβ–Cβ (Å)',xlim=(4,7.2),ylim=(3.35,4.95),title='原结构中的候选距离')
 bars=y.barh(names,[r['delta_stability'] for r in rows],color=['#087e76' if r in good else '#b0bec9' for r in rows]);y.invert_yaxis();y.bar_label(bars,fmt='%.1f',padding=4);y.margins(x=.18);y.set(title='绿色表示交联后几何通过',xlabel='Prime Stability 相对野生型变化 (kcal/mol)')
 render(fig,'02_二硫键候选位点几何与稳定性评分图')
