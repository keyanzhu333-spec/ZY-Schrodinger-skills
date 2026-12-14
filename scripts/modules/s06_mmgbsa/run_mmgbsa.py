import sys as _sys
from pathlib import Path as _Path
_module_dir = _Path(__file__).resolve().parent
_sys.path[:0] = [str(_module_dir), str(_module_dir.parents[1])]
import common_env as _env

import os,sys,time,shutil,json,argparse,tempfile,csv,subprocess
from pathlib import Path as P
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[k]='1'
os.environ['QT_QPA_PLATFORM']='offscreen'
from schrodinger import structure as st
root=_env.require_root()
p=argparse.ArgumentParser(description=_env.TARGET)
arg=p.add_argument
arg('--output-dir',required=True,type=P)
arg('--scratch',type=P,required=True)
arg('--resume',type=P,help='Reuse the same completed calculation directory for reporting')
def start():
 global a,out,w,meta
 a=p.parse_args()
 out=a.output_dir.resolve()
 base=a.scratch.resolve()
 if not str(base).isascii() or any(x.isspace() for x in str(base)):p.error('ASCII scratch without spaces required')
 base.mkdir(exist_ok=True,parents=True)
 w=a.resume.resolve() if a.resume else P(tempfile.mkdtemp(dir=base,prefix='job_'))
 print(w,flush=True)
 meta=json.loads((w/'job.json').read_text('utf8')) if a.resume else dict(version=_env.suite_version(_env.require_root()),options=vars(a).copy(),jobs=[])
 for k,v in vars(a).items():
  if isinstance(v,P):setattr(a,k,v.resolve())
 if not a.resume:meta['options']={k:str(v) if isinstance(v,P) else v for k,v in vars(a).items()}
 out.mkdir(exist_ok=True,parents=True)
 if not a.resume and hasattr(a,'reaction'):
  if not a.ligand.startswith('smiles:'):meta['source']=str(P(a.ligand).resolve())
  if a.reaction.endswith('.cdock'):meta['custom']=str(P(a.reaction).resolve())
 if a.resume:
  meta.pop('source',None);meta.pop('custom',None)
 os.chdir(w)
def run(exe,*args):
 cmd=[str(_env.program(root, exe)),*map(str,args),'-HOST','localhost','-WAIT']
 t=time.monotonic()
 with open('stdout%d.txt'%len(meta['jobs']),'wb') as f:r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT)
 meta['jobs'].append(dict(command=cmd,seconds=round(time.monotonic()-t,2),rc=r.returncode))
 P('job.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),'utf8')
 r.check_returncode()
def read(f):return list(st.StructureReader(str(f)))

arg('--pv',type=P)
arg('--receptor',type=P)
arg('--ligand',type=P)
arg('--flex-dist',type=float,default=0)
start()
if not a.resume:
 if a.pv:shutil.copy(a.pv,'poses_pv'+a.pv.suffix)
 else:
  if not(a.receptor and a.ligand):p.error('Supply PV or both receptor and ligand')
  with st.StructureWriter('poses_pv.maegz') as wr:
   wr.append(read(a.receptor)[0])
   for l in read(a.ligand):wr.append(l)
 rec,*ls=read(next(w.glob('poses_pv.*')))
 with st.StructureWriter('in_pv.maegz') as wr:
  wr.append(rec)
  for i,l in enumerate(ls,1):
   l.property['i_user_pose_id']=i
   wr.append(l)
 flags=['-rflexdist',a.flex_dist] if a.flex_dist else []
 run('prime_mmgbsa.exe','in_pv.maegz','-JOBNAME','mm','-out_type','COMPLEX','-csv_output','yes','-NJOBS',1,*flags)
import numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':_env.plot_font().get_name(),'axes.unicode_minus':False,'font.size':11,'axes.spines.right':False,'axes.spines.top':False,'axes.titlepad':16,'axes.titleweight':'bold','axes.labelcolor':'#284358','text.color':'#19354c'})
blue,green,red='#26548a','#138475','#cc5637'
def fig(name):
 plt.savefig(out/(name+'.png'),dpi=210,bbox_inches='tight',facecolor='white')
 plt.close()
def table(name,rows,fields=None):
 fields=fields or list(dict.fromkeys(k for row in rows for k in row))
 with (out/(name+'.csv')).open('w',newline='',encoding='utf-8-sig') as f:
  wr=csv.DictWriter(f,fieldnames=fields)
  wr.writeheader();wr.writerows(rows)
def show(v):return '—' if v is None else f'{v:.3f}' if isinstance(v,float) else str(v)
def md(rows,keys=None,names=None):
 if not rows:return '\n未检出。\n'
 keys=keys or list(rows[0])
 return '\n|'+'|'.join(names or keys)+'|\n|'+'---|'*len(keys)+'\n'+''.join('|'+'|'.join(show(r.get(k)) for k in keys)+'|\n' for r in rows)
def export(cts,allfile,best):
 with st.StructureWriter(allfile+'.maegz') as wr:
  for i in cts:wr.append(i)
 assert len(read(allfile+'.maegz'))==len(cts)
 shutil.copy(allfile+'.maegz',out)
 for ext in ['.maegz','.pdb']:
  f=best+ext
  cts[0].write(f)
  assert read(f)[0].atom_total==cts[0].atom_total
  shutil.copy(f,out)
def finish(report,**data):
 meta.update(data)
 t=sum(i['seconds'] for i in meta['jobs'])
 meta['calculation_seconds']=round(t,2)
 (out/'summary.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2,allow_nan=False),'utf8')
 (out/'结果汇总.md').write_text(report+f'\n\n## 复核信息\n\nSchrödinger {meta.get("version", "unknown")}，计算命令累计 {t:.2f} 秒，包含作业等待，不含制图。参数、文件来源及用时见 summary.json。原生结构保留属性，PDB 用于查看坐标。以上均为计算预测，不能据此确认实际结合、化学反应或实验亲和力。\n','utf8')
 print(out,t)
cts=read('mm-out.maegz')
dg='r_psp_MMGBSA_dG_Bind'
cts.sort(key=lambda x:x.property[dg])
rows=[]
parts=['Coulomb','Covalent','Hbond','Lipo','Packing','Solv_GB','vdW','SelfCont','Solv_SA']
for i,t in enumerate(cts,1):
 q=t.property;g=q.get('r_i_docking_score')
 row=dict(pose=q['i_user_pose_id'],glide_score=g,glide_rank=None if g is None else 1+sum(x.property.get('r_i_docking_score',1e10)<g for x in cts),mm_rank=i,dG_Bind=q[dg],NS=q[dg+'(NS)'],ligand_strain=q['r_psp_Lig_Strain_Energy'])
 row.update({k:q.get(dg+'_'+k) for k in parts})
 row.update({k:v for k,v in q.items() if k.startswith('r_psp_')})
 rows.append(row)
assert sorted(r['pose'] for r in rows)==list(range(1,len(read('in_pv.maegz'))))
table('mmgbsa_full_energy_decomposition',rows)
export(cts,'mmgbsa_out','mmgbsa_best_pose_complex')
top=rows[0];worst=max(rows,key=lambda r:r['ligand_strain'])
terms=sorted([k for k in parts if top[k]!=None],key=top.get)
f,(ax,bx)=plt.subplots(1,2,figsize=(14,5.7),layout='constrained')
x=np.arange(len(rows))
for j,(k,label,color) in enumerate(zip(['dG_Bind','NS','ligand_strain'],['ΔG Bind','ΔG Bind (NS)','配体张力'],[blue,green,red])):
 bars=ax.bar(x+(j-1)*.26,[r[k] for r in rows],.25,label=label,color=color)
 if len(rows)<=6:ax.bar_label(bars,fmt='%.2f',fontsize=9,rotation=90,padding=4)
ax.margins(y=.24)
ax.set_xticks(x,['P'+str(r['pose']) for r in rows])
ax.set(title='按 MM-GBSA 重排的输入姿势',ylabel='kcal/mol')
ax.legend(ncol=3,loc='lower center',frameon=False,fontsize=9)
ax.axhline(0,color='#667887',lw=.8)
bars=bx.barh(terms,[top[k] for k in terms],color=[green if top[k]<0 else red for k in terms])
bx.bar_label(bars,fmt='%.2f',padding=4)
bx.margins(x=.22);bx.invert_yaxis();bx.axvline(0,color='#667887',lw=.8)
bx.set(title=f"最佳姿势 P{top['pose']}   /   结合能分项",xlabel='kcal/mol')
fig('mmgbsa_energy_components_chart')
report=f"""# Prime MM-GBSA 重打分

输入 {meta['options']['pv'] or meta['options']['ligand']}。口袋柔性半径 {meta['options']['flex_dist']} Å（0 表示受体固定）。共 {len(rows)} 个构象，按 ΔG Bind 从低至高排序。

**P{top['pose']} 排名第一**，ΔG Bind 为 {top['dG_Bind']:.3f} kcal/mol，原 Glide 排名 {show(top['glide_rank'])}。Glide 与 MM-GBSA 的分数尺度不同，仅比较顺序。原始姿势号随结构属性传递。

![能量分项](mmgbsa_energy_components_chart.png)

## 排名和构象代价
"""+md(rows,['pose','glide_score','glide_rank','mm_rank','dG_Bind','NS','ligand_strain'],['姿势','Glide 分数','原排名','新排名','ΔG Bind','无张力 NS','配体张力'])
report+=f"""
最高配体张力出现在 P{worst['pose']}（{worst['ligand_strain']:.3f} kcal/mol），最佳姿势为 {top['ligand_strain']:.3f} kcal/mol。张力来自 Prime 的独立字段。NS 排除构象重排代价，柔性口袋下两种总分的差值还可能含受体贡献。张力较大时宜复查扭转与碰撞。

## 结合能拆解（kcal/mol）

最佳构象最负的两项为 {terms[0]} 和 {terms[1]}。负值倾向于稳定复合物，正值抵消有利贡献。Covalent 描述力场内部键合能的变化，不能据此判断形成了新键。Packing 为堆积项，Solv_GB 为极性溶剂化项。缺失项以横线表示。未显式评估完整结合熵。
"""+md(rows,['pose']+parts)
finish(report,poses=rows)
