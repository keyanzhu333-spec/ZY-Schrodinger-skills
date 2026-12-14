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

arg('--receptor',type=P,required=True)
arg('--ligand',type=P,required=True)
arg('--receptor-chains',default='A')
arg('--ligand-chains',default='A')
arg('--rotations',type=int,default=1000)
arg('--poses',type=int,default=10)
arg('--constraints',type=P)
arg('--coeffs',type=P,help='Optional PIPER weight file')
arg('--attract-receptor',help='Receptor ASL')
arg('--repel-receptor',help='Receptor ASL')
arg('--antibody',action='store_true')
start()
if not a.resume:
 rc=a.receptor_chains.split(',')
 lc=a.ligand_chains.split(',')
 new=[]
 for chain in lc:
  new.append(chain if chain not in rc+new else next(x for x in 'ABCDEFGHIJKLMNOPQRSTUVWXYZ' if x not in rc+lc+new))
 def stage(src,dst,mapping):
  lines=[]
  for line in src.read_text('ascii',errors='replace').splitlines():
   if line.startswith('ATOM  ') and (line[21].strip() or '_') in mapping:
    chain=mapping[line[21].strip() or '_']
    lines.append(line[:21]+chain.replace('_',' ')+line[22:72].ljust(50)+'    '+line[76:])
  if not lines:raise ValueError('No protein atoms for selected chain')
  P(dst).write_text('\n'.join(lines)+'\nEND\n')
 stage(a.receptor,'r.pdb',dict(zip(rc,rc)))
 stage(a.ligand,'l.pdb',dict(zip(lc,new)))
 a.ligand_chains=','.join(new)
 meta['ligand_chain_map']=dict(zip(lc,new))
 flags=['-antibody'] if a.antibody else []
 if a.coeffs:
  shutil.copy(a.coeffs,'weights.prm')
  flags+=['-coeffs_prm','weights.prm']
 if a.attract_receptor or a.repel_receptor:
  if a.constraints:p.error('Use either a constraints file or ASL flags')
  masks=[]
  if a.attract_receptor:masks.append(dict(constraint_type='attraction',asl=a.attract_receptor,protein_type='receptor',attraction=2.0))
  if a.repel_receptor:masks.append(dict(constraint_type='repulsion',asl=a.repel_receptor,protein_type='receptor'))
  P('constraints.json').write_text(json.dumps(masks))
  flags+=['-constraints_file','constraints.json']
 if a.constraints:
  shutil.copy(a.constraints,'constraints.json')
  flags+=['-constraints_file','constraints.json']
 run('run.exe',_env.component(root, 'psp', 'piper.py'),'-JOBNAME','pp','-receptor','r.pdb','-receptor_chains',a.receptor_chains,'-ligand','l.pdb','-ligand_chains',a.ligand_chains,'-rotations',a.rotations,'-poses',a.poses,'-refinement_protocol','none','-OMPI',1,*flags)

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
from pp_contacts import contact,cols
cts=read('pp-out.maegz')
pop='i_bioluminate_PIPER_Cluster_Size'
ene='r_bioluminate_PIPER_pose_energy'
cts.sort(key=lambda t:-t.property[pop])
rank=[];allrows=[];allpairs=[]
for i,t in enumerate(cts,1):
 props=t.property
 chains=list(dict.fromkeys(x.chain for x in t.atom))
 ri=[x.replace('_',' ') for x in meta['options']['receptor_chains'].split(',')]
 li=[x.replace('_',' ') for x in meta['ligand_chain_map'].values()]
 if set(chains)!=set(ri+li):raise ValueError('Unexpected chain labels in PIPER result')
 r,l=[t.extract([x.index for x in t.atom if (x.chain in ri)==side]) for side in [True,False]]
 if not any(x.element=='H' for x in t.atom):
  from schrodinger.structutils import build
  for obj in [r,l]:build.add_hydrogens(obj)
 rows,pairs=contact(i,r,l)
 allrows+=rows;allpairs+=pairs
 rank.append(dict(cluster_rank=i,population=props[pop],energy=props[ene],energy_rank=1+sum(x.property[ene]<props[ene] for x in cts),potential=props.get('r_bioluminate_PIPER_pose_score'),model=props.get('i_bioluminate_PIPER_Model_Number'),receptor_chains=','.join(ri),ligand_chains=','.join(li),shortest_A=min((x["min_A"] for x in pairs),default=None),clash_pairs=sum(x["min_A"]<2 for x in pairs),residue_pairs=len(pairs),heavy_pairs=sum(x['heavy_pairs'] for x in pairs),hydrophobic_pairs=sum(x['hydro_pairs']>0 for x in pairs),hbonds=sum(x['kind']=='氢键' for x in rows),salt_atoms=sum(x['kind']=='盐桥候选' for x in rows),pi_contacts=sum('π' in x['kind'] for x in rows)))
export(cts,'piper_top_clusters','piper_cluster1_complex')
top=[x for x in allpairs if x['rank']==1]
hb=[x for x in allrows if x['rank']==1 and x['kind'] in ['盐桥候选','氢键']]
table('top1_interface_hbonds_saltbridges',hb,cols)
table('top1_interface_residue_pairs',top,['rank','receptor','ligand','min_A','atom1','atom2','heavy_pairs','hydro_pairs'])
table('piper_clusters_ranking',rank)
table('all_cluster_interactions',allrows,cols)
table('all_cluster_residue_pairs',allpairs)
f,ax=plt.subplots(figsize=(9,5))
for x in rank:
 i=x['cluster_rank'];pt=(x['energy'],x['population'])
 ax.scatter(*pt,s=135,color=red if i==1 else green)
 ax.annotate(str(i),pt,xytext=(6,6),textcoords='offset points')
ax.margins(.16)
ax.set(xlabel='PIPER 综合能量分数（越低越优）',ylabel='团簇成员数',title='构象富集与综合能量   /   数字为富集排名')
ax.grid(alpha=.15)
fig('piper_cluster_population_vs_energy')
best=min(rank,key=lambda x:x['energy'])
picks=list(dict.fromkeys([x['cluster_rank'] for x in rank[:3]]+[best['cluster_rank']]))
f,axes=plt.subplots(2,2,figsize=(14,11),layout='constrained')
import matplotlib.colors as colors
cm=plt.get_cmap('YlGnBu_r').copy()
cm.set_under('#ad3c2c')
for ax in axes.flat:ax.axis('off')
for ax,n in zip(axes.flat,picks):
 ax.axis('on')
 subset=[x for x in allpairs if x['rank']==n]
 if not subset:
  ax.text(.1,.5,f'团簇 {n} 无接触')
  continue
 xs,ys=[list(dict.fromkeys(x[k] for x in subset))[:14] for k in ('ligand','receptor')]
 z=np.full((len(ys),len(xs)),np.nan)
 for x in subset:
  if x['ligand'] in xs and x['receptor'] in ys:z[ys.index(x['receptor']),xs.index(x['ligand'])]=x['min_A']
 ax.set_facecolor('#edf2f5')
 im=ax.imshow(z,vmin=2,vmax=4.5,cmap=cm,aspect='auto')
 for (j,k),d in np.ndenumerate(z):
  if np.isfinite(d):ax.text(k,j,f'{d:.2f}',ha='center',va='center',color='white' if d<3.2 else '#19354c',fontsize=10)
 ax.set_xticks(range(len(xs)),xs,rotation=35,ha='right')
 ax.set_yticks(range(len(ys)),ys)
 ax.set_title(f"团簇 {n}   /   {rank[n-1]['population']} 个成员"+('   ·   能量最低' if best['cluster_rank']==n else ''))
f.suptitle('最近重原子距离（Å）    /    灰格无接触，红格为小于 2 Å 的碰撞警示',fontsize=17)
f.colorbar(im,ax=axes.ravel().tolist(),shrink=.65,label='Å',extend='min')
fig('top1_interface_contact_heatmap')
report=f"""# PIPER 蛋白对接与界面分析

{P(meta['options']['receptor']).name} × {P(meta['options']['ligand']).name}，{meta['options']['rotations']} 个旋转，刚体采样，无界面精修。第一团簇含 {rank[0]['population']} 个成员，综合能量排名第 {rank[0]['energy_rank']}。富集度受采样和聚类影响，不能换算为结合概率。该组合仅用于流程测试。

![团簇分布](piper_cluster_population_vs_energy.png)

## 按团簇大小排序

综合能量越低越好。potential 是统计势。默认权重仅输出一套综合能量，未另跑静电、疏水重加权。
"""+md(rank,['cluster_rank','population','energy','energy_rank','potential','shortest_A','clash_pairs','residue_pairs','heavy_pairs','hydrophobic_pairs','hbonds','salt_atoms','pi_contacts'],['排名','成员','能量','能量排名','统计势','最近 Å','<2 Å 对','残基对','重原子对','疏水残基对','氢键','盐桥原子对','π 接触'])
report+="""
## 前三团簇定向作用

氢键由 Schrödinger 判定，列出供体至受体重原子距离。盐桥候选为 Lys/Arg 正电氮与 Asp/Glu 负电氧相距 ≤4 Å。π-π 使用软件环心判据，阳离子-π 候选取正电氮距芳环中心 ≤6 Å、侧向偏移 ≤2 Å。均为几何筛查，距离以 Å 计。
"""
for i in range(1,min(4,len(rank)+1)):
 report+=f'\n### 团簇 {i}\n'+md([x for x in allrows if x['rank']==i and not x['kind'].startswith('疏水')])
report+="""
## 第一团簇完整界面

跨链重原子距离 <4.5 Å，每个残基对保留最近原子。hydro_pairs 为疏水残基侧链碳间 ≤4 Å 的原子对数。该计数不能替代埋藏表面积。热图每侧最多显示最近的 14 个残基，其余见表。

![界面](top1_interface_contact_heatmap.png)
"""+md(top)
report+=f'''
## 如何选出值得复核的构象

受体链 {rank[0]['receptor_chains']}，配体链 {rank[0]['ligand_chains']}。按输入链映射识别两侧。原始刚体输出若不含氢，在分析副本补氢后计算氢键。第一团簇有 {rank[0]['residue_pairs']} 对接触残基，其中疏水残基对 {rank[0]['hydrophobic_pairs']} 对，盐桥原子对 {rank[0]['salt_atoms']} 对，π 接触 {rank[0]['pi_contacts']} 个。

第 {best['cluster_rank']} 团簇综合能量最低（{best['energy']}），最短重原子距离 {show(best['shortest_A'])} Å，有 {best['clash_pairs']} 对残基间距小于 2 Å。存在这类碰撞时应优先复查几何并精修。当前采样仅供模型筛查，不能凭分数或富集度确认界面。全部团簇明细见 all_cluster_residue_pairs.csv 和 all_cluster_interactions.csv。
'''
finish(report,clusters=rank,interactions=allrows,residue_pairs=allpairs)
