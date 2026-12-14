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
# Render from an existing result folder or append figures to the normal report.
sys.path.insert(0,str(P(__file__).resolve().parent))
from render_cns_3d import render as render_cns
if '--cns-only' in sys.argv:
    parser=argparse.ArgumentParser(description=_env.TARGET + ' · ' + 'Rebuild the CNS figures using an archived result directory')
    parser.add_argument('--cns-only',type=P,required=True)
    render_cns(parser.parse_args().cns_only,'covdock')
    sys.exit(0)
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
arg('--ligand',required=True,help='File or smiles:...')
arg('--residue',required=True)
arg('--reaction',default='Michael Addition')
arg('--mode',choices=['leadopt','enrichment','score','attach'],default='enrichment')
arg('--prepared',action='store_true')
arg('--poses',type=int,default=5)
start()
if not a.resume:
 shutil.copy(a.receptor,'rec'+a.receptor.suffix)
 if a.prepared:
  if a.receptor.suffix.lower()!='.mae':read('rec'+a.receptor.suffix)[0].write('rec.mae')
 else:run('utilities/prepwizard.exe','-propka_pH',7.4,'-watdist',0,'-rmsd',0.3,'rec'+a.receptor.suffix,'recprep.maegz')
 if not a.prepared:read('recprep.maegz')[0].write('rec.mae')
 if a.ligand.startswith('smiles:'):
  P('in.smi').write_text(a.ligand[7:]+' probe\n')
  inp=['-ismi','in.smi']
 else:
  f=P(meta['source'])
  shutil.copy(f,'in'+f.suffix)
  if f.suffix.lower() in ('.smi','.smiles'):inp=['-ismi','in'+f.suffix]
  else:
   with st.StructureWriter('inlig.mae') as wr:
    for l in read('in'+f.suffix):wr.append(l)
   inp=['-imae','inlig.mae']
 run('ligprep.exe',*inp,'-omae','lig.maegz','-epik','-ph',7,'-pht',2)
 rx='REACTION_TYPE '+a.reaction.replace('_',' ')
 if a.reaction.endswith('.cdock'):
  shutil.copy(meta['custom'],'rx.cdock')
  rx='REACTION_FILE rx.cdock'
 P('cd.inp').write_text(f'REC_FILE rec.mae\nLIG_FILE lig.maegz\nATTACHMENT_RESIDUE {a.residue}\n{rx}\nMODE {a.mode}\nNPOSES {a.poses}\nAFFINITY\n')
 run('covalent_docking.exe','cd.inp','-NJOBS',1)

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
from scipy.spatial import cKDTree
from schrodinger.structutils.interactions import hbond,pi
def res(x):return f'{x.chain.strip() or chr(95)}:{x.pdbres.strip()}{x.resnum}{x.inscode.strip()}'
def nm(x):return res(x)+'.'+(x.pdbname.strip() or x.element+str(x.index))
def dist(x,y):return float(np.linalg.norm(np.array(x)-y))
def pos(x):return (x.pdbres.strip(),x.pdbname.strip()) in [('ARG','NE'),('ARG','NH1'),('ARG','NH2'),('LYS','NZ')]
def neg(x):return (x.pdbres.strip(),x.pdbname.strip()) in [('ASP','OD1'),('ASP','OD2'),('GLU','OE1'),('GLU','OE2')]
def hyd(x):return x.element=='C' and x.pdbname.strip() not in ('C','CA') and x.pdbres.strip() in 'ILE LEU VAL MET PRO ALA PHE TYR TRP'.split()
cols=['rank','kind','atom1','atom2','distance_A']
def contact(i,r,l,cov=False):
 rows=[];pairs={}
 def add(kind,u,v,d):rows.append(dict(zip(cols,[i,kind,u,v,round(float(d),4)])))
 ra,la=([x for x in t.atom if x.element!='H'] for t in [r,l])
 tree=cKDTree([x.xyz for x in la])
 for u in ra:
  for j in tree.query_ball_point(u.xyz,4.5):
   v=la[j];d=dist(u.xyz,v.xyz)
   if d>=4.5:continue
   if (pos(u) and neg(v) or pos(v) and neg(u)) and d<=4:add('盐桥候选',nm(u),nm(v),d)
   key=(res(u),res(v))
   pair=pairs.setdefault(key,dict(rank=i,receptor=key[0],ligand=key[1],min_A=99,atom1='',atom2='',heavy_pairs=0,hydro_pairs=0))
   pair['heavy_pairs']+=1
   if d<pair['min_A']:pair.update(min_A=round(d,4),atom1=nm(u),atom2=nm(v))
   if d<=4 and hyd(u) and (hyd(v) if not cov else v.element=='C'):
    pair['hydro_pairs']+=1
    add('疏水接触候选',nm(u),nm(v),d)
 for h,x in hbond.get_hydrogen_bonds(r,st2=l):
  donor=next(iter(h.bonded_atoms))
  add('氢键',nm(donor),nm(x),dist(donor.xyz,x.xyz))
 for q in pi.find_pi_pi_interactions(r,l):
  add('π-π',res(r.atom[q.ring1.atoms[0]]),res(l.atom[q.ring2.atoms[0]]),dist(q.ring1.xyz,q.ring2.xyz))
 for t,z in [(r,l),(l,r)]:
  for raw in pi.gather_rings(t):
   ring=pi._get_centroid_from_cpp_structure_ring(raw)
   atom=t.atom[ring.atoms[0]]
   if atom.pdbres.strip() not in ['PHE','TYR','TRP','HIS']:continue
   xyz=np.array([t.atom[j].xyz for j in ring.atoms])
   normal=np.linalg.svd(xyz-xyz.mean(axis=0))[2][-1]
   for x in z.atom:
    if not pos(x):continue
    diff=x.xyz-xyz.mean(axis=0)
    if np.linalg.norm(diff)<=6 and np.linalg.norm(np.cross(diff,normal))<=2:add('阳离子-π候选',res(atom),nm(x),np.linalg.norm(diff))
 return rows,sorted(pairs.values(),key=lambda x:x['min_A'])

from schrodinger.structutils import analyze
def split(t):
 ids=set(analyze.evaluate_asl(t,'fillres atom.i_cdock_ligand_atom 1'))
 if not ids:raise ValueError('Missing CovDock ligand flag')
 return t.extract([x.index for x in t.atom if x.index not in ids]),t.extract(sorted(ids)),ids
key='r_cdock_cdock_affinity'
cts=read('cd-out.maegz')
if not cts:raise ValueError('No covalent poses')
order=sorted(enumerate(cts,1),key=lambda e:e[1].property.get(key,1e6))
cts=[t for _,t in order]
poses=[];details=[]
for i,(src,t) in enumerate(order,1):
 r,l,ids=split(t)
 links=[(u,v) for u in t.atom if u.index not in ids for v in u.bonded_atoms if v.index in ids]
 if len(links)!=1:raise ValueError('Expected one covalent bond to ligand')
 u,v=links[0]
 if f'{u.chain.strip()}:{u.resnum}{u.inscode.strip()}'!=meta['options']['residue']:raise ValueError('Wrong residue')
 d=dist(u.xyz,v.xyz)
 rows,pairs=contact(i,r,l,True)
 rows=[x for x in rows if not any(x[k].startswith(res(u)+'.') for k in ('atom1','atom2'))]
 details.append(dict(zip(cols,[i,'共价键',nm(u),nm(v),d])))
 details+=rows
 q=t.property
 poses.append(dict(rank=i,source_pose=src,cdock_affinity=q.get(key),glide_gscore=q.get('r_i_score_glide_gscore'),sample_gscore=q.get('r_i_sample_glide_gscore'),prime_energy=q.get('r_psp_Prime_Energy'),protein_atom=nm(u),ligand_atom=nm(v),protein_index=u.index,ligand_index=v.index,bond_A=d,hbonds=sum(x['kind']=='氢键' for x in rows),hydrophobic_residues=', '.join(sorted(set(x['atom1'].split('.')[0] for x in rows if x['kind'].startswith('疏水'))))))
export(cts,'covdock_poses','covdock_top1_complex')
table('covdock_poses',poses)
table('covalent_and_noncovalent_contacts',details)
f,ax=plt.subplots(figsize=(10,5))
for j,(k,label,color) in enumerate(zip(['cdock_affinity','glide_gscore','sample_gscore'],['CovDock affinity','Glide 终评分','Glide 初采样'],[blue,green,red])):
 xx=np.arange(len(poses))
 bars=ax.bar(xx+.26*(j-1),[np.nan if r[k] is None else r[k] for r in poses],.25,label=label,color=color)
 if len(poses)<=6:ax.bar_label(bars,fmt='%.2f',padding=3,fontsize=9)
ax.set_xticks(xx,[f'#{i+1}' for i in xx])
ax.margins(y=.2)
ax.legend(ncol=3,loc='lower center',frameon=False)
ax.set(title='共价姿势的打分对比   /   按 CovDock affinity 升序排列',ylabel='模型分数')
fig('covdock_affinity_scores')
best=poses[0]
report=f"""# CovDock 共价对接

{P(meta['options']['receptor']).name} 与 {meta['options']['ligand']}，反应模板 {meta['options']['reaction']}，模式 {meta['options']['mode']}。这是指定反应位点的计算示范，未验证天然反应性或抑制活性。

在全部 {len(poses)} 个产物的原生键表中核实跨分子键。排名第一的姿势来自输出第 {best['source_pose']} 条，**{best['protein_atom']} 与 {best['ligand_atom']} 相连，键长 {best['bond_A']:.3f} Å**。UNK 是配体残基名。下划线代表空链，原子编号以 MAE 为准。快速模式的几何仍需精修，Prime 能量若在多姿势间相同，不应据此区分姿势。

![打分](covdock_affinity_scores.png)

## 姿势分数

CovDock affinity 取采样与重打分阶段 docking score 的均值，按较低值优先。Prime 能量单列保留软件原值，不能当成实验结合自由能。
"""+md(poses,['rank','source_pose','cdock_affinity','glide_gscore','sample_gscore','prime_energy','bond_A','hbonds','hydrophobic_residues'])
report+="""
## 第一姿势的作用明细

![离屏 LID](covdock_top1_2D_LID.png)

氢键按 Schrödinger 几何判据，距离为供受体重原子间距。疏水候选取疏水侧链碳与配体碳距离 ≤4 Å，排除成键残基的局部接触。图示与表格判据可有差异。全部姿势见 CSV。
"""+md([x for x in details if x['rank']==1])
r,l,_=split(cts[0])
import os
os.environ['QT_QPA_PLATFORM']='offscreen'
from schrodinger.Qt.QtWidgets import QApplication
app=QApplication(['lid','-platform','offscreen'])
assert app.platformName()=='offscreen'
from schrodinger import structure as st

from schrodinger.Qt.QtGui import QFontDatabase,QFont,QImage,QPainter
from schrodinger.ui import sketcher
for f in ['arial','arialbd','times','segoeui','cour','tahoma']:
 _env.qt_font(f)
app.setFont(QFont('Arial',10))
sk=sketcher.LIDSketcher()
lid=sketcher.sketcherLID(sk.getScene())
lid.setLigand(l);lid.setReceptor(r);lid.pullSaltBridges();lid.pullHBonds();lid.pullPiInteractions(True,True);lid.pullCovalentBonds(cts[0]);lid.compute()
assert sk.getQImage(1764,1580).save('lid.png')


shutil.copy('lid.png',out/'covdock_top1_2D_LID.png')
finish(report,poses=poses,contacts=details)
render_cns(out,'covdock')
