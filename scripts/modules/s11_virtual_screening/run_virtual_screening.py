import sys as _sys
from pathlib import Path as _Path
_module_dir = _Path(__file__).resolve().parent
_sys.path[:0] = [str(_module_dir), str(_module_dir.parents[1])]
import common_env as _env

import os,sys,time,json,csv,shutil,argparse,subprocess,math
from pathlib import Path as P
os.environ.update(QT_QPA_PLATFORM='offscreen',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
from schrodinger import structure as st
root=_env.require_root()
def read(path):return list(st.StructureReader(str(path)))
def write(path,ms):
 target=P(path);path=target.name if target.is_absolute() else target
 with st.StructureWriter(str(path)) as out:
  for m in ms:out.append(m)
 if target.is_absolute():shutil.copy(path,target)
def start(args):
 global o,t
 o=P(args.out).resolve();o.mkdir(parents=True,exist_ok=True)
 w=P(args.work).resolve();w.mkdir(parents=True,exist_ok=True)
 if not str(w).isascii() or ' ' in str(w):raise ValueError('Use ASCII work path without spaces')
 if args.mode!='report' and any(w.iterdir()):raise ValueError('Use a new empty work directory')
 os.chdir(w);t=time.time()
def job(label,*args,wait=True):
 cmd=[str(_env.program(root, args[0])),*map(str,args[1:])]+(['-WAIT'] if wait else [])
 stamp=time.time()
 with open(label+'.stdout','w') as f:
  rc=subprocess.call(cmd,stdout=f,stderr=subprocess.STDOUT)
 with open('jobs.jsonl','a') as f:f.write(json.dumps(dict(cmd=cmd,rc=rc,seconds=round(time.time()-stamp,2)))+'\n')
 if rc:raise RuntimeError(label+' failed. Check '+str(P.cwd())+' and logs.')
def table(name,rows):
 with (o/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def finish(md,**data):
 data.update(invocation_seconds=round(time.time()-t,2),jobs=[json.loads(x) for x in P('jobs.jsonl').read_text().splitlines()])
 (o/'summary.json').write_text(json.dumps(data,ensure_ascii=False,indent=2,default=str,allow_nan=False),encoding='utf8')
 (o/'结果汇总.md').write_text(md,encoding='utf8')
def plot():
 import matplotlib as mpl
 mpl.use('Agg')
 from matplotlib import font_manager as fm,pyplot as plt
 mpl.rcParams.update({'font.family':_env.plot_font().get_name(),'font.size':11,'axes.unicode_minus':False,'axes.spines.right':False,'axes.spines.top':False,'axes.titlepad':14,'axes.titleweight':'bold','text.color':'#16314b','axes.edgecolor':'#afbdcb'})
 return plt
def parser(desc):
 p=argparse.ArgumentParser(description=_env.TARGET + ' · ' + desc)
 p.add_argument('--work',required=True);p.add_argument('--out',required=True)
 return p

def prep(src):
 ext=src.suffix.lower()
 if ext in ('.csv','.smi','.smiles'):
  with src.open(encoding='utf-8-sig') as f:
   if ext=='.csv':pairs=[(r['smiles'],r['name']) for r in csv.DictReader(f)]
   else:pairs=[(z[0],z[1] if len(z)>1 else 'mol'+str(i)) for i,z in enumerate((line.split() for line in f if line.strip() and not line.startswith('#')),1)]
  if len(set(n for _,n in pairs))!=len(pairs):raise ValueError('Unique names required')
  P('raw.smi').write_text(''.join(s+' '+n+'\n' for s,n in pairs),encoding='utf8')
  args=['-ismi','raw.smi']
 else:
  ms=read(src)
  for i,m in enumerate(ms):m.title=m.title or f'mol{i+1}'
  if len(set(m.title for m in ms))!=len(ms):raise ValueError('Unique titles required')
  write('raw.maegz',ms);args=['-imae','raw.maegz']
 job('prep','ligprep.exe',*args,'-omae','prep.maegz','-i','1','-s','1','-NJOBS','1')
 ms=read('prep.maegz');one={}
 for m in ms:one.setdefault(m.title,m)
 expected=set(n for _,n in pairs) if ext in ('.csv','.smi','.smiles') else set(m.title for m in read('raw.maegz'))
 if set(one)!=expected:raise ValueError(('Check LigPrep titles/dropouts',expected,set(one)))
 write('lib.maegz',one.values())
 shutil.copy(src,o/('input'+ext))

p=parser('Glide + Phase')
p.add_argument('mode',choices=['A','B','both','report'])
for k in ['input','grid','reference']:p.add_argument('--'+k,type=P,required=k=='input')
p.add_argument('--notes',type=P);p.add_argument('--target',default='');p.add_argument('--htvs',type=float,default=65);p.add_argument('--sp',type=float,default=45)
a=p.parse_args();note=a.notes.read_text(encoding='utf-8-sig') if a.notes else '';src=a.input.resolve();g=a.grid and a.grid.resolve();ref=a.reference and a.reference.resolve();start(a)
def dock(stage,lig):
 P(stage+'.in').write_text(f'GRIDFILE grid.zip\nLIGANDFILE {lig}\nPRECISION {stage}\nPOSES_PER_LIG 1\n'+('WRITE_XP_DESC True\n' if stage=='XP' else ''))
 job(stage,'glide.exe',stage+'.in','-NJOBS','1')
 return read(stage+'_pv.maegz')
def best(pv,pct):
 if not 0<pct<=100:raise ValueError('percentage outside (0,100]')
 return sorted(pv[1:],key=lambda m:m.property['r_i_docking_score'])[:math.ceil((len(pv)-1)*pct/100)]
if a.mode!='report' and (not g or (a.mode!='A' and not ref)):p.error('Provide --grid and for B/both --reference')
if a.mode!='report':
 shutil.copy(g,'grid.zip');prep(src)
 if a.mode in ['both','A']:
  h=dock('HTVS','lib.maegz');write('kept.maegz',best(h,a.htvs))
  s=dock('SP','kept.maegz');write('sel_pv.maegz',[s[0]]+best(s,a.sp))
  job('mm','prime_mmgbsa.exe','sel_pv.maegz','-JOBNAME','mm','-NJOBS','1')
 if a.mode in ['both','B']:
  write('ref.maegz',read(ref)[:1]);xp=dock('XP','ref.maegz')
  write('shape.maegz',xp[1:2])
  job('shape','shape_screen.exe','-shape','shape.maegz','-screen','lib.maegz','-JOB','sim','-HOST','localhost:1')
  job('chemical_shape','shape_screen.exe','-shape','shape.maegz','-screen','lib.maegz','-JOB','chem','-pharm','-HOST','localhost:1')
  job('eph','utilities/epharmacophores.exe','-pv','XP_pv.maegz','-j','eph','-f','4')
  job('phase','phase_screen.exe','lib.maegz','eph.phypo','ph','-NJOBS','1')

def propmap(file,key):
 return {m.title:float(m.property[key]) for m in read(file) if key in m.property}
def diagram(r,l):
 from schrodinger.Qt.QtWidgets import QApplication
 from schrodinger.Qt.QtGui import QFontDatabase,QFont
 from schrodinger.ui import sketcher
 app=QApplication.instance() or QApplication(['lid','-platform','offscreen'])
 assert app.platformName()=='offscreen'
 for f in ['arial','arialbd','times','segoeui','cour','tahoma']:_env.qt_font(f)
 app.setFont(QFont('Arial',10))
 sk=sketcher.LIDSketcher();lid=sketcher.sketcherLID(sk.getScene())
 lid.setLigand(l);lid.setReceptor(r);lid.pullSaltBridges();lid.pullHBonds();lid.pullPiInteractions(True,True);lid.compute()
 from schrodinger.Qt.QtGui import QImage,QPainter
 img=sk.getQImage(1764,1580)
 canvas=QImage(1764,1580,QImage.Format.Format_RGB32);canvas.fill(0xffffffff)
 painter=QPainter(canvas);painter.drawImage((1764-img.width())//2,(1580-img.height())//2,img);painter.end()
 assert canvas.save('lid.png')
 shutil.copy('lid.png',o/'01_Top1命中分子2D相互作用图.png')
def contacts(r,l):
 import numpy as np
 pts=np.array([x.xyz for x in l.atom if x.atomic_number>1])
 pairs=[]
 for res in r.residue:
  xyz=np.array([x.xyz for x in res.atom if x.atomic_number>1])
  if len(xyz):
   dist=float(np.linalg.norm(xyz[:,None,:]-pts,axis=2).min())
   if dist<=4:pairs.append(dict(site=str(res),residue=res.pdbres.strip(),distance_A=round(dist,2)))
 return sorted(pairs,key=lambda x:x['distance_A'])
lib=read('lib.maegz');write(o/'library_prepared.sdf',lib)
names=[m.title for m in lib]
hasA=P('mm-out.maegz').exists();hasB=P('sim_align.maegz').exists()
scores={};steps=[];features=[];close=[]
if hasA:
 scores['HTVS']=propmap('HTVS_pv.maegz','r_i_docking_score')
 scores['SP']=propmap('SP_pv.maegz','r_i_docking_score')
 scores['MMGBSA']=propmap('mm-out.maegz','r_psp_MMGBSA_dG_Bind')
 source=len(lib)
 for label,f,ret in [('HTVS','kept.maegz',0),('SP','sel_pv.maegz',1),('MMGBSA','mm-out.maegz',1)]:
  n=len(read(f))-ret;steps.append(dict(stage=label,entered=source,scored=len(scores[label]),retained=n,eliminated_pct=round(100*(source-n)/source,2)));source=n
 shutil.copy('mm-out.maegz',o/'prime_mmgbsa.maegz')
 table('04_mmgbsa_energy_terms',list(csv.DictReader(open('mm-out.csv'))))

if hasB:
 scores['Shape']=propmap('sim_align.maegz','r_phase_Shape_Sim')
 scores['PharmShape']=propmap('chem_align.maegz','r_phase_Shape_Sim')
 scores['Phase']=propmap('ph-hits.maegz','r_phase_PhaseScreenScore')
 scores['matched']=propmap('ph-hits.maegz','i_phase_Num_Sites_Matched')
 features=list(csv.DictReader(open('eph_features_table.csv')))
 table('06_energy_features',features)
 shutil.copy('eph.phypo','hyp.maegz')
 hyp=read('hyp.maegz')[0];assert hyp.atom_total>0 and 's_phasehypo_SiteTypes' in hyp.property
 for srcfile,fn in [('hyp.maegz','epharmacophore_hypothesis.maegz'),('eph.phypo','epharmacophore_hypothesis.phypo'),('XP_pv.maegz','reference_XP_pv.maegz'),('ph-hits.maegz','phase_hits.maegz'),('sim_align.maegz','shape_alignment.maegz'),('chem_align.maegz','pharm_shape_alignment.maegz')]:shutil.copy(srcfile,o/fn)

allrows=[dict(name=n,**{k:score.get(n) for k,score in scores.items()}) for n in names]
if hasA:table('01_funnel_screening_all_stages',[dict(r,passed_HTVS=r['name'] in [m.title for m in read('kept.maegz')],passed_SP=r['name'] in [m.title for m in read('sel_pv.maegz')[1:]]) for r in allrows])
if hasB:table('02_shape_and_pharmacophore_scores',[{k:r.get(k) for k in ['name','Shape','PharmShape','Phase','matched']} for r in allrows])
criteria=(['SP','MMGBSA'] if hasA else [])+(['Shape','Phase'] if hasB else [])
hits=[r.copy() for r in allrows if (not hasA or r['MMGBSA'] is not None) and (not hasB or r['Shape'] is not None)]
if not hits:raise ValueError('No joint hits')
for r in hits:
 for k in criteria:
  r['rank_'+k]=len(hits)+1 if r[k] is None else 1+sum(x[k] is not None and (x[k]<r[k] if k in ['SP','MMGBSA'] else x[k]>r[k]) for x in hits)
 r['mean_rank']=sum(r['rank_'+k] for k in criteria)/len(criteria)
hits.sort(key=lambda r:(r['mean_rank'],r.get('MMGBSA',0),r['name']))
for i,r in enumerate(hits,1):r['rank']=i
table('03_consensus_top_hits',hits)
top=hits[0]['name']
md=f"""# 虚拟筛选 {('('+a.target+')') if a.target else ''} | {len(lib)} 个分子

按可用路线联合排序，首位为 **{top}**。表中的空白表示未进入该步或没有匹配。输入采用 LigPrep 中和，每个唯一名称保留首个结构。未指定立体化学时只抽取一个异构体。演示面板未经活性标定，参照和诱饵均不能据此认定实验活性。

"""
if hasA:
 pv=read('SP_pv.maegz');rec=pv[0];poses={m.title:m for m in pv[1:]};lig=poses[top]
 write(o/'top_hits_pv.maegz',[rec]+[poses[x['name']] for x in hits])
 for ext in ('maegz','pdb'):write(o/('top1_hit_complex.'+ext),[rec.merge(lig)])
 diagram(rec,lig);close=contacts(rec,lig)
 if close:table('05_top1_contacts',close)
 md+='## 结构筛选漏斗\n\n|阶段|进入|有分数|保留|淘汰率|\n|---|---:|---:|---:|---:|\n'+''.join('|{stage}|{entered}|{scored}|{retained}|{eliminated_pct}%|\n'.format(**r) for r in steps)
 md+='\nHTVS、SP 按分数升序及指定比例向上取整。Prime MM-GBSA 对留存姿势进行局部最小化与重打分，单位 kcal/mol。重打分阶段保留所有成功结果。\n\n'
md+='## 排名与证据\n\n|名次|分子|SP|MM-GBSA|Shape|Phase|平均名次|\n|---:|---|---:|---:|---:|---:|---:|\n'
def fmt(x):return '—' if x is None else f'{x:.3f}'
for r in hits[:30]:md+=f"|{r['rank']}|{r['name']}|"+'|'.join(fmt(r.get(k)) for k in ('SP','MMGBSA','Shape','Phase','mean_rank'))+'|\n'
md+='\n入围集合内对 '+', '.join(criteria)+' 分别排名后等权平均，越小越优。SP 和 MM-GBSA 越低越优，Shape 和 Phase 越高越优，Phase 未匹配者列末位再加一。并列先看 MM-GBSA，再按名称排序。这是演示排序方法，未做富集验证或亲和力标定。\n\n'
if hasA:
 md+='## 首位分子的 SP 姿势\n\n![相互作用](01_Top1命中分子2D相互作用图.png)\n\n4 Å 内最近的重原子接触包括 '+ '、'.join(f"{r['residue']} {r['site']} ({r['distance_A']} Å)" for r in close[:8])+'。距离只描述邻近关系，氢键和芳环相互作用以 LID 的几何判定为准。图和复合物均使用原始 SP 姿势。\n\n'

if hasB:
 md+=f"""## 电子药效团与形状查询

查询配体 {read('ref.maegz')[0].title} 使用独立 XP 重对接姿势，电子药效团含 {hyp.atom_total} 个位点。{len(scores['Phase'])}/{len(lib)} 个分子符合 Phase 默认全位点条件。匹配率越高，越需警惕其区分力有限。表中 Shape 为常规体积相似度，PharmShape 为独立的药效特征形状相似度，后者未重复计入共识。

|特征|分值|X (Å)|Y (Å)|Z (Å)|来源|
|---|---:|---:|---:|---:|---|
"""+''.join('|{Feature_label}|{Score}|{X}|{Y}|{Z}|{source}|\n'.format(**r) for r in features)+'\nR 表示芳环，A 表示氢键受体。使用原生 .phypo 复筛，.maegz 保留相同位点和属性。\n\n'
 if hasA and 'JZ4' in names:
  j=next(r for r in allrows if r['name']=='JZ4')
  md+=f"本次网格中的 JZ4 作为内部查询参照，HTVS {fmt(j['HTVS'])}，SP {fmt(j['SP'])}，MM-GBSA {fmt(j['MMGBSA'])}，Shape {fmt(j['Shape'])}，Phase {fmt(j['Phase'])}。参照不享受额外保留名额，未验证其对该靶点的实验活性。\n"

if hasA and hasB:
 md+='\n旧版兼容模式保留自定义阈值与全量 Prime 结果。五级分流、三维结构和发表图请用 run_cns.ps1。\n'
if note:md+='\n## 人工复核记录\n\n'+note+'\n'
finish(md,funnel=steps,all_scores=allrows,hits=hits,features=features,contacts=close)
