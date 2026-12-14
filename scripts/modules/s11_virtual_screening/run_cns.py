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
 if md:(o/'结果汇总.md').write_text(md,encoding='utf8')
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
 write('library_all.maegz',one.values())
 table('input_library',list(csv.DictReader(src.open(encoding='utf-8-sig'))))

def dock(stage,lig):
 P(stage+'.in').write_text(f'GRIDFILE grid.zip\nLIGANDFILE {lig}\nPRECISION {stage}\nPOSES_PER_LIG 1\n'+('WRITE_XP_DESC True\n' if stage=='XP' else ''))
 job(stage,'glide.exe',stage+'.in','-NJOBS','1')
 return read(stage+'_pv.maegz')
def best(pv,pct):
 if not 0<pct<=100:raise ValueError('percentage outside (0,100]')
 return sorted(pv[1:],key=lambda m:m.property['r_i_docking_score'])[:math.ceil((len(pv)-1)*pct/100)]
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
 img=sk.getQImage(2520,2250)
 canvas=QImage(2520,2250,QImage.Format.Format_RGB32);canvas.fill(0xffffffff)
 painter=QPainter(canvas);painter.drawImage((2520-img.width())//2,(2250-img.height())//2,img);painter.end()
 assert canvas.save('lid.png')
 shutil.copy('lid.png',o/'02_Top1命中分子2D相互作用图.png')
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

p=parser('Five-stage fragment screen')
for k in ['input','reference','grid','crystal']:
 p.add_argument('--'+k,type=lambda x:P(x).resolve(),required=True)
p.add_argument('--target',required=True)
p.add_argument('--mw-min',type=float,default=90)
p.add_argument('--mw-max',type=float,default=220)
p.add_argument('--mode',choices=['run','report'],default='run')
a=p.parse_args()
assert a.input.suffix.lower()=='.csv' and a.mw_min<a.mw_max
start(a)
if a.mode=='run' and (o==P.cwd() or any(o.iterdir())):raise ValueError('Use a separate new output directory')
if a.mode=='report':
 assert a.grid.read_bytes()==P('grid.zip').read_bytes() and a.crystal.read_bytes()==P('xtal.pdb').read_bytes()
 assert read(a.reference)[0].title==read('ref.maegz')[0].title
if a.mode=='run':
 from rdkit import Chem
 from rdkit.Chem.Descriptors import MolWt
 entries=list(csv.DictReader(a.input.open(encoding='utf-8-sig')))
 molecules=[Chem.MolFromSmiles(r['smiles']) for r in entries]
 if len(set(Chem.MolToSmiles(m) for m in molecules))!=len(entries):raise ValueError('Duplicate structure')
 shutil.copy(a.grid,'grid.zip')
 write('ref.maegz',read(a.reference)[:1])
 shutil.copy(a.crystal,'xtal.pdb')
 prep(a.input)
 lib={m.title:m for m in read('library_all.maegz')}
 for r,m in zip(entries,molecules):
  r.update(mw=MolWt(m),passed=a.mw_min<=MolWt(m)<=a.mw_max)
 table('00_library_filter',entries)
 write('lib.maegz',[lib[r['name']] for r in entries if r['passed']])
 h=dock('HTVS','lib.maegz');write('kept.maegz',best(h,50))
 s=dock('SP','kept.maegz');write('sel_pv.maegz',[s[0]]+best(s,50))
 from concurrent.futures import ThreadPoolExecutor
 with ThreadPoolExecutor(1) as ex:
  future=ex.submit(job,'mm','prime_mmgbsa.exe','sel_pv.maegz','-JOBNAME','mm','-NJOBS','1')
  xp=dock('XP','ref.maegz')
  write('shape.maegz',xp[1:2])
  job('eph','utilities/epharmacophores.exe','-pv','XP_pv.maegz','-j','eph','-f','4')
  job('phase','phase_screen.exe','lib.maegz','eph.phypo','ph','-NJOBS','1')
  job('shape','shape_screen.exe','-shape','shape.maegz','-screen','lib.maegz','-JOB','sim','-HOST','localhost:1')
  job('chemical_shape','shape_screen.exe','-shape','shape.maegz','-screen','lib.maegz','-JOB','chem','-pharm','-HOST','localhost:1')
  future.result()


import base64,numpy as np,statistics as stats
from schrodinger.structutils.interactions.hbond import get_hydrogen_bonds
def loadcsv(f):
 with P(f).open(encoding='utf-8-sig') as stream:return list(csv.DictReader(stream))
def hypothesis():
 shutil.copy('eph.phypo','hyp.maegz')
 hyp=read('hyp.maegz')[0]
 rows=loadcsv('eph_features_table.csv')
 vectors=base64.b64decode(hyp.property['s_phasehypo_SitesWithProj']).decode().splitlines()
 for r in rows:
  line=next(q.split() for q in vectors if q.split()[0]==r['num'] and q.split()[1]==r['type'])
  xyz=np.array(list(map(float,line[2:5])))
  assert np.min(np.linalg.norm(hyp.getXYZ()-xyz,axis=1))<1e-4
  assert np.allclose(xyz,[float(r[k]) for k in 'XYZ'],atol=.0001)
  assert abs(float(line[14])-float(r['Score']))<1e-5
  r.update(center=xyz.tolist(),projections=np.array(list(map(float,line[16:]))).reshape(-1,3).tolist())
 assert len(rows)==hyp.atom_total
 return rows
features=hypothesis()
lib=read('lib.maegz')
names=[m.title for m in lib]
entries=loadcsv(o/'00_library_filter.csv')
assert names==[r['name'] for r in entries if r['passed']=='True'] and names==[r['name'] for r in entries if a.mw_min<=float(r['mw'])<=a.mw_max]
folders={'HTVS':('HTVS_pv.maegz','r_i_docking_score'),'SP':('SP_pv.maegz','r_i_docking_score'),'MMGBSA':('mm-out.maegz','r_psp_MMGBSA_dG_Bind'),'Shape':('sim_align.maegz','r_phase_Shape_Sim'),'PharmShape':('chem_align.maegz','r_phase_Shape_Sim'),'Phase':('ph-hits.maegz','r_phase_PhaseScreenScore'),'matched':('ph-hits.maegz','i_phase_Num_Sites_Matched')}
scores={k:propmap(*v) for k,v in folders.items()}
for k,(fn,prop) in folders.items():
 assert len(scores[k])==sum(prop in m.property for m in read(fn)),k
 assert set(scores[k])<=set(names) and all(math.isfinite(v) for v in scores[k].values())
kept=[m.title for m in read('kept.maegz')]
sel=[m.title for m in read('sel_pv.maegz')[1:]]
assert set(scores['MMGBSA'])==set(sel) and set(scores['SP'])<=set(kept)
elite=sorted(sel,key=lambda n:(scores['MMGBSA'][n],n))[:math.ceil(len(sel)/2)]
rows=[dict(name=n,**{k:v.get(n) for k,v in scores.items()},passed_HTVS=n in kept,passed_SP=n in sel,passed_MMGBSA=n in elite) for n in names]
eligible=[r.copy() for r in rows if r['name'] in elite and r['matched']==len(features) and r['Shape'] is not None and r['Phase'] is not None]
for r in eligible:
 for k in ['SP','MMGBSA','Phase','Shape']:
  r['rank_'+k]=1+sum((q[k]<r[k] if k in ('SP','MMGBSA') else q[k]>r[k]) for q in eligible)
 r['mean_rank']=sum(r['rank_'+k] for k in ['SP','MMGBSA','Phase','Shape'])/4
eligible.sort(key=lambda r:(r['mean_rank'],r['MMGBSA'],r['name']))
for i,r in enumerate(eligible,1):r['rank']=i
hits=eligible[:3]
if len(hits)<3:raise ValueError('Fewer than three eligible full matches. Review Phase and Prime tables.')
top=hits[0]['name']
final=[r['name'] for r in hits]
for r in rows:r['consensus_top3']=r['name'] in final
steps=[]
source=len(entries)
for label,key,passed,n in [('LigPrep','mw',names,len(entries)),('HTVS','HTVS',kept,len(scores['HTVS'])),('SP','SP',sel,len(scores['SP'])),('MMGBSA','MMGBSA',elite,len(sel)),('Consensus','Phase',final,len(eligible))]:
 vals=[scores[key][name] for name in passed] if key!='mw' else [float(r['mw']) for r in entries if r['name'] in names]
 steps.append(dict(stage=label,entered=source,scored=n,retained=len(vals),eliminated_pct=round(100*(1-len(vals)/source),2),metric=key,median=stats.median(vals),minimum=min(vals),maximum=max(vals),members=passed))
 source=len(vals)
print([step['retained'] for step in steps],flush=True)
assert loadcsv(o/'input_library.csv')==loadcsv(a.input)
table('01_funnel_screening_all_stages',rows)
table('02_shape_and_pharmacophore_scores',[{k:r[k] for k in ('name','Shape','PharmShape','Phase','matched')} for r in rows])
table('03_consensus_top_hits',hits)
table('03_eligible_rankings',eligible)
table('04_mmgbsa_energy_terms',loadcsv('mm-out.csv'))
table('06_energy_features',features)
if P('HTVS_skip.csv').exists():
 (o/'07_htvs_unplaced.csv').write_text(P('HTVS_skip.csv').read_text('utf-8-sig'),encoding='utf-8-sig')
write(o/'library_prepared.sdf',lib)
for file,dest in [('mm-out.maegz','prime_mmgbsa.maegz'),('hyp.maegz','epharmacophore_hypothesis.maegz'),('eph.phypo','epharmacophore_hypothesis.phypo'),('XP_pv.maegz','reference_XP_pv.maegz'),('ph-hits.maegz','phase_hits.maegz'),('sim_align.maegz','shape_alignment.maegz'),('chem_align.maegz','pharm_shape_alignment.maegz'),('SP_pv.maegz','SP_pv.maegz'),('HTVS_pv.maegz','HTVS_pv.maegz'),('xtal.pdb','reference_crystal.pdb'),('grid.zip','grid.zip'),('ref.maegz','reference_input.maegz'),('prep.maegz','ligprep_all.maegz')]:
 shutil.copy(file,o/dest)
pv=read('SP_pv.maegz');rec=pv[0];poses={m.title:m for m in pv[1:]};lig=poses[top]
write(o/'top_hits_pv.maegz',[rec]+[poses[n] for n in final])
for ext in ('maegz','pdb'):write(o/('top1_hit_complex.'+ext),[rec.merge(lig)])
write('rec.pdb',[rec]);write('hit.sdf',[lig])
write('aligned.sdf',[next(m for m in read('ph-hits.maegz') if m.title==top)])
write('chem.sdf',[next(m for m in read('chem_align.maegz') if m.title==top)])
xp=read('XP_pv.maegz')[1]
crystal={s[12:16].strip():list(map(float,[s[i:i+8] for i in (30,38,46)])) for s in P('xtal.pdb').read_text().splitlines() if s.startswith(('ATOM','HETATM')) and s[76:78].strip()!='H'}
xyz={at.pdbname.strip():at.xyz for at in xp.atom if at.atomic_number>1}
assert xyz.keys()==crystal.keys() and len(xyz)==sum(at.atomic_number>1 for at in xp.atom)
rmsd=float(np.sqrt(np.mean([np.linalg.norm(np.subtract(xyz[k],crystal[k]))**2 for k in xyz])))
for at in xp.atom:
 if at.atomic_number>1:at.xyz=crystal[at.pdbname.strip()]
xp.deleteAtoms([at.index for at in xp.atom if at.atomic_number==1]);write('crystal.sdf',[xp])
close=contacts(rec,lig)
table('05_top1_contacts',close)
hb=[]
for hydrogen,acceptor in get_hydrogen_bonds(rec,st2=lig):
 donor=next(iter(hydrogen.bonded_atoms))
 pr,lg=(donor,acceptor) if donor.structure==rec else (acceptor,donor)
 hb.append(dict(res=pr.pdbres.strip().title()+str(pr.resnum),chain=pr.chain,number=pr.resnum,atom=pr.pdbname.strip(),lig_index=lg.index,donor='receptor' if donor.structure==rec else 'ligand',protein=pr.xyz,ligand=lg.xyz,distance=float(np.linalg.norm(np.subtract(pr.xyz,lg.xyz)))))
if hb:table('05_top1_hbonds',hb)
print('Consensus leader:',top,'H-bonds:',len(hb),flush=True)
P('scene.json').write_text(json.dumps(dict(features=features,hbonds=hb)),encoding='utf8')
diagram(rec,lig)
finish('',target=a.target,reference=xp.title,screen_window=[a.mw_min,a.mw_max],xp_rmsd=rmsd,xp_score=xp.property['r_i_docking_score'],funnel=steps,all_scores=rows,hits=hits,eligible=eligible,features=features,contacts=close,hbonds=hb)
