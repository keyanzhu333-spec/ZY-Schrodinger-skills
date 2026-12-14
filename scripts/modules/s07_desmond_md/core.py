import sys as _sys
from pathlib import Path as _Path
_module_dir = _Path(__file__).resolve().parent
_sys.path[:0] = [str(_module_dir), str(_module_dir.parents[1])]
import common_env as _env

import os,subprocess,argparse,shutil,json,csv
from pathlib import Path as P
from schrodinger import structure as st
from schrodinger.structutils.analyze import evaluate_asl
import numpy as np
S=_env.require_root()
def call(name,*args):
 with open(name+'.txt','w') as f:
  rc=subprocess.run(list(map(str,args)),stdout=f,stderr=subprocess.STDOUT).returncode
 print(name,rc)
 if rc: print(P(name+'.txt').read_text(errors='replace')[-1300:])
 return rc
def table(name,rows):
 if not rows:return
 with open(name+'.csv','w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def save(obj,report):
 P('summary.json').write_text(json.dumps(obj,indent=2,ensure_ascii=False,default=float,allow_nan=False),encoding='utf8')
 P('结果汇总.md').write_text(report,encoding='utf8')
def start(commands):
 p=argparse.ArgumentParser(description=_env.TARGET);sub=p.add_subparsers(dest='cmd',required=True)
 for c in commands.split():
  q=sub.add_parser(c, description=_env.TARGET)
  q.add_argument('input',type=P)
  q.add_argument('--work',required=True,type=P)
  if c in ['setup','analyze','scan','disulfide']:q.add_argument('--ligand',default='chain.name L')
  if c in ['run','score'] or (c=='analyze' and 'setup' in commands):q.add_argument('--extra',type=P,required=True)
  if c=='disulfide':q.add_argument('--max-steps',type=int,default=1500)
  if c=='scan':q.add_argument('--mutations',required=True)
  if c=='analyze' and 'simulate' in commands:q.add_argument('--stride',type=int,default=1)
  if c=='build':q.add_argument('--water',choices=['spc','tip3p'],default='spc')
  if c in ['scan','disulfide','build']:q.add_argument('--reuse',action='store_true')
 a=p.parse_args();a.input=a.input.resolve()
 if getattr(a,"extra",None):a.extra=a.extra.resolve()
 a.work.mkdir(exist_ok=True,parents=True);os.chdir(a.work)
 if not str(P.cwd()).isascii() or ' ' in str(P.cwd()):
  raise ValueError('Schrodinger requires a local ASCII working path without spaces for this workflow')
 for attr in ['input','extra']:
  source=getattr(a,attr,None)
  if not source or str(source).isascii():continue
  if a.cmd in ('run','simulate') or source.suffix.lower()=='.cms':
   raise ValueError('Copy the entire job including the trajectory to an ASCII path before running')
  dest=P.cwd()/('original_'+attr+''.join(source.suffixes))
  shutil.copyfile(source,dest)
  setattr(a,attr,dest)
 return a
def graph(title):
 os.environ['MPLCONFIGDIR']=str(P.cwd()/'.mpl')
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 from matplotlib import font_manager as fm
 font=_env.plot_font()
 fm.fontManager.addfont(font.get_file())
 plt.rcParams.update({'font.family':font.get_name(),'axes.unicode_minus':False,'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a7b9c5','text.color':'#163754','axes.labelcolor':'#163754','axes.titleweight':'bold','axes.titlepad':13,'xtick.color':'#38566c','ytick.color':'#38566c'})
 fig,ax=plt.subplots(1,2,figsize=(15,6.7),layout='constrained')
 fig.suptitle(title,fontsize=19,fontweight='bold')
 for x in ax:x.set_axisbelow(True);x.grid(alpha=.16)
 return fig,*ax
def render(fig,name):
 fig.savefig(name+'.png',dpi=240,bbox_inches='tight',facecolor='white')
 import matplotlib.pyplot as plt
 plt.close(fig)
def readcsv(path):
 with open(path,encoding='utf-8-sig') as f:
  rows=list(csv.DictReader(f))
 for r in rows:
  for k,v in r.items():
   try:r[k]=float(v)
   except (ValueError,TypeError):pass
 return rows
def md(rows,cols):
 def fmt(x):return f'{x:.3f}' if isinstance(x,float) else str(x)
 return '| '+' | '.join(cols)+' |\n|'+'---|'*len(cols)+'\n'+''.join('| '+' | '.join(fmt(r.get(k,'—')) for k in cols)+' |\n' for r in rows)
def pocket(s,ids):
 from scipy.spatial.distance import cdist
 lig=[s.atom[i].xyz for i in ids if s.atom[i].atomic_number>1]
 rows=[]
 for r in s.residue:
  ats=[x for x in r.atom if x.atomic_number>1 and x.index not in ids]
  if not ats:continue
  d=cdist([x.xyz for x in ats],lig)
  rows.append(dict(residue=f'{r.chain}:{r.pdbres.strip()}{r.resnum}',distance_A=d.min(),pairs_4A=int((d<=4).sum()),pairs_6A=int((d<=6).sum()),heavy_atoms=len(ats)))
 return sorted(rows,key=lambda r:r['distance_A'])
