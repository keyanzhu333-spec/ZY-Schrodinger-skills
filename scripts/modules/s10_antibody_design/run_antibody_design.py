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
def bio(label,prog,*args,wait=False):
 folder='psp' if prog.startswith(('pro','calc')) else 'bioluminate'
 job(label,'run.exe',_env.component(root,folder,prog+'.py'),*args,wait=wait)
p=parser('Fv / VHH profiling')
p.add_argument('mode',choices=['build','profile','all','report','graft','species'])
p.add_argument('--input',type=P,required=True);p.add_argument('--scheme',default='Chothia',choices=['Chothia','Kabat','IMGT'])
p.add_argument('--options',nargs=argparse.REMAINDER)
a=p.parse_args();src=a.input.resolve();start(a)
if a.mode in ('graft','species'):
 bio(a.mode,{'graft':'cdr_graft','species':'human_vs_mouse'}[a.mode],src,*(a.options or []),wait=a.mode=='graft');sys.exit()
if a.mode in ('build','all'):
 P('query'+src.suffix).write_text(src.read_text(encoding='utf-8-sig'),encoding='utf8')
 bio('build','build_antibody','-csv_file' if src.suffix=='.csv' else '-fasta_files','query'+src.suffix,'-scheme',a.scheme,'-identical_template_as_model','-nmodel','1','-NJOBS','1','-JOBNAME','fv',wait=False)
 src=next(P('.').glob('*-out.maegz'))
 if a.mode=='build':shutil.copy(src,o/'fv.maegz');sys.exit()
if a.mode!='report':
 write('fv0.maegz',read(src)[:1])
 bio('number','renumber_antibody','-scheme',a.scheme,'fv0.maegz')
 numbered=next(x for x in P('.').glob('fv0*') if x.name!='fv0.maegz')
 m=read(numbered)[0];chains=[]
 for i,c in enumerate(m.chain):
  fname=f'chain{i}.maegz';m.extract([x.index for x in c.atom]).write(fname);chains.append(fname)
 bio('cdr','report_cdr','-csvfile','cdr.csv','-scheme',a.scheme,*chains)
 P('prot').mkdir();shutil.copy(numbered,'prot/model.maegz')
 bio('patch','protein_patch_calculation','prot/model.maegz','-JOBNAME','patch',wait=True)
 bio('desc','calc_protein_descriptors','-i','prot','-o','descriptors','-p','7.4','-s',a.scheme,'-NJOBS','1',wait=True)
import re,numpy as np
def rows(f):
 with open(f,encoding='utf-8-sig') as h:return [{('Area_A2' if k.startswith('Size') else k):v for k,v in r.items()} for r in csv.DictReader(h)]
m=read('prot/model.maegz')[0];res={str(r):r for r in m.residue}
d=rows('descriptors/protein_descriptors.csv')[0]
def val(k):return round(float(d[k]),3)
ann=[];mapping={}
for row in csv.reader(open('cdr.csv')):
 if not row:continue
 for label,sites in zip(row[3].split(),row[4:]):
  ids=sites.split();rr=[res[i] for i in ids];seq=''.join(r.getCode() for r in rr)
  xyz=np.array([next(x.xyz for x in r.atom if x.pdbname.strip()=='CA') for r in rr])
  span=round(float(np.linalg.norm(xyz[0]-xyz[-1])),2)
  ann.append(dict(CDR=label,scheme=a.scheme,start=ids[0],end=ids[-1],sequence=seq,length=len(seq),CA_span_A=span,sites=sites,AggScore=val(label+'_AggScore'),hydrophobic_fraction=val(label+'_Hydrophobic_SASA'),formal_charge=val(label+'_Formal_Charge')))
  mapping.update(dict.fromkeys(ids,label))
assert ann
patch=rows('patch_patches.csv');agg=rows('patch_aggregation.csv')
def key(s):return re.sub(':[A-Z]{3}',':',s)
for r in agg:r['CDR']=mapping.get(key(r['Residue']),'')
for r in patch:
 rr=[x for x in agg if x['Patch']==r['Patch']]
 r['CDR']=' '.join(sorted(set(x['CDR'] for x in rr if x['CDR'])))
 r['CDR_residues']=','.join(x['Residue'] for x in rr if x['CDR'])
 r['local_AggScore']=round(sum(float(x['AggScore']) for x in rr),3)
 r['CDR_AggScore']=round(sum(float(x['AggScore']) for x in rr if x['CDR']),3)
for k,r in res.items():
 matches=[x for x in agg if key(x['Residue'])==k]
 for atom in r.atom:
  atom.property['s_user_CDR']=mapping.get(k,'FR')
  atom.property['s_user_patches']=','.join(x['Type']+x['Patch'] for x in matches)
  if matches:atom.property['r_user_AggScore']=float(matches[0]['AggScore'])
m.property['r_user_AggScore']=val('All_AggScore')
write(o/'antibody_fv_model.maegz',[m]);write(o/'antibody_fv_model.pdb',[m])
pdb=o/'antibody_fv_model.pdb';pdb.write_bytes(''.join(f"REMARK 900 {x['Patch']} {x['Type']} {y}\n" for x in patch for y in x['Residues'].split(',')).encode()+pdb.read_bytes())
table('01_cdr_annotations',ann);table('02_surface_patches_aggscore',patch);table('03_protein_developability_descriptors',[d]);table('04_residue_contributions',agg)
shutil.copy('patch_session.psazip',o/'patch_session.psazip')
source='已有结构'
if P('build.stdout').exists():
 source='\n'.join(s for s in P('build.stdout').read_text(errors='replace').splitlines() if 'homology source' in s or 'identical template structure' in s)
 for x in P('.').glob('query.*'):(o/x.name).write_text(x.read_text(encoding='utf8'),encoding='utf-8-sig')
target=next(csv.DictReader(open('query.csv',encoding='utf-8-sig')))['NAME'] if P('query.csv').exists() else m.title
md=f"""# {target} 抗体可开发性 | {a.scheme} 编号

全域 AggScore **{val('All_AggScore')}**，CDR 区 **{val('CDR_AggScore')}**。最高的环为 **{max(ann,key=lambda x:x['AggScore'])['CDR']}**。PROPKA 估计 pI **{val('pI_PROPKA_based')}**，pH 7.4 净电荷 **{val('Net_Charge_propka_based'):+.2f} e**，形式电荷 {val('All_Formal_Charge'):+.0f} e。偶极矩描述符 {val('All_Dipole_Moment')}，SASA {val('All_SASA')} Å²。共导出 {len(d)} 列全域和分区数据。

![画像](抗体CDR与表面可开发性斑块分析图.png)

## 模板和环构象

{source.replace(chr(10),chr(10)+chr(10))}

逐链编号并核对含插入码的残基。以两端 Cα 距离描述环的跨度，不据此推定构象类别。同序列模板直接复用其结构并准备，无法独立评估对未知环的建模精度。

|环|起止|序列|长度|跨度 Å|AggScore|
|---|---|---|---:|---:|---:|
"""+'\n'.join('|{CDR}|{start}–{end}|{sequence}|{length}|{CA_span_A}|{AggScore}|'.format(**x) for x in ann)+'\n\n## 各类面积最大的三个斑块\n\n|类型|编号|面积 Å²|评分|涉及环|残基|\n|---|---:|---:|---:|---|---|\n'
plt=plot();fig,(ax,bx)=plt.subplots(1,2,figsize=(15,6.8),layout='constrained')
for typ,name,col in [('hyd','疏水','#d77a19'),('pos','正电','#2678ab'),('neg','负电','#b6415a')]:
 rr=sorted([x for x in patch if x['Type']==typ],key=lambda x:-float(x['Area_A2']))
 for x in rr[:3]:md+=f"|{name}|"+'{Patch}|{Area_A2}|{Score}|{CDR}|{Residues}|\n'.format(**x)
 ax.scatter([float(x['Area_A2']) for x in rr],[x['local_AggScore'] for x in rr],color=col,alpha=.82,s=82,edgecolors=['#132938' if x['CDR'] else 'none' for x in rr],linewidth=1.7,label=name)
ax.set(xlabel='斑块面积 (Å²)',ylabel='斑块内残基 AggScore 之和');ax.legend(frameon=False);ax.set_title('A   表面斑块   /   深色边框表示涉及 CDR',loc='left');ax.grid(alpha=.12)
z=sorted([x for x in agg if x['CDR'] and x['Type']=='hyd' and float(x['AggScore'])>0],key=lambda x:-float(x['AggScore']))
md+='\n## 优先复核\n\n疏水斑块中贡献较大的 CDR 残基为 '+('、'.join(x['Residue']+' ('+x['AggScore']+')' for x in z[:6]) or '未见正值')+'。建议先核对这些残基是否接触抗原，再比较非接触表面位点调整前后的结合和聚集实验结果。单一构象不能证明存在制剂聚集问题。区域分数来自 pH 7.4 描述符作业，斑块来自独立表面计算。不同斑块可共享残基，局部分值不可直接累加为全域值。MAE 保留原子属性，PDB 用 REMARK 900 列示斑块组成。'
data=[[x[k] for k in ('hydrophobic_fraction','formal_charge','AggScore')] for x in ann]
arr=np.array(data);bx.imshow(arr/np.maximum(abs(arr).max(axis=0),.001),aspect='auto',cmap='RdBu_r',vmin=-1.7,vmax=1.7)
bx.set_xticks(range(3),['疏水面积占比','形式电荷 (e)','AggScore']);bx.set_yticks(range(len(ann)),[x['CDR'] for x in ann])
for j,row in enumerate(data):
 for i,u in enumerate(row):bx.text(i,j,f'{u+0:.2f}',ha='center',va='center')
bx.set_title('B   各环描述符   /   颜色按列缩放，数字为原值',loc='left')
fig.savefig(o/'抗体CDR与表面可开发性斑块分析图.png',dpi=210)
finish(md,template=source,cdr=ann,patches=patch,descriptors=d)
