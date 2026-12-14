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
p=parser('QikProp ADMET');p.add_argument('mode',choices=['run','report']);p.add_argument('--input',required=True,type=P)
a=p.parse_args();src=a.input.resolve();start(a)
if a.mode=='run':
 prep(src);job('admet','qikprop.exe','-nofast','-outcomp','lib.maegz')
ms=read('lib-out.maegz')
with open('lib.CSV',encoding='utf-8-sig') as f:raw=list(csv.DictReader(f))
assert len(raw)==len(ms)==len(read('lib.maegz')) and all(r['molecule']==m.title for r,m in zip(raw,ms))
table('02_qikprop_full_50plus_descriptors',raw)
shutil.copy('lib-out.maegz',o/'qikprop_out.maegz')
shutil.copy('lib.out',o/'QikProp原始预测与参考区间.txt')
write(o/'qikprop_compounds_3d.sdf',ms)
keys=[];lines=[];notes=[];colors=[];nums=[]
for i,r in enumerate(raw,1):
 n=r['molecule'];x={k:float(v) for k,v in r.items() if k!='molecule'}
 nums.append(x)
 h=x['QPlogHERG'];c=x['QPPCaco'];s=x['QPlogS'];b=x['QPlogBB'];u=x['PercentHumanOralAbsorption'];z=int(x['#stars'])
 oral='高' if u>80 else '低' if u<25 else '中'
 perm='优' if c>500 else '差' if c<25 else '中'
 risk=0 if h< -5 else 1 if c<25 or z>5 or u<=80 or not -6.5<=s<=.5 or x['RuleOfFive'] or x['RuleOfThree'] else 2
 color=['红','黄','绿'][risk];colors.append(['#cc493c','#d58a18','#138074'][risk])
 star='零偏离' if z==0 else '范围内' if z<=5 else '偏离较多'
 key={k:r[k] for k in 'molecule #stars mol_MW donorHB accptHB QPlogPo/w QPlogS QPPCaco QPPMDCK QPlogBB CNS QPlogKhsa QPlogHERG #metab RuleOfFive RuleOfThree PercentHumanOralAbsorption'.split()}
 key['判读']=f'{color}灯 / 星号{star} / 吸收{oral} / Caco-2 {perm} / hERG'+('预警' if h< -5 else '未触线')
 keys.append(key)
 lines.append(f"|{i} {n}|{z}|{u:.1f}|{x['QPlogPo/w']:.2f}|{s:.2f}|{c:.1f}|{b:.2f}|{h:.3f}|{r['RuleOfFive']}/{r['RuleOfThree']}|{color}|")
 notes.append(f"**{n} · {color}灯**　预测吸收{oral}，Caco-2 透膜{perm}，水溶性"+('在参考区间外' if not -6.5<=s<=.5 else '在参考区间内')+f"。PSA {x['PSA']:.1f} Å²，SASA {x['SASA']:.1f} Å²，CNS {r['CNS']}，log Khsa {r['QPlogKhsa']}，预计代谢反应 {r['#metab']} 个。"+('应优先复核离子通道信号。' if risk==0 else '建议复核透膜及吸收限制。' if risk==1 else '所列优先预警均未触发，仍需独立验证。'))
table('01_qikprop_key_admet_interpretations',keys)
md=f"""# QikProp 标准模式 | {len(ms)} 个分子的预测比较

本组有 {sum(x['QPlogHERG']< -5 for x in nums)} 个分子触发 hERG 复核线。相同星号的分子仍可能有完全不同的透膜和通道预测。图中编号与下表一致。

![四维比较](ADMET成药性四维评估图.png)

|编号与分子|星号|吸收 %|log P|log S|Caco-2|log BB|log hERG|五/三规则违反数|提示|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
"""+'\n'.join(lines)+'\n\n## 逐项解读\n\n'+'\n\n'.join(notes)+"""

## 范围和方法

LigPrep 中和，每个名称保留首个输出构象，未指定的手性仅取一个异构体。QikProp 标准模式含偶极矩。原始 lib.out 的 Range 95% of Drugs 给出 MW 130–725、SASA 300–1000 Å²、PSA 7–200 Å²、氢键供体 0–6、受体 2–20、log P −2–6.5、log S −6.5–0.5、log BB −3–1.2、log Khsa −1.5–1.5、代谢数 1–8。星号计数为范围外项目数，0 表示无偏离，0–5 为本次筛选容许值。CNS 从 −2 至 +2，log BB 表示脑与血的预测浓度比取对数。

吸收 >80% 为高，<25% 为低，其余为中。Caco-2 和 MDCK 单位为 nm/s，>500 优，<25 差。红灯为 log hERG <−5，黄灯为吸收 ≤80%、Caco-2 <25、星号 >5、溶解度越界或任一规则违反，绿灯为其余。原始报告中 M 提示相应模型的分子量适用域限制。颜色仅代表计算复核顺序，不能作为临床安全、疗效或给药途径依据。图 C 采用两项预测变量，未使用经典 BOILED-Egg 分类模型。
"""
plt=plot();fig,axes=plt.subplots(2,2,figsize=(15,max(10,len(ms)*.85)),layout='constrained')
ax,bx,cx,dx=axes.flat
ids=list(range(len(ms)));names=[f"{i+1:02}  {m.title}" for i,m in enumerate(ms)]
def values(k):return [x[k] for x in nums]
for axx,k,title in [(ax,'PercentHumanOralAbsorption','A   口服吸收率 (%)   /   星号计数'),(dx,'QPlogHERG','D   hERG 预测   /   虚线左侧需复核')]:
 v=values(k);idx=sorted(ids,key=lambda i:v[i],reverse=True)
 axx.barh(ids,[v[i] for i in idx],color=[colors[i] for i in idx],height=.58)
 axx.set_yticks(ids,[names[i] for i in idx]);axx.invert_yaxis();axx.set_title(title,loc='left')
 for j,i in enumerate(idx):axx.text(v[i]+(1 if axx==ax else -.1),j,(f"{v[i]:.1f}   /   {int(nums[i]['#stars'])}" if axx==ax else f"{v[i]:.2f}"),ha='left' if axx==ax else 'right',va='center',fontsize=9)
ax.set_xlim(0,128);dx.set_xlim(min(-6,min(values('QPlogHERG'))-2),max(0,max(values('QPlogHERG'))+1));dx.axvline(-5,ls='--',color='#a52629')
for axx,k,y,title in [(bx,'QPlogPo/w','QPlogS','B   脂溶性与水溶性'),(cx,'QPPCaco','QPlogBB','C   肠道透膜与脑血分配')]:
 xx=values(k) if axx==bx else [math.log10(max(x,.0001)) for x in values(k)];yy=values(y)
 axx.scatter(xx,yy,c=colors,s=52);axx.set(xlabel=k if axx==bx else 'log10 (Caco-2 / nm/s)',ylabel=y);axx.set_title(title,loc='left');axx.margins(.16);axx.grid(alpha=.13)
 for i in ids:axx.annotate(str(i+1),(xx[i],yy[i]),xytext=((-13,-10) if any(abs(xx[i]-xx[j])<.045*(max(xx)-min(xx)) and abs(yy[i]-yy[j])<.06*(max(yy)-min(yy)) and xx[j]>=xx[i] for j in ids if j!=i) else (6,5)),textcoords='offset points',fontsize=10)
fig.savefig(o/'ADMET成药性四维评估图.png',dpi=210)
finish(md,interpretations=keys,descriptors=raw,maestro=[dict(m.property) for m in ms])
