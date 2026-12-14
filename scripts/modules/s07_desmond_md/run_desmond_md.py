import sys as _sys
from pathlib import Path as _Path
_module_dir = _Path(__file__).resolve().parent
_sys.path[:0] = [str(_module_dir), str(_module_dir.parents[1])]
import common_env as _env

from core import *
a=start('build simulate analyze')
if a.cmd=='build':
 from schrodinger.application.desmond.system_builder_inp import SystemBuilderInput
 s=next(st.StructureReader(str(a.input)));s.write('solute.mae')
 b=SystemBuilderInput();b.setSolute('solute.mae');b.setSolvent(a.water+'.box.mae');b.setSoluteAlignment('rezero');b.setBoundaryCondition(use_buffer=1,boundary_condition='orthorhombic',a=10.,b=10.,c=10.);b.setNeutralize();b.addSalt(.15);b.setWriteMaeFile('solvated.cms');b.write('solvate.csb')
 if not a.reuse and call('build_log',_env.program(S, 'utilities/system_builder'),'solvate.csb','-HOST','localhost:1','-WAIT'):raise SystemExit(1)
 c=next(st.StructureReader('solvated.cms'));view=c.copy()
 for k in list(view.property):
  if 'CRYST1' in k:view.property.pop(k)
 ion=0
 for u in view.atom:
  if u.element in ('Cl','Na') and not list(u.bonded_atoms):
   ion+=1;u.chain='I';u.resnum=ion
 view.write('solvated.pdb')

if a.cmd=='simulate':
 os.environ.setdefault('CUDA_VISIBLE_DEVICES','0')
 if _env.program(S, 'utilities/query_gpgpu').exists():call('gpu',_env.program(S, 'utilities/query_gpgpu'))
 if a.input!=P('system.cms').resolve():shutil.copy(a.input,'system.cms')
 P('short.msj').write_text('task { task = "desmond:auto" }\nassign_forcefield { forcefield = S-OPLS }\nsimulate { time = 5.0 ensemble = { class = NVT method = Langevin } temperature = 300.0 restraints = { new = [{ name = posre_harm atoms = solute_heavy_atom force_constants = [10.0 10.0 10.0] }] } }\nsimulate { cfg_file = "short.cfg" }\n')
 P('short.cfg').write_text('time = 20.0\ntemperature = 300.0\nensemble = { class = NVT method = Langevin }\ntrajectory = { interval = 1.0 name = "short_trj" }\n')
 P('linux.sh').write_bytes('set -eu\n"$SCHRODINGER/utilities/multisim" -HOST localhost:1 -JOBNAME short -m short.msj -c short.cfg system.cms -o short-out.cms -WAIT\n'.encode('ascii'))
 rc=call('submit',_env.program(S, 'utilities/multisim'),'-HOST','localhost:1','-JOBNAME','short','-m','short.msj','-c','short.cfg','system.cms','-o','short-out.cms','-WAIT')
 if rc or not P('short-out.cms').exists():raise SystemExit('No MD output. Inspect submit.txt and short_multisim.log. On a compatible Linux GPU host check the MSJ and run bash linux.sh.')
if a.cmd=='build':
 from scipy.spatial import cKDTree
 parts=list(st.StructureReader('solvated.cms'))[1:]
 comps=[dict(component=t.property.get('s_ffio_ct_type',t.title),atoms=t.atom_total,molecules=len(list(t.molecule)),formal_charge=sum(x.formal_charge for x in t.atom)) for t in parts]
 table('system_components',comps)
 box=[c.property['r_chorus_box_'+k] for k in ['ax','by','cz']]
 wat=next(t for t in parts if t.property.get('s_ffio_ct_type')=='solvent')
 coords=np.array([x.xyz for x in wat.atom if x.atomic_number==8]);sol=np.array([x.xyz for x in parts[0].atom if x.atomic_number>1])
 dist=cKDTree(sol).query(coords)[0]
 table('water_oxygen_coordinates',[dict(id=j+1,x_A=r[0],y_A=r[1],z_A=r[2],nearest_solute_A=d) for j,(r,d) in enumerate(zip(coords,dist))])
 fig,x,y=graph('溶剂化体系   /   初始坐标与分子组成')
 x.scatter(*coords[:,:2].T,s=3,alpha=.35,color='#249cc3',label='水氧');x.scatter(*sol[:,:2].T,s=6,color='#163754',label='溶质重原子')
 for e,k in [('Na','#f19531'),('Cl','#ab4683')]:
  v=np.array([u.xyz for u in c.atom if u.element==e])
  if len(v):x.scatter(*v[:,:2].T,s=32,color=k,label=e)
 x.axis('equal');x.legend(frameon=False,ncol=4,fontsize=9,loc='upper center',bbox_to_anchor=(.5,-.12));x.set(xlabel='X (Å)',ylabel='Y (Å)',title='正交水盒 XY 投影')
 y.hist(dist,bins=35,color='#198982',edgecolor='white');y.set(title=f'{len(coords):,} 个水氧的最近邻距离',xlabel='距溶质最近重原子 (Å)',ylabel='水分子数')
 render(fig,'01_初始水盒与溶剂距离分布')
 fig,x,y=graph('初始结构   /   水氧密度投影与沿轴分布')
 x.hexbin(*coords[:,[0,2]].T,gridsize=23,cmap='GnBu',mincnt=1);x.set(title='XZ 投影计数 · 深色表示数量较多',xlabel='X (Å)',ylabel='Z (Å)')
 for j,k in enumerate(['#0b8278','#e48748','#315587']):y.hist(coords[:,j],bins=20,histtype='step',lw=2,color=k,label='XYZ'[j])
 y.legend(frameon=False);y.set(title='各方向等宽分箱',xlabel='轴向位置 (Å)',ylabel='水分子数')
 render(fig,'02_初始水氧空间分布')
 obj=dict(total_atoms=c.atom_total,box_A=box,water_model=a.water,water=len(coords),Na=sum(u.element=='Na' for u in c.atom),Cl=sum(u.element=='Cl' for u in c.atom),salt_target_M=.15,components=comps,ffio_sites='ffio_sites' in P('solvated.cms').read_text(errors='ignore'),trajectory=None)
 save(obj,f'# 显式水体系构建\n\n使用 {a.water.upper()}、正交盒、10 Å 缓冲、中和及目标 0.15 M NaCl。盒长为 {box[0]:.3f} × {box[1]:.3f} × {box[2]:.3f} Å，总计 {c.atom_total:,} 个原子，含 {len(coords):,} 个水分子、{obj["Na"]} 个 Na⁺、{obj["Cl"]} 个 Cl⁻。\n\n'+md(comps,list(comps[0]))+'\n两图仅反映初始构型。距离按当前坐标直接计算，未展开周期镜像。CMS 的首个 CT 为全体系，后续为各组分，不应重复计数。未经过动力学平衡。运行前应检查力场赋值。\n')
if a.cmd=='analyze':
 from schrodinger.application.desmond.packages import topo,traj_util
 from schrodinger.structutils.analyze import hbond_iterator
 from scipy.spatial.distance import cdist
 from scipy.cluster.hierarchy import linkage,fcluster
 _,cms,tr=traj_util.read_cms_and_traj(str(a.input))
 if len(tr)<2 or a.stride<1:raise ValueError('Need a real trajectory and stride >=1')
 s=cms.fsys_ct
 def sel(q):return np.array(evaluate_asl(s,q),dtype=int)-1
 prot=sel('protein');lig=sel(a.ligand);wat=sel('water')
 if set(prot)&set(lig):raise ValueError('Overlapping selections')
 elem=np.array([u.atomic_number for u in s.atom]);chg=np.array([u.formal_charge for u in s.atom]);m=np.array([u.atomic_weight for u in s.atom])
 ca=sel('protein and atom.ptype CA');bb=sel('protein and (atom.ptype N,CA,C,O)');L=lig[elem[lig]>1]
 if len(ca)<3 or len(L)<3:raise ValueError('Check ASL')
 def key(u):return f'{u.chain}:{u.pdbres.strip()}{u.resnum}{u.inscode.strip()}'
 res={key(s.atom[i+1]):i for i in ca};idx={i:key(s.atom[i+1]) for i in prot}
 groups={r:[j for j in prot if idx[j]==r and elem[j]>1] for r in res}
 def fit(x,y,ids):
  p=x[ids].mean(0);q=y[ids].mean(0);u,_,v=np.linalg.svd((x[ids]-p).T@(y[ids]-q));u[:,-1]*=np.linalg.det(u@v);return (x-p)@u@v+q
 def rms(x):return np.sqrt(np.mean(np.sum(x*x,axis=-1)))
 def hb(t,ids):
  for u,v in hbond_iterator(t,[int(i)+1 for i in ids]):
   i,j=[getattr(b,'index',b)-1 if not isinstance(b,int) else b-1 for b in (u,v)]
   if i in ids:yield i,j
   elif j in ids:yield j,i
 series=[];aligned=[];freq={k:np.zeros(5) for k in res};ws=set(wat)
 for j,fr in enumerate(tr):
  t=topo.update_ct(s,cms,fr);X=t.getXYZ()
  if j==0:ref=X.copy()
  Y=fit(X,ref,ca);aligned.append(Y[prot])
  h=list(hb(t,set(lig)));direct=[idx[v] for _,v in h if v in idx]
  w={v for _,v in h if v in ws};wa={b.index-1 for i in w for b in t.atom[i+1].getResidue().atom}
  bridges={idx[v] for _,v in hb(t,wa) if v in idx} if wa else set()
  for r,I in groups.items():
   d=cdist(X[I],X[L]);hyd=np.any((d<=4.5)&(elem[I,None]==6)&(elem[L]==6));ionic=np.any((d<=4)&(chg[I,None]*chg[L]<0))
   freq[r]+=[r in direct,hyd,r in bridges,ionic,d.min()<=4.5]
  rg=np.sqrt(np.average(np.sum((X[prot]-np.average(X[prot],axis=0,weights=m[prot]))**2,axis=1),weights=m[prot]))
  series.append(dict(frame=j,time_ps=fr.time,CA_A=rms(Y[ca]-ref[ca]),backbone_A=rms(fit(X,ref,bb)[bb]-ref[bb]),lig_fit_prot_A=rms(Y[L]-ref[L]),lig_fit_lig_A=rms(fit(X,ref,L)[L]-ref[L]),Rg_A=rg,HB=len(direct)))
 F=np.array(aligned);rmsf=F.var(axis=0).sum(axis=1);pmap={v:j for j,v in enumerate(prot)}
 contacts=[];flex=[]
 for r,i in res.items():
  side=[pmap[j] for j in groups[r] if j not in bb]
  contacts.append(dict(residue=r,**dict(zip(['HB_pct','carbon_contact_pct','bridge_pct','ion_pct','contact_pct'],freq[r]*100/len(tr)))))
  flex.append(dict(residue=r,CA_A=np.sqrt(rmsf[pmap[i]]),side_A=np.sqrt(rmsf[side].mean()) if side else None,pocket=bool(freq[r][-1])))
 feat=F[:,[pmap[i] for i in ca]].reshape(len(tr),-1)
 labs=fcluster(linkage(feat,method='average'),t=3,criterion='maxclust')
 for rec,z in zip(series,labs):rec['cluster']=int(z)
 major=np.where(labs==np.bincount(labs).argmax())[0];best=int(major[np.linalg.norm(feat[major]-feat[major].mean(0),axis=1).argmin()])
 t=topo.update_ct(s,cms,tr[best]).extract(sorted(int(i)+1 for i in set(prot)|set(lig)))
 for ext in ['pdb','maegz']:t.write('md_representative_complex.'+ext)
 table('01_rmsd_rg_timeseries',series);table('02_residue_rmsf',flex);table('03_residue_interaction_fractions',contacts)
 fig,x,y=graph('轨迹   /   RMSD 与回转半径')
 for k in ['CA_A','backbone_A','lig_fit_prot_A','lig_fit_lig_A']:x.plot([r['time_ps'] for r in series],[r[k] for r in series],label=k)
 x.legend();x.set(xlabel='ps',ylabel='RMSD (Å)');y.plot([r['time_ps'] for r in series],[r['Rg_A'] for r in series]);y.set(xlabel='ps',ylabel='Rg (Å)');render(fig,'01_RMSD与回转半径随时间变化')
 fig,x,y=graph('残基波动   /   橙色为接触残基')
 for ax,k in [(x,'CA_A'),(y,'side_A')]:
  ax.bar(range(len(flex)),[r[k] or 0 for r in flex],color=['#e97236' if r['pocket'] else '#19627c' for r in flex]);ax.set(xlabel='残基顺序',ylabel=k)
 render(fig,'02_残基RMSF波动与配体接触标记图')
 info=dict(frames=len(tr),representative_frame=best,mean_CA_A=np.mean([r['CA_A'] for r in series]))
 if call('thermal',_env.program(S, 'run'),'thermal_mmgbsa.py',a.input,'-lig_asl',a.ligand,'-step_size',a.stride,'-j','thermal','-HOST','localhost:1','-NJOBS','1'):raise SystemExit('See thermal.txt')
 vals=[dict(frame=i*a.stride,dG_bind=t.property['r_psp_MMGBSA_dG_Bind']) for i,t in enumerate(st.StructureReader('thermal-prime-out.maegz')) if 'r_psp_MMGBSA_dG_Bind' in t.property]
 if len(vals)!=len(range(0,len(tr),a.stride)):raise ValueError('Verify frame mapping before reporting')
 table('04_trajectory_mmgbsa_frames',vals);v=[r['dG_bind'] for r in vals];info.update(mean_dG=np.mean(v),sd_dG=np.std(v,ddof=1) if len(v)>1 else None)
 top=sorted(contacts,key=lambda r:-r['contact_pct'])[:10];fig,x,y=graph('接触维持率与 MM-GBSA')
 x.barh([r['residue'] for r in top],[r['contact_pct'] for r in top]);x.set_xlabel('%');y.plot([r['frame'] for r in vals],v,'o-');y.set(xlabel='Frame',ylabel='kcal/mol');render(fig,'03_关键残基相互作用维持率与多帧MMGBSA图')
 save(info,'# 轨迹分析\n\n'+str(info)+'\n\n不据短轨迹推断收敛。结合能单位 kcal/mol，SD 为样本标准差。\n\n'+md(top,list(top[0]))+md(sorted(flex,key=lambda r:-r['CA_A'])[:10],list(flex[0])))
