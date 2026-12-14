import sys as _sys
from pathlib import Path as _Path
_module_dir = _Path(__file__).resolve().parent
_sys.path[:0] = [str(_module_dir), str(_module_dir.parents[1])]
import common_env as _env

from core import *
a=start('setup run analyze score')
if a.cmd=='setup':
 s=next(st.StructureReader(str(a.input)));ids=evaluate_asl(s,a.ligand)
 assert 0<len(ids)<s.atom_total
 s.extract(ids).write('ligand.mae');s.deleteAtoms(ids);s.write('protein.mae')
 if call('setup_log',_env.program(S, 'utilities/create_wm_job'),'-protein','protein.mae','-ligand','ligand.mae','-JOBNAME','pocket','-cpu','1','-do_not_run'):raise SystemExit(1)
if a.cmd=='run':
 if a.input.parent!=P.cwd() or a.extra.parent!=P.cwd():raise ValueError('Run from setup work directory')
 if call('wm_launch',_env.program(S, 'watermap'),'-JOBNAME','pocket','-m',a.extra.name,a.input.name,'-cpu','1','-HOST','localhost:1','-WAIT') or not P('pocket_wm.maegz').exists():raise SystemExit('No water map. Inspect pocket_multisim.log and wm_launch.txt.')
if a.cmd=='setup':
 s=next(st.StructureReader(str(a.input)));rows=pocket(s,ids)
 trunc,lig,*rest=list(st.StructureReader('pocket-in.maegz'))
 trunc.write('truncated_receptor.maegz');trunc.write('truncated_receptor.pdb');lig.write('sampling_coordinates.maegz')
 table('receptor_ligand_distances',rows)
 ref={(r.chain,r.resnum,r.pdbres.strip()) for r in trunc.residue}
 details=[dict(chain=r.chain,number=r.resnum,residue=r.pdbres.strip(),retained=(r.chain,r.resnum,r.pdbres.strip()) in ref,atoms=len(list(r.atom))) for r in s.residue if not any(x.index in ids for x in r.atom)]
 table('truncation_audit',details)
 close=[r for r in rows if r['distance_A']<=6]
 save(dict(truncated_atoms=trunc.atom_total,ligand_atoms=lig.atom_total,original_receptor_atoms=s.atom_total-len(ids),near_6A=close,hydration_sites=None),'# WaterMap 作业准备\n\n'+f'受体从 {s.atom_total-len(ids)} 个原子截断为 {trunc.atom_total} 个原子。取样配体有 {lig.atom_total} 个原子。默认截断半径 20 Å，取样区域 10 Å，生产段设置 2 ns。pocket-in.maegz 包含平移到同一坐标系的受体与取样配体，原始 ligand.mae 不能直接与平移后的受体叠加。\n\n## 距配体 6 Å 内的残基\n\n'+md(close,list(rows[0]))+'\n距离和原子对数均按重原子计。它们只说明几何邻近，不能确定水位点是否存在。取得水图后，先核实配体坐标与水图一致，再核查 ΔG ≥ 2 kcal/mol 的位点是否可由取代基占据，逐一检查负 ΔG 水的桥接网络。不据此表直接建议置换任何水。\n')
 fig,x,y=graph('WaterMap 作业准备   /   取样范围与口袋几何')
 for t,k,label,size in [(trunc,'#5090ad','截断受体',5),(lig,'#ef7b39','取样配体',36)]:
  xyz=np.array([u.xyz for u in t.atom if u.atomic_number>1]);x.scatter(*xyz[:,:2].T,s=size,color=k,label=label,alpha=.8)
 x.set_aspect('equal');x.legend(frameon=False);x.set(title='取样坐标 XY 投影',xlabel='X (Å)',ylabel='Y (Å)')
 bars=y.barh([r['residue'] for r in rows[:12]],[r['distance_A'] for r in rows[:12]],color='#13857f');y.bar_label(bars,fmt='%.2f',padding=4);y.invert_yaxis();y.margins(x=.14);y.set(title='距配体最近的 12 个残基',xlabel='重原子最短距离 (Å)')
 render(fig,'01_取样坐标与口袋邻近残基')
 fig,x,y=graph('WaterMap 输入核查   /   静态接触与截断范围')
 for k,color in [(6,'#91c7d4'),(4,'#224c77')]:x.barh([r['residue'] for r in close],[r[f'pairs_{k}A'] for r in close],color=color,label=f'≤ {k} Å')
 x.invert_yaxis();x.legend(frameon=False);x.set(title='配体与残基的重原子对数',xlabel='原子对数')
 y.plot([r['distance_A'] for r in rows],np.arange(1,len(rows)+1),color='#10887d',lw=3)
 for k in (6,10,20):y.axvline(k,ls='--',label=f'{k} Å')
 y.legend(frameon=False);y.set(title='按最近距离累计的受体残基数',xlabel='距配体 (Å)',ylabel='累计残基数')
 render(fig,'02_口袋接触与距离累计图')
if a.cmd=='score':
 if not a.extra:raise ValueError('--extra ligand file required')
 if call('score',_env.program(S, 'utilities/ch_watermap_score'),a.input,a.extra,'scored.maegz','-s') or not P('scored.maegz').exists():raise SystemExit('No scores')
if a.cmd=='analyze':
 if not a.extra:raise ValueError('--extra aligned ligand required')
 lig=next(st.StructureReader(str(a.extra)));xyz=np.array([u.xyz for u in lig.atom if u.atomic_number>1])
 wm=next((t for t in st.StructureReader(str(a.input)) if t.property.get('s_watermap_type')=='watermap'),None)
 if wm is None:raise ValueError('No computed watermap CT found. A setup file is not a hydration map.')
 rows=[]
 for u in wm.atom:
  p=u.property
  if 'r_watermap_potential_energy' not in p:continue
  h=p['r_watermap_potential_energy']+19.67;e=p['r_watermap_entropy'];g=h+e
  u.property['r_m_pdb_tfactor']=g
  rows.append(dict(site=u.index,occupancy=p.get('r_watermap_occupancy'),dH=h,minus_TdS=e,dG=g,HB_PW=p.get('r_watermap_hbond_pw'),HB_WW=p.get('r_watermap_hbond_ww'),distance_A=np.linalg.norm(xyz-u.xyz,axis=1).min(),category='高能候选' if g>=2 else '中等' if g>=0 else '稳定',**{k:v for k,v in p.items() if 'watermap' in k}))
 if not rows:raise ValueError('No WaterMap energy properties')
 wm.write('hydration_sites.maegz');wm.write('hydration_sites_bfactor_dG.pdb')
 table('hydration_sites_thermodynamics',rows);save(rows,'# 水合位点热力学\n\n按本版 WM_mae_to_PDB.py 的能量基准，单位 kcal/mol。空白属性未获取。高能位点仍须核对几何与桥接网络。\n\n'+md(rows,list(rows[0])[:9]))
 fig,x,y=graph('WaterMap   /   水合位点热力学')
 for j,k in enumerate(['dH','minus_TdS','dG']):x.bar(np.arange(len(rows))+.26*(j-1),[r[k] for r in rows],width=.26,label=k)
 x.legend();x.set(xlabel='位点顺序（从 0 开始）',ylabel='kcal/mol');y.scatter([r['dH'] for r in rows],[r['minus_TdS'] for r in rows],c=[r['dG'] for r in rows],cmap='coolwarm');y.set(xlabel='ΔH',ylabel='−TΔS');render(fig,'口袋水合位点热力学分解图')
