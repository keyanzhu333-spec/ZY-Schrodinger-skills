"""Rebuild the figure set from the archived calculation, without modifying chemistry."""

import sys as _sys
from pathlib import Path as _Path
_module_dir = _Path(__file__).resolve().parent
_sys.path[:0] = [str(_module_dir), str(_module_dir.parents[1])]
import common_env as _env

import csv, json, os, sys, tempfile, subprocess, shutil
from pathlib import Path as P

MODES = ['glide','ifd','covdock']
NAMES=[
 ['整体复合物结构图','整体与局部互作放大联动图','局部三维口袋表面图','构象能量分项拆解图','Glide分子对接'],
 ['IFD整体复合物结构图','整体与诱导侧链重排局部放大图','局部三维柔性口袋表面图','口袋残基柔性位移与IFD打分图','IFD柔性诱导对接'],
 ['共价复合物整体结构图','整体与共价成键局部放大图','局部三维共价口袋表面图','共价构象亲和力与键长几何图','CovDock共价对接']]
HERE=P(__file__).resolve().parent

def prepare(out,work,i):
    from schrodinger import structure as st
    def read(name):
        path=work/name
        shutil.copyfile(out/name,path)
        return next(iter(st.StructureReader(str(path))))
    def rows(name):
        with (out/name).open(encoding='utf-8-sig',newline='') as f:
            return list(csv.DictReader(f))
    prefix=['','ifd_','covdock_'][i]
    t=read(prefix+'top1_complex.maegz')
    scores=rows(['glide_poses_full_scores.csv','ifd_poses_scores.csv','covdock_poses.csv'][i])
    shifts=rows('pocket_sidechain_shifts.csv') if i==1 else []
    if i==2:
        from schrodinger.structutils import analyze
        # CovDock's r_i_docking_score duplicates affinity. Use the score-stage
        # docking score including the state penalty, not Glide GScore.
        shutil.copyfile(out/'covdock_poses.maegz',work/'products.maegz')
        products=list(st.StructureReader(str(work/'products.maegz')))
        if len(products)!=len(scores):raise ValueError('CovDock product count mismatch')
        for row,product in zip(scores,products):
            props=product.property
            if abs(float(row['cdock_affinity'])-props['r_cdock_cdock_affinity'])>1.e-5:
                raise ValueError('Archived covalent products and score ranks differ')
            row['docking_score']=props.get('r_i_score_docking_score')
        ids=set(analyze.evaluate_asl(t,'fillres atom.i_cdock_ligand_atom 1'))
        links=[b for b in t.bond if (b.atom1.index in ids)!=(b.atom2.index in ids)]
        if len(links)!=1: raise ValueError('Expected one CovDock linkage')
        if links[0].order!=1: raise ValueError('Non-single linkage requires a separate representation')
        contacts=[]
        for z in rows('covalent_and_noncovalent_contacts.csv'):
            if z['rank']!='1' or '.' not in z['atom1'] or '.' not in z['atom2']:continue
            k,a=z['atom1'].rsplit('.',1)
            contacts.append(dict(residue=k,protein=a,ligand=z['atom2'].rsplit('.',1)[1],kind=z['kind'],distance_A=z['distance_A']))
    else:
        contacts=rows('top1_residue_interactions.csv')
        if i==1:
            ids={b.index for b in t.atom if b.resnum==999 and b.chain.strip()=='Z'}
            read('prepared_receptor.maegz').write(str(work/'initial.pdb'))
        else:
            lig=read('top1_ligand.sdf')
            ids=set(range(t.atom_total-lig.atom_total+1,t.atom_total+1))
            import numpy as np
            if not np.allclose(t.getXYZ()[-lig.atom_total:],lig.getXYZ(),atol=.002):
                raise ValueError('Glide ligand order mismatch')
            if (out/'reference.maegz').is_file():
                read('reference.maegz').write(str(work/'crystal.pdb'))
    if not ids:raise ValueError('No ligand found')
    t.extract(sorted(ids)).write(str(work/'lig.pdb'))
    t.extract([b.index for b in t.atom if b.index not in ids]).write(str(work/'rec.pdb'))
    shutil.copyfile(out/(prefix+'top1_2D_LID.png'),work/'lid.png')
    cfg=dict(i=i,scores=scores,shifts=shifts,contacts=contacts)
    (work/'cfg.json').write_text(json.dumps(cfg),encoding='utf8')
    return cfg

def ray(work):
    exe=_env.require_pymol()
    env={k:v for k,v in os.environ.items() if k.upper() not in ('PYTHONHOME','PYTHONPATH','PYMOL_PATH','QT_PLUGIN_PATH','QT_QPA_PLATFORM_PLUGIN_PATH')}
    env['PATH']=str(exe.parent)+os.pathsep+os.pathsep.join(x for x in env['PATH'].split(os.pathsep) if 'schrodinger' not in x.lower())
    env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1')
    shutil.copyfile(HERE/'cns_ray.py',work/'draw.py')
    log=work/'ray.log'
    with log.open('wb') as f:
        r=subprocess.run([str(exe),'-cq','draw.py'],env=env,cwd=work,stdout=f,stderr=subprocess.STDOUT,timeout=2400)
    if r.returncode or not (work/'view.json').exists():
        raise RuntimeError(f'PyMOL failed in {work}\n'+log.read_text('utf8',errors='replace')[-2500:])

def render(out,mode):
    out=P(out).resolve()
    base=_env.work_root()
    if not str(base).isascii(): raise ValueError('Set CNS_SCRATCH to an ASCII path')
    base.mkdir(exist_ok=True,parents=True)
    i=MODES.index(mode)
    w=P(tempfile.mkdtemp(dir=base,prefix='cns_'))
    print('CNS work',w,flush=True)
    os.environ.setdefault('MPLCONFIGDIR',str(w/'mpl'))
    cfg=prepare(out,w,i)
    ray(w)
    from cns_plate import compose
    compose(w,cfg)
    publish(out,w,i)

def publish(out,w,i):
    from PIL import Image
    names=NAMES[i]
    files=[f'3D_0{k+1}_'+names[k]+'.png' for k in range(3)]+['04_CNS'+names[3]+'.png']
    title='CNS_00_'+names[4]+'多面板发表级总图'
    files.extend([title+'.'+ext for ext in ('png','pdf','svg')])
    files.append(MODES[i]+'_top1_cns.pse')
    src=['whole_panel.png','zoom_panel.png','surface_panel.png','stats_panel.png','plate.png','plate.pdf','plate.svg','scene.pse']
    view=json.loads((w/'view.json').read_text())
    for f in src:
        if not (w/f).stat().st_size:raise ValueError(f)
        if f.endswith('.png'):
            with Image.open(w/f) as im:
                if im.width<2200 or im.height<1650 or im.info.get('dpi',[0])[0]<599:raise ValueError(f)
                im.verify()
    summary=json.loads((out/'summary.json').read_text('utf-8-sig'))
    summary['cns_3d']=dict(files=files,protein_contact_A=4.5,pocket_cut_A=6.5,hydropathy='Kyte-Doolittle [-4.5, 4.5]',dpi=600,
        scenes=['Whole','Detail','Pocket'],projection='orthographic',graphics='PyMOL software ray tracing; Matplotlib labels, charts and layout',
        pose_source=['top1_complex.maegz','ifd_top1_complex.maegz','covdock_top1_complex.maegz'][i],
        structure_view=view)
    if i==2:
        summary['cns_3d']['r_i_score_docking_score']=[z.get('docking_score') for z in json.loads((w/'cfg.json').read_text())['scores']]
    marker='<!-- CNS-3D-START -->'
    end='<!-- CNS-3D-END -->'
    report=(out/'结果汇总.md').read_text('utf-8-sig')
    if marker in report:
        if end not in report:raise ValueError('Incomplete existing CNS block')
        report=report.split(marker,1)[0].rstrip()+'\n'+report.split(end,1)[1]
    text='## 三维结构与定量结果\n\n'
    if i==0:
        text+='橙色为首位对接姿势。'
        if (w/'crystal.pdb').exists():text+='浅青灰为原共晶配体，采用受体原坐标系。'
        text+='图中仅列出有坐标支持的代表性口袋残基。分项按原始表分别作图，不能直接相加还原总评分。\n\n'
    elif i==1:
        text+='整体图青色表示以最终配体为中心的 5 Å 近邻，用于标示精修范围，不等同于每轮 Prime 实际移动的残基清单。浅灰为初始受体，深蓝为 IFD 受体，采用共同坐标系。棒棒糖图按等价原子校正后的侧链重原子 RMSD 排序，高亮超过 0.8 Å 的残基。原子名对应的原值仍保留在原表中。\n\n'
    else:
        text+='品红圆柱对应原生 MAE 键表中的跨分子单键。图中以两位小数标注键长，精确值见 covdock_poses.csv。图中 Docking score 取 covdock_poses.maegz 的重打分阶段 r_i_score_docking_score，包含状态惩罚项。表格中的 glide_gscore 单独保留。计算结果不能证明实测反应性或亲和力。\n\n'
    if i==1:
        changed=[z for z in json.loads((w/'cfg.json').read_text())['shifts'] if z.get('symmetry_min_A') and z.get('rmsd_A') and float(z['rmsd_A'])-float(z['symmetry_min_A'])>.3]
        for z in changed:
            text+=f"{z['residue']} 按原子名为 {float(z['rmsd_A']):.3f} Å，等价原子校正后为 {float(z['symmetry_min_A']):.3f} Å。\n\n"
    for z in view['links']:
        text+=f"{z['res']} {z['atom']}—{z['lig']} 为{'共价单键' if z['cov'] else '氢键'}，重原子间距 {z['length']:.3f} Å。\n\n"
    text+='显示副本去氢，替代构象保留空白及 A 位点。整体视图中淡化了遮挡配体的前景飘带。局部图的青色虚线表示由原始接触表与坐标共同核验的氢键，距离按供受体重原子计算。表面图取配体周围 6.5 Å 内受体重原子，沿观察方向切开前壁并对保留的连通部分重建表面。颜色表示 Kyte–Doolittle 残基疏水性，蓝色亲水，棕色疏水。切面仅用于展示，不用于计算腔体体积。\n\n'
    text+='![多面板总图]('+files[4]+')\n\n[PDF 总图]('+files[5]+') · [SVG 总图]('+files[6]+') · [PyMOL 会话]('+files[7]+')\n\n'
    for name,fn in zip(names,files[:4]):text+='### '+name+'\n\n!['+name+']('+fn+')\n\n'
    (w/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf8')
    (w/'结果汇总.md').write_text(report.rstrip()+'\n\n'+marker+'\n'+text+end+'\n',encoding='utf8')
    for f,dest in zip(src+['summary.json','结果汇总.md'],files+['summary.json','结果汇总.md']):
        incoming=out/(dest+'.cns-tmp')
        shutil.copyfile(w/f,incoming)
        os.replace(incoming,out/dest)
    print('CNS figures saved:',out,flush=True)

if __name__=='__main__':
    render(sys.argv[1],sys.argv[2])
