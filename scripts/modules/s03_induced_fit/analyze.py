import sys as _sys
from pathlib import Path as _Path
_module_dir = _Path(__file__).resolve().parent
_sys.path[:0] = [str(_module_dir), str(_module_dir.parents[1])]
import common_env as _env

import csv, json, shutil, os
from pathlib import Path as P
import numpy as np
from scipy.spatial import cKDTree
from schrodinger import structure as st
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': _env.plot_font().get_name(), 'axes.unicode_minus': False, 'font.size': 11, 'axes.spines.top': False})
blue, orange, green = ('#22548D', '#C15824', '#008574')

def read(f):
    return list(st.StructureReader(str(f)))

def heavy(m):
    return [b for b in m.atom if b.atomic_number > 1]

def key(b):
    return f'{b.chain.strip()}:{b.pdbres.strip()}{b.resnum}{b.inscode.strip()}'

def atom(b):
    return b.pdbname.strip() or b.element + str(b.index)

def num(v):
    return '—' if v is None else f'{v:.3f}' if isinstance(v, float) else str(v)

def table(rows, cols=None):
    if not rows:
        return '未检出\n\n'
    keys = cols or list(rows[0])
    return '|' + '|'.join(keys) + '|\n' + '|---' * len(keys) + '|\n' + ''.join(('|' + '|'.join((num(r[k]) for k in keys)) + '|\n' for r in rows)) + '\n'

def csvout(path, rows):
    with path.open('w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def near(m, xyz, d):
    ats = heavy(m)
    ds = cKDTree(xyz).query([b.xyz for b in ats])[0]
    return sorted({key(b) for b, x in zip(ats, ds) if x <= d})

def distances(r, l):
    from schrodinger.structutils.interactions import hbond, pi
    a, b = (heavy(r), heavy(l))
    rows = []
    for u, js in zip(a, cKDTree([v.xyz for v in b]).query_ball_point([v.xyz for v in a], 4)):
        for j in js:
            v = b[j]
            d = float(np.linalg.norm(np.subtract(u.xyz, v.xyz)))
            kinds = ['重原子']
            if u.element == v.element == 'C' and atom(u) not in ('C', 'CA') and (u.pdbres.strip() in 'ILE LEU VAL MET PRO ALA PHE TYR TRP'.split()):
                kinds += ['疏水候选']
            if u.formal_charge * v.formal_charge < 0:
                kinds += ['盐桥候选']
            for kind in kinds:
                rows.append(dict(residue=key(u), kind=kind, protein=atom(u), ligand=atom(v), distance_A=d, geometry=''))
    for h, acc in hbond.get_hydrogen_bonds(r, st2=l):
        don = list(h.bonded_atoms)[0]
        u, v = (don, acc) if don.structure == r else (acc, don)
        x, y = (np.subtract(don.xyz, h.xyz), np.subtract(acc.xyz, h.xyz))
        ang = np.degrees(np.arccos(np.clip(x @ y / np.linalg.norm(x) / np.linalg.norm(y), -1, 1)))
        rows.append(dict(residue=key(u), kind='氢键', protein=atom(u), ligand=atom(v), distance_A=float(np.linalg.norm(x - y)), geometry=f"{('受体蛋白供氢' if u == don else '配体供氢')} {ang:.1f}°"))
    for pair in pi.find_pi_pi_interactions(r, l):
        rows.append(dict(residue=key(r.atom[pair.ring1.atoms[0]]), kind='π–π', protein='ring', ligand='ring', distance_A=float(np.linalg.norm(np.subtract(pair.ring1.xyz, pair.ring2.xyz))), geometry='面对面' if pair.face_to_face else '边对面'))
    return sorted(rows, key=lambda row: row['distance_A'])

def brief(rows):
    seen = set()
    keep = []
    for row in rows:
        t = (row['kind'], row['residue'])
        if t not in seen or row['kind'] in ('氢键', 'π–π'):
            keep.append(row)
        seen.add(t)
    return keep

def lid(r, l, file):
    from schrodinger.Qt.QtWidgets import QApplication
    from schrodinger.Qt.QtGui import QFontDatabase, QFont
    from schrodinger.ui import sketcher
    app = QApplication.instance() or QApplication(['lid', '-platform', 'offscreen'])
    assert app.platformName() == 'offscreen'
    for n in ['arial', 'arialbd', 'times', 'segoeui', 'cour', 'tahoma']:
        _env.qt_font(n)
    app.setFont(QFont('Arial', 10))
    sk = sketcher.LIDSketcher()
    d = sketcher.sketcherLID(sk.getScene())
    d.setLigand(l)
    d.setReceptor(r)
    d.pullSaltBridges()
    d.pullHBonds()
    d.pullPiInteractions(True, True)
    d.compute()
    from schrodinger.Qt.QtGui import QPainter, QImage
    raw = sk.getQImage(1764, 1580)
    canvas = QImage(1764, 1580, QImage.Format_ARGB32)
    canvas.fill(4294967295)
    painter = QPainter(canvas)
    painter.drawImage((1764 - raw.width()) // 2, (1580 - raw.height()) // 2, raw)
    painter.end()
    assert canvas.save(str(file))

def report(out):
    info = json.loads(P('settings.json').read_text())
    mode = info['protocol']
    a = info['args']
    out = P(out)
    out.mkdir(parents=True, exist_ok=True)
    for pat in ('prepared_receptor.maegz', 'reference.maegz', 'ligand.maegz', '*.in', '*.inp', '*.log', '*_pv.maegz'):
        for f in P.cwd().glob(pat):
            shutil.copy2(f, out / f.name)
    r = read('prepared_receptor.maegz')[0]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(14, 6), layout='constrained')
    for panel in (ax, bx):
        panel.grid(axis='y', alpha=0.15)
        panel.set_axisbelow(True)
    rows = []
    title = {'site': 'SiteMap 口袋排名', 'glide': 'Glide 对接与相互作用', 'ifd': '诱导契合对接与侧链变化'}[mode]
    md = f"# {title}\n\nSchrödinger {info.get('version', 'unknown')} · 输入 {P(a['receptor']).name} · 计算阶段 {info['compute_seconds']} 秒（含排队）。\n\n"
    image, extra, rows = docking(mode, a, out, r, ax, bx, info)
    md += extra
    fig.savefig(out / image, dpi=300)
    plt.close(fig)
    info['results'] = rows
    (out / 'summary.json').write_text(json.dumps(info, ensure_ascii=False, indent=2), encoding='utf8')
    md += f'\n![定量对比]({image})\n\n## 解释边界\n\n这些数值来自指定输入和参数下的计算预测，不能证明实测结合、酶活或药效。空白或破折号表示无对应值。各步命令与计时详见 summary.json。\n'
    (out / '结果汇总.md').write_text(md, encoding='utf8')
    print('Completed', out)

def shifts(r, rr, l):
    xyz = [b.xyz for b in heavy(l)]
    keys = set(near(rr, xyz, 5) + near(r, xyz, 5))

    def group(m, k):
        return {atom(b): np.array(b.xyz) for b in heavy(m) if key(b) == k and atom(b) not in ['CA', 'C', 'N', 'O', 'OXT']}
    rows = []
    for k in sorted(keys):
        u, v = (group(r, k), group(rr, k))
        ds = {n: float(np.linalg.norm(u[n] - v[n])) for n in sorted(u.keys() & v.keys())}
        swaps = {'PHE':[('CD1','CD2'),('CE1','CE2')], 'TYR':[('CD1','CD2'),('CE1','CE2')], 'ASP':[('OD1','OD2')], 'GLU':[('OE1','OE2')], 'ARG':[('NH1','NH2')], 'VAL':[('CG1','CG2')], 'LEU':[('CD1','CD2')]}
        perm = {}
        for left,right in swaps.get(k.split(':')[-1][:3],[]):
            if left in ds and right in ds:
                perm[left],perm[right] = right,left
        alt = {n:float(np.linalg.norm(u[n]-v[perm.get(n,n)])) for n in ds}
        corrected = float(np.sqrt(min(sum(x*x for x in ds.values()),sum(x*x for x in alt.values()))/len(ds))) if ds else None
        rows.append(dict(residue=k, n=len(ds), symmetry_min_A=corrected, rmsd_A=float(np.sqrt(np.mean(np.square(list(ds.values()))))) if ds else None, max_atom=max(ds, key=ds.get) if ds else None, max_shift_A=max(ds.values(), default=None), unmatched=' '.join(sorted(u.keys() ^ v.keys()))))
    return sorted(rows, key=lambda b: -(b['rmsd_A'] or 0))

def docking(mode, a, out, r, ax, bx, info):
    flex = mode == 'ifd'
    ref = read('reference.maegz')[0] if P('reference.maegz').exists() else None
    rows = []
    prefix = 'ifd_'
    source = P('fit-out.maegz') if P('fit-out.maegz').exists() else next(P.cwd().glob('*_ifd.maegz'))
    ms = sorted(read(source), key=lambda m: m.property['r_psp_IFDScore'])
    with st.StructureWriter('ifd_all_complexes.maegz') as writer:
        for j, m in enumerate(ms, 1):
            writer.append(m)
            v = m.property
            score, g = (v['r_psp_IFDScore'], v['r_i_glide_gscore'])
            prime = v.get('r_psp_Prime_Energy')
            rows.append(dict(rank=j, IFDScore=score, GScore=g, Prime_Energy=prime if prime is not None else (score - g) / 0.05, source='CT' if prime is not None else '反算'))
    shutil.copy2('ifd_all_complexes.maegz', out / 'ifd_all_complexes.maegz')
    comp = ms[0]
    ids = [b.index for b in comp.atom if b.resnum == 999 and b.chain.strip() == 'Z']
    if not ids:
        raise ValueError('No Z:999 ligand')
    l = comp.extract(ids)
    rr = comp.extract([b.index for b in comp.atom if b.index not in ids])
    csvout(out / 'ifd_poses_scores.csv', rows)
    for ext in ['pdb', 'maegz']:
        name = prefix + 'top1_complex.' + ext
        comp.write(name)
        shutil.copy2(name, out / name)
    l.write('top1_ligand.sdf')
    shutil.copy2('top1_ligand.sdf', out / 'top1_ligand.sdf')
    after = distances(rr, l)
    info['interactions'] = after
    if after:
        csvout(out / 'top1_residue_interactions.csv', after)
    else:
        (out / 'top1_residue_interactions.csv').write_text('residue,kind,protein,ligand,distance_A,geometry\n', encoding='utf-8-sig')
    md = f"建盒中心 {info['center']} Å。配体 {P(a['ligand']).name}，Epik pH 7 ± 2。按评分升序保留 {len(rows)} 个实际返回构象。\n\n"
    x = np.arange(1, len(rows) + 1)
    image = 'ifd_scores_and_sidechain_rmsd.png'
    md += '## IFD 排名\n\nIFDScore = GScore + 0.05 × Prime Energy。Prime 能量对应优化后的体系，非结合自由能或受体能量差。来源 CT 表示直接读取，反算表示根据打分式恢复。\n\n' + table(rows)
    ss = shifts(r, rr, l)
    info['sidechains'] = ss
    csvout(out / 'pocket_sidechain_shifts.csv', ss)
    md += '## 侧链重原子位移\n\n在原坐标系按链、残基和原子名匹配，取重排前后距最终配体 5 Å 内的残基并集。排除主链，不做单残基拟合，按原子名的 rmsd_A 用于排序，最大位移也按原名计算。symmetry_min_A 额外检查 Phe、Tyr、Asp、Glu、Arg、Val、Leu 侧链等价原子互换并取较小值。无侧链重原子时留空。位移不能单独证明诱导机制。\n\n' + table(ss)
    ranked = sorted((z for z in ss if z['n']),key=lambda z:-z['symmetry_min_A'])
    if ranked:
        best=ranked[0]
        md += f"按等价原子校正后，位移最大的残基为 **{best['residue']}**，侧链 RMSD 为 {best['symmetry_min_A']:.3f} Å。"
        for z in ranked:
            if z['rmsd_A']-z['symmetry_min_A']>0.3:
                md+=f" {z['residue']} 按原子名计算为 {z['rmsd_A']:.3f} Å，考虑等价交换后为 {z['symmetry_min_A']:.3f} Å，不宜直接依据原值判断侧链大幅让位。"
        md+='\n\n'
    initial = l
    baseline = '固定的最终配体姿势'
    if ref and P('prep.maegz').exists():
        prep = read('prep.maegz')[0]
        sel = [b.index for b in prep.atom if b.pdbres.strip()==a.get('cocrystal_res')]
        if sel:
            initial = prep.extract(sel)
            initial.write('initial_cocrystal.maegz')
            shutil.copy2('initial_cocrystal.maegz',out/'initial_cocrystal.maegz')
            baseline = 'PrepWizard 加氢优化后的共晶配体'
    elif ref and any(b.atomic_number==1 for b in ref.atom):
        initial = ref
        baseline = '含氢的输入共晶配体'
    before = distances(r,initial)
    info['before'] = before
    md += '## 接触变化\n\n初始受体搭配' + baseline + '，与最终复合物比较。氢键按残基统计，位姿或氢原子方向改变都会影响结果。\n\n'
    for typ in ('氢键', '重原子', '疏水候选', 'π–π', '盐桥候选'):
        u, v = [{z['residue'] for z in entries if z['kind'] == typ} for entries in (before, after)]
        md += f"- {typ} {len(u)} → {len(v)} 个残基，新增 {'、'.join(sorted(v - u)) or '无'}，消失 {'、'.join(sorted(u - v)) or '无'}。\n"
    md += '\n### 初始接触\n\n' + table(brief(before))
    for panel, k, col in [(ax, 'IFDScore', blue), (ax.twinx(), 'GScore', orange)]:
        panel.plot(x, [z[k] for z in rows], 'o-', c=col)
        panel.set_ylabel(k, color=col)
        panel.tick_params(axis='y', colors=col)
        panel.ticklabel_format(style='plain', useOffset=False, axis='y')
    ax.set(xticks=x, title='诱导契合与对接评分', xlabel='构象排名')
    subset = [z for z in ss if z['n']][:15][::-1]
    bars = bx.barh([z['residue'] for z in subset], [z['rmsd_A'] for z in subset], color=green)
    bx.scatter([z['symmetry_min_A'] for z in subset],[z['residue'] for z in subset],color=orange,edgecolor='white',zorder=5,s=42,label='等价原子校正值')
    bx.legend(loc='lower right')
    bx.bar_label(bars, fmt='%.2f', padding=5)
    bx.margins(x=0.2)
    bx.set(title='按原子名计算的侧链位移（前 15 位）', xlabel='重原子 RMSD (Å)')
    pic = prefix + 'top1_2D_LID.png'
    lid(rr, l, pic)
    shutil.copy2(pic, out / pic)
    md += '\n## 首位构象相互作用\n\n采用 Schrödinger 氢键与 π–π 几何判据，列出供受体距离和 D–H–A 角或环心距。4 Å 内按残基列最近重原子对，非极性侧链碳与配体碳标作疏水候选，异号形式电荷标作盐桥候选。CSV 保留逐对数据。二维图使用独立默认判据。\n\n'
    md += '、'.join((k + ' ' + str(sum((z['kind'] == k for z in after))) + ' 对' for k in ('重原子', '疏水候选', '氢键', '盐桥候选', 'π–π'))) + '。\n\n' + table(brief(after)) + f'![二维相互作用]({pic})\n'
    return (image, md, rows)
