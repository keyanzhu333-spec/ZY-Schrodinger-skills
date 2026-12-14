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

def rms(ref, m):
    from rdkit import Chem

    def graph(m):
        g = Chem.RWMol()
        ids = {b.index: g.AddAtom(Chem.Atom(int(b.atomic_number))) for b in heavy(m)}
        for b in heavy(m):
            for v in b.bonded_atoms:
                if v.index in ids and b.index < v.index:
                    g.AddBond(ids[b.index], ids[v.index], Chem.BondType.SINGLE)
        return (g.GetMol(), np.array([b.xyz for b in heavy(m)]))
    g, x = graph(ref)
    h, y = graph(m)
    if len(x) != len(y) or g.GetNumBonds() != h.GetNumBonds():
        return None
    return min((float(np.sqrt(np.mean(np.sum((x - y[list(match)]) ** 2, axis=1)))) for match in h.GetSubstructMatches(g, uniquify=False, maxMatches=10000)), default=None)

def docking(mode, a, out, r, ax, bx, info):
    flex = mode == 'ifd'
    ref = read('reference.maegz')[0] if P('reference.maegz').exists() else None
    rows = []
    prefix = ''
    rr, *ms = read(next(P.cwd().glob('*_pv.maegz')))
    ms.sort(key=lambda m: m.property['r_i_docking_score'])
    for j, m in enumerate(ms, 1):
        row = dict(rank=j, title=m.title, docking_score=m.property['r_i_docking_score'])
        for k in 'gscore emodel energy hbond lipo evdw ecoul erotb esite'.split():
            row[k] = m.property.get('r_i_glide_' + k)
        row['RMSD_A'] = rms(ref, m) if ref else None
        rows.append(row)
    l = ms[0]
    comp = rr.merge(l)
    csvout(out / 'glide_poses_full_scores.csv', rows)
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
    image = 'poses_energy_breakdown.png'
    md += '## Glide ' + a['precision'] + ' 构象与评分项\n\n'
    if ref:
        md += f"首位重对接重原子 RMSD 为 {num(rows[0]['RMSD_A'])} Å。按元素及重原子连接图匹配，枚举至多一万种映射取最小值，固定受体坐标系，不叠合配体。图不匹配则留空。\n\n"
    md += 'evdw 与 ecoul 为范德华和静电能，lipo 为亲脂评分项，各列不能直接相加还原总分。\n\n' + table(rows)
    for panel, keys, ttl in [(ax, ['docking_score', 'gscore'], '对接评分与 Glide GScore'), (bx, ['evdw', 'ecoul', 'lipo'], '范德华、静电与亲脂项')]:
        for j, k in enumerate(keys):
            vals = [z[k] if z[k] != None else np.nan for z in rows]
            bars = panel.bar(x + (j - (len(keys) - 1) / 2) * 0.27, vals, 0.25, color=[blue, orange, green][j], label=k)
            if len(rows) <= 6:
                panel.bar_label(bars, fmt='%.2f', padding=3, fontsize=9)
        panel.set(xticks=x, xlabel='构象排名', title=ttl)
        panel.margins(y=0.18)
        panel.legend(ncol=len(keys), loc='lower center', fontsize=9)
    pic = prefix + 'top1_2D_LID.png'
    lid(rr, l, pic)
    shutil.copy2(pic, out / pic)
    md += '\n## 首位构象相互作用\n\n采用 Schrödinger 氢键与 π–π 几何判据，列出供受体距离和 D–H–A 角或环心距。4 Å 内按残基列最近重原子对，非极性侧链碳与配体碳标作疏水候选，异号形式电荷标作盐桥候选。CSV 保留逐对数据。二维图使用独立默认判据。\n\n'
    md += '、'.join((k + ' ' + str(sum((z['kind'] == k for z in after))) + ' 对' for k in ('重原子', '疏水候选', '氢键', '盐桥候选', 'π–π'))) + '。\n\n' + table(brief(after)) + f'![二维相互作用]({pic})\n'
    return (image, md, rows)
