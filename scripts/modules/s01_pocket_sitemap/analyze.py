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
    shutil.copy2('site_out.maegz', out / 'sitemap_out.maegz')
    sites = sorted([m for m in read('site_out.maegz') if m.property.get('i_sitemap_size')], key=lambda m: -m.property['r_sitemap_SiteScore'])
    r.write('protein.pdb')
    lines = [x for x in P('protein.pdb').read_text().splitlines() if not x.startswith(('END', 'MASTER'))]
    serial = max((int(x[6:11]) for x in lines if x.startswith(('ATOM', 'HETATM')))) + 1
    for rank, m in enumerate(sites, 1):
        vals = {k[10:]: v for k, v in m.property.items() if k.startswith(('r_sitemap_', 'i_sitemap_'))}
        xyz = m.getXYZ()
        c = xyz.mean(axis=0)
        d = vals['Dscore']
        rows.append(dict(rank=rank, **vals, grade='高' if d >= 1 else '中等' if d >= 0.8 else '浅表或难成药', X=c[0], Y=c[1], Z=c[2], GRID_CENTER=','.join(('%.6f' % x for x in c)), inner_A=10, outer_A=max(25, int(np.ceil(2 * abs(xyz - c).max() + 8))), near35=' '.join(near(r, xyz, 3.5)), near50=' '.join(near(r, xyz, 5))))
        for j, (x, y, z) in enumerate([c, *xyz]):
            lines.append(f"HETATM{serial:5}  C   {('SPT' if j else 'CTR')} P{rank:4}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C  ")
            serial += 1
    (out / 'receptor_with_pocket_centers.pdb').write_text('\n'.join(lines) + '\nEND\n')
    csvout(out / 'pockets_metrics.csv', rows)
    md += '按 SiteScore 降序。Dscore ≥ 1.0 为高，0.8 至 1.0（不含）为中等，更低归入浅表或难成药组。阈值仅作筛选参考。体积单位 Å³。\n\n' + table(rows, 'rank SiteScore Dscore grade size volume exposure enclosure contact phobic philic balance don/acc'.split())
    md += '## 建盒与残基\n\n优先检查 1 号口袋。中心取全部位点球坐标均值。内盒 10 Å，外盒按最大轴向半径加 4 Å 余量取直径，至少 25 Å，需结合配体尺寸复核。PDB 中 CTR 为中心，SPT 为位点球，均为可视化伪原子。距离以最近位点球到残基重原子计算。\n\n'
    for row in rows:
        md += '### 位点 {rank}\n\nGRID_CENTER {GRID_CENTER} · 外盒边长 {outer_A} Å\n\n- 3.5 Å 内 {near35}\n- 5.0 Å 内 {near50}\n\n'.format(**row)
    x = np.arange(1, len(rows) + 1)
    for k, delta, color in [('SiteScore', -0.19, blue), ('Dscore', 0.19, orange)]:
        bars = ax.bar(x + delta, [v[k] for v in rows], 0.37, color=color, label=k)
        ax.bar_label(bars, fmt='%.2f', padding=3, fontsize=9)
    for h in [0.8, 1]:
        ax.axhline(h, color='#546978', ls='--', lw=1)
    ax.set(xticks=x, xlabel='口袋排名', title='位点评分与成药性参考线（0.8 / 1.0）')
    ax.margins(y=0.25)
    ax.legend(ncol=2)
    bars = bx.bar(x, [v['volume'] for v in rows], 0.53, color='#B8D3E7', label='体积')
    bx.bar_label(bars, fmt='%.1f', padding=3)
    twin = bx.twinx()
    for k, col, label in [('phobic', orange, '疏水'), ('philic', green, '亲水')]:
        twin.plot(x, [v[k] for v in rows], 'o-', color=col, label=label)
    twin.set_ylabel('亲疏水指标')
    twin.margins(y=0.3)
    twin.legend(ncol=2, loc='upper right')
    bx.set(xticks=x, xlabel='口袋排名', ylabel='体积 (Å³)', title='口袋体积与亲疏水特征')
    bx.margins(y=0.25)
    image = '口袋可成药性与体积对比图.png'
    fig.savefig(out / image, dpi=300)
    plt.close(fig)
    info['results'] = rows
    (out / 'summary.json').write_text(json.dumps(info, ensure_ascii=False, indent=2), encoding='utf8')
    md += f'\n![定量对比]({image})\n\n## 解释边界\n\n这些数值来自指定输入和参数下的计算预测，不能证明实测结合、酶活或药效。空白或破折号表示无对应值。各步命令与计时详见 summary.json。\n'
    (out / '结果汇总.md').write_text(md, encoding='utf8')
    print('Completed', out)
