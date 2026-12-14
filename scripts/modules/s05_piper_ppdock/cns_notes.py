"""Append the evidence notes, verifying contacts independently from exported coordinates."""
import json,csv,re
from pathlib import Path as P
import numpy as np
def load(n):return json.loads(P(n+'.json').read_text('utf8'))
def read(n):
    with open(n+'.csv',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def save(n,rows):
    with open(n+'.csv','w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
M=load('summary')
files=M['CNS']['figures']
assert all(P(f).exists() for f in files+[M['CNS']['session']])
doc=P('结果汇总.md')
gallery=f'![总图]({files[-2]})\n\n[矢量文字 PDF]({files[-1]}) · [PyMOL 会话]({M["CNS"]["session"]})\n\n'+ ' · '.join(f'[{i:02}]({v})' for i,v in enumerate(files[:-2],1))+'\n'
if 'refined' in M:
    m=M['refined'];p=M['preparation'];rank=m['rank']
    a,b=p['vhh'],p['ag']
    def contacts(path):
        sides=[]
        for ch in (a,b):
            lines=[l for l in P(path).read_text().splitlines() if l.startswith('ATOM  ') and l[21]==ch and l[16] in ' A' and l[76:78].strip()!='H' and ch+':'+l[22:27].strip() not in p['trim']]
            sides.append(([ch+':'+l[22:27].strip() for l in lines],np.array([[float(l[i:i+8]) for i in (30,38,46)] for l in lines])))
        (u,x),(v,y)=sides
        ds=np.linalg.norm(x[:,None,:]-y[None,:,:],axis=-1)
        result={}
        for i,j in zip(*np.where(ds<4.5)):
            k=(u[i],v[j]);result[k]=min(result.get(k,100),float(ds[i,j]))
        return result
    native=contacts('reference/reference.pdb')
    rigid=contacts('selected_rigid.pdb')
    final=contacts('selected_prime.pdb')
    assert len(native)==m['native_pairs'] and len(set(native)&set(final))==m['recovered']
    assert len(final)==m['residue_pairs'] and sum(d<2 for d in final.values())==m['clash_pairs']
    save('native_recovery',[dict(VHH=k[0],Ag=k[1],CDR=M['CDRs'].get(k[0],'FR'),observed_A=round(d,3),rigid_hit=int(k in rigid),prime_hit=int(k in final)) for k,d in sorted(native.items())])
    interactions=read('refined_interactions')
    ns=len({(r['atom1'].split('.')[0],r['atom2'].split('.')[0]) for r in interactions if r['kind']=='盐桥候选'})
    M['refined']['salt_residue_pairs']=ns
    M['CNS'].update(contact_cutoff_A=4.5,clash_cutoff_A=2,reference_interface_cutoff_A=10,probe_A=1.4,resolution=.1,surface='8 A antigen residue subset; qualitative hydrophobic class',ranking='population, stable ties',comparison='bound redocking; fitted reference-interface CA RMSD')
    title=p['source']
    if title.lower()=='1zvy.pdb':
        title='[1ZVY](https://www.rcsb.org/structure/1ZVY) 单峰驼 D3-L11 VHH 与鸡蛋清溶菌酶（1.63 Å）'
    r=M['rigid_quality'][rank-1]
    md=f"""# PIPER 抗原与纳米抗体回对接

{title}。以抗体 {a} 链为受体、抗原 {b} 链为配体。输入取自同一个共晶，评估结合态回对接。已知晶体界面用于回顾性比较，不能据此推断未知靶点的命中率或亲和力。

**团簇 {rank}** 经两轮 Prime 局部最小化，最近跨链重原子距离从 {r['shortest_A']:.3f} Å 变为 {m['shortest_A']:.3f} Å。精修后恢复晶体的 {m['recovered']}/{m['native_pairs']} 对接触（{m['fnat_4p5']:.1%}），界面 Cα RMSD 为 {m['iCA_RMSD_A']:.3f} Å。碰撞减少不代表重建了完整晶体界面。

{gallery}

## 如何读图

- a 为整体和极性接触。相同数字对应同一跨链原子对，距离为重原子间距。绿色为抗原，钢蓝为抗体框架。橙色虚线优先显示盐桥候选，青色为其他氢键。精修后检出 {m['H_bonds']} 条氢键、{m['salt_atoms']} 对盐桥候选原子（{ns} 对残基）、{m['pi']} 条芳环相关几何记录。不同判据可重叠。
- b 取距任一 CDR 重原子 8 Å 内的抗原完整残基重新生成局部表面。赭色为 Ala、Ile、Leu、Val、Pro、Met、Phe、Trp、Cys，浅蓝为其余残基。截面边缘受取景范围影响，颜色是定性分类。His 包括 HID、HIE。本图不计算静电势。
- c 以圆面积编码双侧 ΔSASA，颜色编码距离小于 2 Å 的残基对数，描边为进入精修的团簇。成员数并列时保留原输出顺序。PIPER 分值无实验能量单位。
- d 为精修模型接触残基间的最短重原子距离。HS 表示同一残基对同时满足两个判据。每格仅显示是否满足，不计多重氢键。

## 全部团簇和精修对照

|团簇|阶段|成员|刚体分数|ΔSASA (Å²)|界面 Cα RMSD (Å)|恢复对数|接触对数|碰撞对数|氢键|盐桥原子对|芳环记录|
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
"""
    for v in M['rigid_quality']+[m]:
        c=M['clusters'][v['rank']-1]
        md+=f"|{v['rank']}|{v['state']}|{c['population']}|{c['energy']}|{v['delta_SASA_A2']:.1f}|{v['iCA_RMSD_A']:.3f}|{v['recovered']}|{v['residue_pairs']}|{v['clash_pairs']}|{v['H_bonds']}|{v['salt_atoms']}|{v['pi']}|\n"
    md+=f"""
## 计算与证据边界

- Schrödinger {M.get('version','unknown')}。原始坐标只留蛋白 ATOM 和空白或 A 交替构象，剔除不完整末端 {', '.join(p['trim']) or '无'}。PrepWizard 分链加氢、补侧链与末端氧，保留 {len(M['disulfides'])} 对二硫键。未补未解析的末端序列，未单独运行 ProtAssign 或水网络优化。重建残基恢复原序列顺序后，BioLuminate report_cdr 以 Chothia 识别 CDR，位点见 cdr_sites.csv。
- PIPER 抗体模式屏蔽非 CDR 区域吸引，{M['options']['rotations']} 次旋转，{len(M['clusters'])} 个团簇，作业等待 {M['jobs'][0]['seconds']} 秒。各单体以 Cα 拟合至刚体姿势，恢复准备时的键级、二硫键及氢。Prime REAL_MIN 对跨链重原子间距小于 5 Å 的残基共 {M['prime']['mobile_atoms']} 个原子弛豫两轮，用时 {M['prime']['seconds']} 秒。表中 Prime 行继承刚体成员数和打分。
- ΔSASA 取游离两侧 SASA 之和减去复合物 SASA，未除以二。用同一姿势含氢结构，Schrödinger calculate_sasa 探针 1.4 Å、分辨率 0.1。以原始实测重原子距另一链小于 10 Å 的 {len(M['interface_sites'])} 个残基的 Cα 做联合最小二乘叠合。原生接触取未补侧链晶体中的跨链重原子距小于 4.5 Å，native_recovery.csv 按残基对列出是否恢复。
- 氢键采用 Schrödinger 判据。盐桥候选要求 Lys/Arg 正电氮距 Asp/Glu 负电氧不超过 4 Å。π–π 按软件判据，阳离子–π 候选按正电氮到环心不超过 6 Å 且侧向偏移不超过 2 Å，同一残基可有多条原子记录。
- 原始刚体用 piper_top_clusters.maegz 与 all_cluster 系列表。恢复准备结构后用 restored_rigid 系列表。精修请看 selected_prime.maegz、refined_pairs.csv、refined_interactions.csv 和 interface_quality.csv。原子属性以 MAEGZ 为准，PDB 用于坐标查看。PyMOL 会话场景依次为 overall、detail、pocket。标注保存在总图 PDF，投影见 projection.json。
"""
else:
    old=doc.read_text('utf8').split('<!-- CNS-BEGIN -->')[0].rstrip()
    z=M['CNS'];d=M['descriptors']
    found=sum(int(r['length']) for r in M['cdr'])
    md=old+f"""

<!-- CNS-BEGIN -->
## 三维结构与斑块的对应关系

{gallery}

同一 Fv 模型的六个环共 {found} 个位点，按 01 表原始编号保留插入码。H3 的区域 AggScore 是 {float(d['H3_AggScore']):.3f}，占全域 {float(d['All_AggScore']):.3f} 的 {z['H3_percent']:.2f}%。该比值描述计算分数的构成，不能换算成发生聚集的概率。

- a 为侧上方整体及抗原结合面俯视图，亮色为六条 CDR。编号中的字母后缀指插入位点。当前模型不含抗原，无法由此判定实际抗原接触。
- b 将 04 表内 {z['n_patch_residues']} 个不同残基的 AggScore 映射至分子表面。同一残基在不同斑块内重复时仅保留一个一致值。橙红为高值，白色包括零分和未列入斑块者，不能视为安全证明。区域分数来自 03 表，不以 04 表局部值之和代替。
- c 按区域分数及长度并排比较。d 左图按正负电斑块的成员残基着色，紫色为两类均有，白色为两类均无，未计算连续静电势。右图每点对应一个斑块，纵轴为斑块评分，与 AggScore 分开解释。
- 可编辑 PyMOL 会话保留 overall、detail、pocket、charge 场景。图上矢量文字见总图 PDF，投影见 projection.json。
"""
    if '4HKZ' in M['template']:
        md+='\n[4HKZ 原始条目](https://www.rcsb.org/structure/4HKZ) 为曲妥珠单抗 Fab 与蛋白 L、蛋白 A 片段的复合物。此处展示同序列模板衍生的 Fv。未验证对 HER2 的影响。\n'
    zrows=[r for r in read('04_residue_contributions') if r['Type']=='hyd' and r['CDR']=='H3' and float(r['AggScore'])>0]
    if zrows:
        md+='\nH3 疏水斑块中的较高分残基包括 '+'、'.join(f"{r['Residue']}（{r['AggScore']}，斑块 {r['Patch']}）" for r in sorted(zrows,key=lambda row:-float(row['AggScore']))[:2])+'。\n'
doc.write_text(md,'utf8')
P('summary.json').write_text(json.dumps(M,ensure_ascii=False,indent=2),'utf8')
