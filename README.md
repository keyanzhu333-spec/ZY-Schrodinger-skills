# ZY-Schrodinger skills

一个 Codex 技能，调用本机已授权的 **Schrödinger 套件**，支持 12 类工作流。命令行负责调度计算与制图，Codex 可结合原生结构、数据表和日志撰写中文报告。

[安装与自检](#安装与自检) · [十二项功能](#十二项功能) · [完整参数与排障](references/cli_parameters.md) · [参考图解读](references/reference_figures_and_benchmarks.md)

![3HTB 五级筛选与共识结果](references/figures/11c_virtual_screening_cns_panel.png)

**如何读这张图**　左上从 60 个输入收窄到 3 个共识候选。右侧蓝色配体来自 Phase 对齐，左下橙色配体来自 Glide SP。两幅图使用不同的姿势，排名只反映本次计算条件。

## 安装与自检

1. 准备 Python 3.10+、已授权的本地 Schrödinger 套件及所需模块。脚本使用套件 `run` 环境中的 NumPy、SciPy、Matplotlib、Pillow、Qt 等，五级筛选还需 RDKit。三维图需可用的开源 PyMOL 与 NumPy。中文统计图建议安装微软雅黑或 Noto Sans CJK SC。Desmond 与 WaterMap 取样需兼容的计算后端。
2. 将含 `SKILL.md` 的仓库根目录完整复制为 `$HOME/.codex/skills/zy-schrodinger-skills/`，也可安装到 `$HOME/.agents/skills/zy-schrodinger-skills/`。Antigravity 可同步到 `$HOME/.gemini/config/skills/zy-schrodinger-skills/`。保留 `agents`、`scripts`、`references`，不需要复制 Git 元数据。重新打开客户端会话，用 `$zy-schrodinger-skills` 调用。也可从仓库根目录直接运行以下命令。
3. 默认自动探测。多套环境并存时，设置 `SCHRODINGER` 指向包含 `run` 的安装根目录，`CNS_PYMOL` 指向开源 PyMOL 可执行文件，`CNS_SCRATCH` 指向可写、无空格的 ASCII 路径。输入结构及工作路径也优先使用纯英文。每个任务使用新的独立工作目录与输出目录。

```shell
python scripts/zy_schrodinger.py list
python scripts/zy_schrodinger.py check-env
python scripts/zy_schrodinger.py glide-dock --help
python scripts/zy_schrodinger.py virtual-screening cns --help
```

`check-env` 默认隐藏绝对路径。加 `--show-paths` 可在本机核查。检测只覆盖入口和工作区，具体模块、许可证、硬件和输入仍需逐项检查。查看帮助会调用本机套件。

## 十二项功能

| 编号 | 命令 | 用途 | 核心输出 |
|---|---|---|---|
| 01 | `pocket-sitemap` | SiteMap 口袋识别 | SiteScore、Dscore、体积与网格中心 |
| 02 | `glide-dock` | Glide SP/XP 对接 | 构象、LID、整体与口袋 3D 总图 |
| 03 | `induced-fit` | IFD 诱导契合 | 刚柔侧链叠合、位移表与 IFDScore |
| 04 | `covalent-dock` | CovDock 共价对接 | 原生键表、局部成键与几何总图 |
| 05 | `piper-ppdock` | PIPER 蛋白对接 | 团簇与接触矩阵，VHH 分支含 Prime 精修和 ΔSASA |
| 06 | `mmgbsa` | Prime MM-GBSA | 重打分、能量拆解与全表，样例 109 列 |
| 07 | `desmond-md` | Desmond 分子动力学 | 显式水盒、Linux 作业脚本、轨迹分析 |
| 08 | `watermap` | WaterMap 水合分析 | 截断受体、作业、位点热力学与评分 |
| 09 | `enzyme-mutation` | 酶突变评估 | 单点评分四象限、双 Cys 两轮几何复核 |
| 10 | `antibody-design` | 抗体或纳米抗体表征 | Fv 建模、CDR 分区与 AggScore 表面 |
| 11 | `virtual-screening` | Glide 与 Phase 虚拟筛选 | 五级漏斗、药效团、Top1 口袋与五面板总图 |
| 12 | `qikprop-admet` | QikProp ADMET | 描述符、中文预警与四宫格，样例 51 列 |

## 快速使用

将示例文件替换为自己的输入。从英文路径下的仓库根目录运行。以下命令会启动计算。

```shell
python scripts/zy_schrodinger.py pocket-sitemap --receptor receptor.pdb --output-dir results/site
python scripts/zy_schrodinger.py qikprop-admet run --input library.csv --work work/admet --out results/admet
```

**自然语言示例**

- 使用 `$zy-schrodinger-skills` 读取现有共晶重对接结果，核对首位 RMSD、氢键和接触表，按 02 样图重绘副本，并注明未复核的字段。
- 使用 `$zy-schrodinger-skills` 先检查当前虚拟筛选库、参照配体和网格是否适合五级筛选，先给出输入缺项和计划。
- 使用 `$zy-schrodinger-skills` 解读已有水盒和作业日志，分开列出已生成文件、缺失轨迹及暂不能得出的结论。

## CNS 参考画廊

15 张未经缩放的原始 PNG 共 24.22 MB。五面板筛选总图见页首。点击下方图片查看细节，比例尺、评分口径与证据限制见[逐图指南](references/reference_figures_and_benchmarks.md)。

| SiteMap · 口袋评分与体积 | Glide · 重对接构象与二维互作 |
|---|---|
| [![SiteMap · 口袋评分与体积](references/figures/01_sitemap_druggability.png)](references/figures/01_sitemap_druggability.png) | [![Glide · 重对接构象与二维互作](references/figures/02_glide_cns_panel.png)](references/figures/02_glide_cns_panel.png) |

| IFD · 侧链重排与打分 | CovDock · 共价键与局部几何 |
|---|---|
| [![IFD · 侧链重排与打分](references/figures/03_ifd_cns_panel.png)](references/figures/03_ifd_cns_panel.png) | [![CovDock · 共价键与局部几何](references/figures/04_covdock_cns_panel.png)](references/figures/04_covdock_cns_panel.png) |

| PIPER · 抗原与纳米抗体界面 | Prime MM-GBSA · 构象与能量分项 |
|---|---|
| [![PIPER · 抗原与纳米抗体界面](references/figures/05_piper_antigen_nanobody_cns_panel.png)](references/figures/05_piper_antigen_nanobody_cns_panel.png) | [![Prime MM-GBSA · 构象与能量分项](references/figures/06_mmgbsa_energy_breakdown.png)](references/figures/06_mmgbsa_energy_breakdown.png) |

| Desmond · 初始水盒 | WaterMap · 截断口袋与取样范围 |
|---|---|
| [![Desmond · 初始水盒](references/figures/07_desmond_waterbox.png)](references/figures/07_desmond_waterbox.png) | [![WaterMap · 截断口袋与取样范围](references/figures/08_watermap_pocket.png)](references/figures/08_watermap_pocket.png) |

| 酶工程 · 单点突变四象限 | 酶工程 · 二硫键几何复核 |
|---|---|
| [![酶工程 · 单点突变四象限](references/figures/09_enzyme_mutation_quadrant.png)](references/figures/09_enzyme_mutation_quadrant.png) | [![酶工程 · 二硫键几何复核](references/figures/09b_disulfide_engineering.png)](references/figures/09b_disulfide_engineering.png) |

| 抗体 Fv · CDR 与 AggScore |
|---|
| [![抗体 Fv · CDR 与 AggScore](references/figures/10_antibody_fv_aggscore_cns_panel.png)](references/figures/10_antibody_fv_aggscore_cns_panel.png) |

| 虚拟筛选 · 五级漏斗 | 虚拟筛选 · 电子药效团叠合 |
|---|---|
| [![虚拟筛选 · 五级漏斗](references/figures/11a_virtual_screening_5stage_funnel.png)](references/figures/11a_virtual_screening_5stage_funnel.png) | [![虚拟筛选 · 电子药效团叠合](references/figures/11b_epharmacophore_3d_overlay.png)](references/figures/11b_epharmacophore_3d_overlay.png) |

| QikProp · ADMET 四宫格 |
|---|
| [![QikProp · ADMET 四宫格](references/figures/12_qikprop_admet_quadrant.png)](references/figures/12_qikprop_admet_quadrant.png) |


## 证据与许可

样图来自本项目既有计算结果，CNS 仅指多面板制图风格。图集不含可复算的全部原始结构或作业。对接、能量、聚集与 ADMET 读数均为计算预测。体外、细胞、动物和临床结论需各自的独立证据。

本仓库原创封装与文档采用 [MIT 许可](LICENSE)。不含 Schrödinger、PyMOL 软件本体、许可证或商业授权。第三方数据、图中原生软件输出和商标依各自条款使用。公开再分发或投稿前应核对适用许可与引用要求。作业日志和结果可能含本机路径及专有输入，请保存在仓库之外。
