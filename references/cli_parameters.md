# Schrödinger命令与排障手册

[返回首页](../README.md) · [逐图核对](reference_figures_and_benchmarks.md)

调用本机已授权的 Schrödinger 套件。命令均从技能根目录执行。其他目录可将 `scripts/zy_schrodinger.py` 替换为绝对路径。示例文件名表示待提供输入。执行前核实结构身份、实际链号、坐标、选择表达式、授权与资源。

## 环境与路径

```shell
python scripts/zy_schrodinger.py list
python scripts/zy_schrodinger.py check-env --show-paths
python scripts/zy_schrodinger.py desmond-md analyze --help
```

| 项目 | 检测顺序和处理方式 |
|---|---|
| 套件 | `SCHRODINGER`、`SCHRODINGER_HOME`，再搜索常见安装目录。自动匹配时按检测到的版本号从高到低选择。显式路径无效会报错。|
| 平台 | Windows 检查 C、D、E 盘 Program Files 和系统 ProgramFiles，入口为 run.exe。Linux/macOS 检查 /opt、/usr/local、主目录等，macOS 另查 Applications，入口为 run。不同平台的组件与 GPU 支持需在当地核实。|
| PyMOL | `CNS_PYMOL`、`PYMOL_BIN`、PATH，继而查找常见 Conda、开源安装目录及 Windows 本地固定磁盘上的候选。多版本共存时显式指定可执行文件。检测不验证发行版或许可证。|
| 暂存区 | `CNS_SCRATCH` 优先，默认尝试用户目录下的 sch_jobs 和系统临时目录。仅使用可写、ASCII、无空格路径。需要 `--work` 或 `--scratch` 的命令仍需显式传参。|
| 状态 | `list` 无需套件。`check-env` 默认脱敏，三项齐全返回 0，缺项返回 1。缺 PyMOL 时仍可运行无需渲染的工作流。透传模块的退出码，非零时先检查现场。|

- 01–03 用 `--work-root` 指定暂存根目录，默认在探测路径下新建任务目录。04–06 需要 `--scratch`。上述六项均以 `--output-dir` 指定独立输出。
- 07–09 常规模式在 `--work` 中读写。10–12 另需 `--out`。保留日志与原生结构，CSV 用 UTF-8 或 UTF-8 BOM 读取。输出中可能包含私有路径，不应直接加入公开仓库。
- 计算前优先将全部结构文件、网格、关联作业和轨迹放入无空格英文目录。套件的原生读取器可能把中文路径误报为文件不存在。每项任务单独新建目录，避免覆盖旧文件。复用前复制一份完整快照。
- 02–04 自动启动 PyMOL，`--cns-only OUT` 可仅重绘。02–03 的 `--report-only WORK --output-dir NEW` 从含 settings.json 的工作目录重建报告。04–06 的 `--resume JOB` 需保留原命令参数，并提供成功作业的 job.json 及完整计算中间文件。07 的 build 和 09 的 scan、disulfide 可用 `--reuse` 复用经核实的同输入同参数结果。

## 命令清单

### 01　`pocket-sitemap` · SiteMap 口袋识别

```shell
python scripts/zy_schrodinger.py pocket-sitemap --receptor receptor.pdb --maxsites 5 --output-dir results/site
```

提供单个受体。`--maxsites` 默认为 5，`--skip-prep` 仅用于已准备的输入。查看 CSV、口袋 PDB/MAEGZ 及中心坐标，检查目标位点有没有被共晶组分占据。

### 02　`glide-dock` · Glide SP/XP 对接

```shell
python scripts/zy_schrodinger.py glide-dock --receptor complex.pdb --ligand ligand.sdf --cocrystal-res LIG --precision SP --poses 8 --output-dir results/glide
```

配体可传文件或 `smiles:` 字符串。`--center X,Y,Z`、`--residues A:99,A:102` 和 `--cocrystal-res LIG` 三选一，省略时取 SiteMap 候选。共晶残基名须唯一。检查 `glide_poses_full_scores.csv`、`top1_complex.maegz` 和 LID。只有有效参照及原子对应时才解释 RMSD。

### 03　`induced-fit` · IFD 诱导契合

```shell
python scripts/zy_schrodinger.py induced-fit --receptor complex.pdb --ligand ligand.sdf --cocrystal-res LIG --poses 3 --output-dir results/ifd
```

口袋选择同 02，默认 3 个姿势。核对 `ifd_poses_scores.csv`、`pocket_sidechain_shifts.csv` 和起始受体。检查侧链等价原子、缺失位点和参考坐标。IFDScore 与普通 Glide 分值不能混排。

### 04　`covalent-dock` · CovDock 共价对接

```shell
python scripts/zy_schrodinger.py covalent-dock --receptor receptor.pdb --ligand ligand.sdf --residue A:50 --reaction "Michael Addition" --mode enrichment --poses 5 --scratch work --output-dir results/cov
```

`--residue` 用链号和残基编号，`--reaction` 接收命名反应或 .cdock 文件。必须按实际化学体系替换示例。`--prepared` 跳过受体准备。`leadopt`、`score` 和 `attach` 的属性覆盖不同，完整示例采用 `enrichment`。检查 `covdock_poses.csv`、原生产品和跨界键数。

### 05　`piper-ppdock` · PIPER 蛋白对接

```shell
python scripts/zy_schrodinger.py piper-ppdock --receptor protein.pdb --ligand partner.pdb --receptor-chains A --ligand-chains B --scratch work --output-dir results/pp
```

通用入口仅保留所选链的 ATOM 记录，链冲突会重命名。`--rotations` 默认 1000，`--poses` 默认 10。可选 `--antibody`、`--constraints`、`--coeffs`、`--attract-receptor` 和 `--repel-receptor`。先检查 `piper_clusters_ranking.csv` 与碰撞。抗体标志本身不执行下列共晶回对接验证。

**有晶体参照的单链 VHH 与单链抗原**

```shell
python scripts/zy_schrodinger.py piper-ppdock prepare-vhh complex.pdb work/vhh --vhh A --ag B
python scripts/zy_schrodinger.py piper-ppdock validate-vhh work/vhh --refine 1
python scripts/zy_schrodinger.py piper-ppdock cns-only work/vhh/result
```

先按结构核对链号、末端与二硫键。首步要求工作目录尚不存在，`--trim` 只用于已核实的残缺末端。`--refine 1` 按富集排序选首团簇，0 只验证，−1 含已知界面信息，属于回顾性选择。查两轮 Prime 收敛记录、`interface_quality.csv`、`selected_prime.maegz`、`reference/reference.pdb` 和接触恢复表。ΔSASA 为两侧游离 SASA 之和减复合物 SASA。没有参考时不要给出参考接触恢复率。

### 06　`mmgbsa` · Prime MM-GBSA

```shell
python scripts/zy_schrodinger.py mmgbsa --pv poses_pv.maegz --flex-dist 0 --scratch work --output-dir results/mm
```

PV 首条为受体，之后为配体。也可用 `--receptor` 与 `--ligand` 输入已对齐结构。`--flex-dist` 为受体局部柔性距离，默认 0。按原姿势编号核对全表、首位结构和总能量，注明张力及是否启用局部柔性。

### 07　`desmond-md` · Desmond 分子动力学

```shell
python scripts/zy_schrodinger.py desmond-md build complex.maegz --work work/md_build --water spc
```

`build` 支持 `spc` 或 `tip3p`，检查 `solvated.cms`、组分、盒长及 `ffio_sites`。`simulate` 会写入 `short.msj`、`short.cfg` 与 `linux.sh` 并尝试本地提交，需先确认后端和资源。5 ps 弛豫和 20 ps 短测不能证明收敛。`analyze` 需要已处理周期边界的真实 CMS 与关联轨迹，按 Cα 对齐，输出 RMSD、RMSF、接触与聚类，`--stride` 仅控制多帧 MM-GBSA。

```shell
python scripts/zy_schrodinger.py desmond-md simulate work/md_build/solvated.cms --work work/md_run
python scripts/zy_schrodinger.py desmond-md analyze run-out.cms --work work/md_analysis --ligand "chain.name L" --stride 5
```

如果本机没有可用后端，保留生成的输入文件及日志。在有相应授权和资源的 Linux 环境核实配置后才运行 `bash linux.sh`。未生成轨迹时停止于作业准备。

### 08　`watermap` · WaterMap 水合分析

```shell
python scripts/zy_schrodinger.py watermap setup complex.maegz --ligand "chain.name L" --work work/wm
```

`setup` 输出 `pocket-in.maegz` 和 `pocket.msj`。`run` 必须复用该目录。`analyze` 需要真实水图及同坐标系的配体，`score` 需要同坐标系的 cores。当前解析沿用原算例的参考态，使用前核对版本、能量零点与单位。缺少水图时不输出位点热力学结论。

```shell
python scripts/zy_schrodinger.py watermap run work/wm/pocket-in.maegz --extra work/wm/pocket.msj --work work/wm
python scripts/zy_schrodinger.py watermap analyze pocket_wm.maegz --extra aligned_ligand.mae --work work/wm_analysis
python scripts/zy_schrodinger.py watermap score pocket_wm.maegz --extra cores.maegz --work work/wm_score
```

### 09　`enzyme-mutation` · 酶突变评估

```shell
python scripts/zy_schrodinger.py enzyme-mutation scan complex.maegz --work work/single --ligand "chain.name L" --mutations "A:107:VAL"
```

`scan` 接受链号、编号和三字母残基名。多目标用逗号分隔，多位点用分号分隔并整体加引号。核对 ASL、原序列与插入码。`disulfide` 输出初筛几何与交联模型评分，`--max-steps` 默认 1500。复核两轮的一致性，区分模型能量、实测热稳定性和酶活。

**双轮数据复核**

`disulfide` 每次生成一轮输出。使用同一输入、ASL 和独立工作目录。确认两份 02 表对应同一体系，按实际顺序填写两轮最小化步数上限。

```shell
python scripts/zy_schrodinger.py enzyme-mutation disulfide complex.maegz --ligand "chain.name L" --max-steps 100 --work work/check1
python scripts/zy_schrodinger.py enzyme-mutation disulfide complex.maegz --ligand "chain.name L" --max-steps 1500 --work work/check2
python scripts/zy_schrodinger.py enzyme-mutation compare work/check1/02_disulfide_engineering_candidates.csv work/check2/02_disulfide_engineering_candidates.csv --steps 100 1500 --out results/comparison
```

回读 `04_minimization_sensitivity.csv`。两表位点集合不一致、重复或非有限值时停止。步数上限不能当作实际收敛步数。

### 10　`antibody-design` · 抗体或纳米抗体表征

```shell
python scripts/zy_schrodinger.py antibody-design all --input fv.csv --scheme Chothia --work work/fv --out results/fv
```

`build` 和 `all` 读取 FASTA 或含 `NAME,HC,LC` 或 `NAME,HC` 的 CSV。`profile` 对已有 PDB/MAE 首个模型分析。默认 Chothia，也可选 Kabat、IMGT。`graft` 与 `species` 的原生参数放到 `--options` 后。检查模板、链号、插入码和 01–04 表。仅对完整 H/L 双链、六条 CDR 的 Fv 使用 `cns-only`。

```shell
python scripts/zy_schrodinger.py antibody-design cns-only results/fv
```

保留原有 summary.json、结果汇总、模型 PDB 与四张编号表。VHH 缺少轻链，不能套用六环面板。若选 `report`，保留完整工作区和原始参数。

### 11　`virtual-screening` · Glide 与 Phase 虚拟筛选

```shell
python scripts/zy_schrodinger.py virtual-screening cns --input library.csv --grid grid.zip --reference ref.maegz --crystal ligand_only.pdb --target example --work work/vs --out results/vs
```

`cns` 接收 `name,smiles` CSV，名称无空格且唯一，结构去重。输入单配体参照与仅含该配体的共晶 PDB，重原子名唯一、一一对应，坐标与网格一致。`--mw-min`、`--mw-max` 默认 90、220 Da，仅适用于参考片段窗口。要求全位点命中及共识条件至少满足三例，原模板要求逐层收窄。检查 `00_library_filter.csv`、`03_eligible_rankings.csv`、`06_energy_features.csv`、`audit.zip` 及各姿势来源。

`cns --mode report` 复用同一工作区与初筛结果，仍需传入原命令的全部参数。检查 XP 查询模式在本机的可用性。样例构图按 3HTB 校准，其他靶点、重复特征和不同数量的氢键均需复核布局。常规入口 `A` 为结构路线，`B` 为配体路线，`both` 合并，两路线均需网格，B 和 both 另需参照。常规模式可调 `--htvs` 与 `--sp` 保留百分比，默认 65 和 45。

```shell
python scripts/zy_schrodinger.py virtual-screening both --input library.csv --grid grid.zip --reference ref.maegz --work work/screen --out results/screen
```

### 12　`qikprop-admet` · QikProp ADMET

```shell
python scripts/zy_schrodinger.py qikprop-admet run --input library.csv --work work/admet --out results/admet
```

接受 `name,smiles` CSV、SMI 或含唯一标题的结构。`run` 执行 LigPrep 与 QikProp，`report` 复用完整工作目录。核对输入标题、保留状态、原始 lib.out、描述符缺失与模型适用范围。预警用于确定复核顺序。

## 排障顺序

| 现象 | 先检查 | 处理 |
|---|---|---|
| 找不到 run 或组件脚本 | `check-env --show-paths`、version.txt、组件安装位置 | 将环境变量指向套件根目录，检查 PSP、BioLuminate 等模块是否已安装并授权。|
| 无法读取结构或生成图 | 扩展名、编码、路径、当前工作目录、中文字体 | 用英文短路径副本重试，确认 Qt 离屏和 PyMOL 可用。保留 ray.log、projection.json 与原始结构。|
| 无构象、缺列或分数缺失 | jobs.log、stdout、job.json、jobs.jsonl 和原生跳过表 | 分清未评分、未匹配和实际零值。检查 Grid、坐标、位点、配体状态和命名。不要用零补空。|
| 缺少轨迹或真实水图 | submit.txt、short_multisim.log、wm_launch.txt 和 pocket_multisim.log | 检查主机兼容性、授权、GPU 与轨迹关联。已有输入包只证明作业准备完成。|
| 图表与结构冲突 | 原生键表、姿势编号、链映射、标注投影、对齐检查 JSON | 暂停解释，追溯对应原始输出。只在副本上重绘，复核 PNG、PDF、PSE 与汇总报告是否对应同一轮计算。|
