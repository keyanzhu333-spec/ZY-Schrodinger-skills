---
name: zy-schrodinger-skills
description: 调用本机已授权的 Schrödinger 套件执行十二类计算工作流，适用于 SiteMap、Glide、诱导契合、共价及蛋白对接、Prime MM-GBSA、Desmond、WaterMap、酶突变、抗体 Fv、虚拟筛选与 QikProp，或根据已有结果绘制 PyMOL 三维图并撰写中文报告。
---

# ZY-Schrodinger skills

调用本机已授权的 Schrödinger 套件。执行任何出图任务或回答用户结果解读前，请查阅 `references/reference_figures_and_benchmarks.md` 与 `references/figures/` 中的 CNS 参考样图标准，以及 `references/cli_parameters.md` 中的 Schrödinger 参数规范。

1. 先确认需求是新计算、复用结果、制图还是解读。仅解读时直接核对用户数据。需要运行时将 `scripts/zy_schrodinger.py` 解析为本技能内的绝对路径，保留用户工作目录，执行 `list`、`check-env` 和目标命令的 `--help`。参阅[参数手册](references/cli_parameters.md)选择工作流。记录实际检测版本，检查所需组件和授权。
2. 依据结构与表头核对受体、链、配体、共晶参照、坐标系和化学状态。发现歧义时先检查文件，再询问缺失的选择。使用独立空工作目录和结果目录，保留原始输入。计算目录全路径使用无空白 ASCII 字符。重绘前复制已有结果，在副本上操作。
3. 需要图组时，02–04 默认生成三维图。05 的结合态回对接、10 的双链 Fv 和 11 的五级筛选另有专用模式，先核对适用条件。对照[读图指南](references/reference_figures_and_benchmarks.md)打开对应样图。使用本次坐标、原生属性、表格和日志生成图文。禁止移用样例数字、残基、链号、标题或图作为用户结果。
4. 检查退出码、原生日志、文件更新时间、结构及行数，分开统计输入、有效评分、淘汰、缺失和保留。失败时保留现场，指出失败阶段及可复用产物。没有真实轨迹或水图时，仅报告已完成的建盒、截断或作业准备。
5. 中文报告给出输入和软件版本、方法与参数、关键数值及单位、可复核的相对文件链接、局限与未完成环节。逐张打开图检查标注和单位，区分计算预测、体外、细胞、动物与临床证据。未经授权不对外传输结构、结果或日志。
