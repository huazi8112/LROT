# 运行与复现

[English](RUN_REPRO.md) · [快速上手](README_zh.md#快速上手) · [方法与评分](docs/method_zh.md)

新增分析使用[分析索引](revision_analyses/README.md)和 [Files S1–S5](supplementary_files/)。复核图件时，先查看[图件来源与修订说明](revision_analyses/figure_index.md)，再选择[历史图件运行入口](docs/figure_entrypoints_zh.md)。

在仓库根目录运行，建议使用 Python 3.10.11。请按任务选用[切片对齐示例](README_zh.md#对齐自己的切片)、[绘图与训练环境](docs/clean_environment.md)或[原始实验依赖清单](requirements.txt)。完整训练 STAligner 还需要匹配[环境记录](provenance/f3_staligner/environment.json)中的源码和依赖。

## 1. 准备输入

[data/README.md](data/README.md) 统一列出数据编号、获取地址、文件路径及校验范围。原始组织输入及CellChatDB二进制不随代码包提供；固定GO/MGI文件已在`data/go/`。外部组织数据根目录可含`cancer_data/`、`dlpfc_data/`：

```text
python tools/verify_repository_package.py
python tools/verify_inputs.py --dataset go --data-root .
python tools/verify_inputs.py --list
python tools/verify_inputs.py --dataset breast --dataset dlpfc --data-root "<数据根目录>"
python tools/verify_inputs.py --dataset cellchat --resource-dir "<已授权资源目录>"
python tools/verify_manifest.py
```

只校验本次运行需要的数据集。输入缺失或校验值不匹配时，检查程序会报告相应文件。CellChatDB 二进制文件需按照[外部资源说明](docs/external_resources.md)另行准备。

## 2. 导出或重绘图件

输出目录必须位于仓库之外且尚不存在，请替换占位符：

```text
python figures/render_current.py --list
python figures/render_supplement.py --list
python figures/render_current.py --mode asset --output-dir "<正文资产新目录>"
python figures/render_supplement.py --mode asset --output-dir "<补充资产新目录>"
python figures/render_current.py --figure F3 --mode records --output-dir "<F3重绘新目录>"
python figures/render_supplement.py --figure S4 --mode records --output-dir "<S4重绘新目录>"
```

`asset` 原样导出归档的 8 张正文图或 23 张补图，无需求解。`records` 用保存输入重绘已支持图件，不等于重新执行实验。正文默认采用 `records`。入口核验文件哈希；补图模式见[补图说明](figures/supplement/README.md)，选图位置见[图件索引](lrot_output/FIGURE_INDEX.md)。

S4A 使用保存的四位小数汇总，B/C 像素保留；S19B 使用保存计划及有序坐标/标签，直接以历史原图保留 B 面板重绘区域以外的像素，不再保留旧模板。字体和环境可能影响绘图字节。请与该案例的历史原图分别核对。

## 3. 数值案例复现

修订数值执行使用 `paper_protocol/`；显式 legacy 模式仅用于历史协议。输入、精度、种子及求解器绑定均保持固定。

```text
python experiments/supp/synthetic_seed_robustness.py --verify-only
python experiments/supp/synthetic_seed_robustness.py --run --solver revalidated --output-dir "<30组复现新目录>"
python experiments/reproduce_f3_staligner.py --mode verify --output-dir "<F3评分新目录>"
python experiments/reproduce_f3_staligner.py --mode train --output-dir "<F3训练新目录>"
python experiments/run_real_visium.py --solver revalidated --input-h5 "<鼠脑H5>" --output-dir "<鼠脑新目录>"
python experiments/validate_f5_protocol.py --repo-root . --data-dir "<DLPFC目录>" --output-dir "<F5新目录>"
```

30组 `--run` 执行60次新求解，不复用检查点。F3 的 `verify` 仅评分保存嵌入；`train` 完整执行确定性训练，外部源码或依赖绑定变化时报错。F5 对 Br5292 案例执行四次求解。鼠脑采用实测表达、生成网格坐标及人工扰动，无区域准确率；既定 float16 转 float32 输入协议不变。

F2 曲线命令：`python figures/reconstruct_f2_curves_current.py --output-dir "<F2新目录>"`。计算四条80步诊断曲线；另存的123值主轨迹仍是保留记录，不宣称新运行恢复。F7 输入准备、求解及评分绑定见[案例说明](provenance/f7_prospective/README.md)。

## 4. 解释核验结果

[逐项核验范围](docs/release_readiness.md)列明了重新拟合、对已有结果评分及图件导出的区别。原始对照记录覆盖外部方法和 GO 分析。旧实验名称与皮层切片编号的对应关系见[样本别名表](data/dlpfc_sample_aliases.json)。仓库清单可按[文件核验说明](docs/repository_upload.md)检查。

## 外部资源

[固定资源准备说明](docs/external_resources.md)列出了 CellChatDB 数据来源、构建步骤，以及 STAligner 六个训练文件的重建方法。第三方资源各自保留原许可及来源信息。比较结果时请记录实际使用的依赖环境。

在原始对照记录中，两对 DLPFC 的新训练结果为准确率 0.586/0.525，历史嵌入重新评分仍为 0.580/0.518，两套记录分别保留。106 份外部比较计划已核对输入依据并独立评分。固定 GO/MGI 原始文件逐条重建全部 14,584 个检验结果，并与官方当前下载逐字节匹配。入口、命令和边界见[定向核验说明](docs/comparator_verification.md)。这些核验不等于全部论文实验均已端到端复现。
