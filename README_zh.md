# LROT

**配体–受体引导的最优传输方法，用于空间转录组连续切片对齐**

[English](README.md) · [快速上手](#快速上手) · [对齐自己的切片](#对齐自己的切片) · [复现分析](#复现分析) · [引用](#引用)

## 图形摘要

![LROT 融合非 LR 基因表达、切片内几何关系与有向配体–受体兼容性，经迭代求解得到软传输计划，用于坐标投影和连续切片堆叠。](docs/graphical-abstract.png)

## 方法概览

LROT 为源切片上的每个点分配一组指向目标切片各点的权重。它在熵正则化的融合 Gromov–Wasserstein（FGW）框架下，结合基因表达相似性、有向配体–受体（LR）兼容性和切片内的空间几何关系。求解可在 CPU 上完成，无需训练神经网络。

**先验如何影响对应关系？** 当多种朝向与切片几何结构同样吻合时，可以在同一对切片上比较有无 LR 引导的结果。将 `gamma` 设为零即可得到匹配的软 FGW 基线。两次拟合使用相同的表达特征掩膜、几何信息和求解器。行熵反映对应权重的集中程度，解剖位置是否匹配还需结合标注评价。

[方法与评分](docs/method_zh.md) · [数值求解入口](paper_protocol/binding.py) · [LR 先验证据](docs/lr_resources.md)

## 快速上手

在仓库根目录下使用 Python 3.10.11 执行以下两条命令。它们只依赖 Python 标准库和仓库中的现有记录。

```bash
python -B tools/verify_repository_package.py
python -B revision_analyses/paired_accuracy.py
```

第一条命令核对文件清单、输入与源码的校验值，以及文档中的相对链接。第二条命令将 [File S2](supplementary_files/Supplementary_File_S2_synthetic_seed_pairs.csv) 中 30 对模拟切片的准确率与保存的 Figure 3 数据逐对比对，无需重新拟合。

| 四区域受控模拟的预期结果 | 数值 |
|---|---:|
| LROT 准确率更高 / 更低的切片对数 | 24 / 6 |
| 准确率差值均值（LROT 减软 FGW） | +0.140 |
| 差值中位数 | +0.056 |

上述结果采用原始完整先验。四区域模拟仅在指定的 LR 基因上设置区域富集。在[六区域模拟](figures/supplement/inputs/S8.json)中，LROT 与软 FGW 的平均准确率接近。与软 FGW 相比，`gamma=0.1` 时 LROT 在[四对人脑皮层切片](figures/supplement/inputs/S18_table_values.json)上的行熵均下降，层预测准确率在一对上升，在另外三对下降。

## 对齐自己的切片

请在独立的 Python 3.10.11 环境中安装[对齐示例的依赖](docs/environments/alignment.txt)，其中 `openpyxl` 用于读取先验工作簿。绘图与外部对照方法的训练环境见[环境说明](docs/clean_environment.md)。

```bash
python -m pip install -r docs/environments/alignment.txt
python -B revision_analyses/prior/priors.py --smoke-output ../lrot-example
```

示例分别使用人和小鼠先验，对每张切片含四个点的输入进行拟合，并核对传输计划的行和与列和。每次运行请在仓库外指定一个尚不存在的输出目录。

使用自己的数据时，准备两张切片的稠密表达矩阵。每行对应一个点，每列对应一个基因。两张切片的基因名应唯一且顺序一致。每张切片另需一个两列坐标矩阵，行顺序与表达矩阵一致。下例使用推荐的人类先验。

```python
from paper_protocol.binding import bind
from revision_analyses.prior.priors import fit_recommended

source = {"expr": expr_a, "coords": xy_a, "gene_names": genes}
target = {"expr": expr_b, "coords": xy_b, "gene_names": genes}
solver = bind("../lrot-human")
plan, loss = fit_recommended(solver, source, target, species="human", gamma=0.1)

weights = plan / plan.sum(axis=1, keepdims=True)
mapped_xy = weights @ xy_b
```

`mapped_xy` 的每一行是一个源点在目标切片上的投影坐标。拟合无需层标签。层投票需要目标切片的标签，评价层预测准确率还需要源切片的标签。详见[输入约定与示例](revision_analyses/prior/README.md#inspect-or-use-the-recommended-prior)。

### 选择先验

新分析建议用 `fit_recommended` 读取 [File S1](supplementary_files/LROT_Supplementary_Tables_S11_S12.xlsx) 中的 `Reduced_priors` 工作表。由于目前缺少直接结合证据，精简先验分别移除了人类 *NTNG1*–*NTRK2* 和小鼠 *Ntng1*–*Ntrk2*。复现论文中的具体分析时，按对应实验记录选择先验。

| 物种 | 完整先验工作表 | 完整配对数 | 推荐配对数 | 两组拟合在表达代价中均排除的基因数 |
|---|---|---:|---:|---:|
| 人 | `S12_human` | 68 | 67 | 115 |
| 小鼠 | `S11_mouse` | 61 | 60 | 109 |

输入中至少应保留一个不在完整排除名单中的基因。缺少标签时，可按照[权重选择说明](revision_analyses/gamma/README.md)依据表达一致性选择 `gamma`。

## 复现分析

| 任务 | 运行入口 | 数据或输出 |
|---|---|---|
| 核对整体朝向与区域准确率 | [四区域模拟](revision_analyses/orientation/README.md) | [File S2](supplementary_files/Supplementary_File_S2_synthetic_seed_pairs.csv) 及 File S5 中的朝向工作表 |
| 比较完整先验与精简先验 | [小鼠与人脑皮层](revision_analyses/prior/README.md) · [全规模皮层切片](revision_analyses/prior/README.md#full-scale-comparison) | [File S1](supplementary_files/LROT_Supplementary_Tables_S11_S12.xlsx) 和 [File S5](supplementary_files/Supplementary_File_S5_revision_analyses.xlsx) |
| 查看参数、耗时与内存 | [配置与测量方法](revision_analyses/benchmarks/README.md) | [File S3](supplementary_files/Supplementary_File_S3_parameter_index.csv) · [File S4](supplementary_files/Supplementary_File_S4_parameter_records.csv) · File S5 |
| 追溯图件数据来源 | [图件来源索引](revision_analyses/figure_index.md) · [逐图命令](docs/figure_entrypoints_zh.md) | [figures/](figures/) 下的历史图件与绘图输入 |

[运行说明](RUN_REPRO_zh.md)区分数值拟合、对已有输出重新评分和导出历史图件。图件来源索引列出了修订图与历史图件的差异。各案例已经核验的范围见[复现说明](docs/release_readiness.md)。

**数据来源**　仓库提供 [Files S1–S5](supplementary_files/)、[固定的 GO/MGI 资源](data/go/README.md)和部分[已有结果](lrot_output/)。原始组织数据和 CellChatDB 二进制文件需另行获取，详见[数据说明](data/README.md)和[外部资源说明](docs/external_resources.md)。

## 引用

Linyu Zhang, Jingwen Zhang, Haixiong Li and Haohua Wang. *LROT: Ligand–Receptor-Guided Optimal Transport for Spatial Transcriptomics Serial-Section Alignment* [software].

- **原始版本**　[v1.0.1](https://github.com/huazi8112/LROT/tree/v1.0.1) 已归档至 Zenodo，DOI 为 [10.5281/zenodo.23529394](https://doi.org/10.5281/zenodo.23529394)。
- **新增分析**　请按 [CITATION.cff](CITATION.cff) 引用软件，并注明实际使用的 Git 提交号。[新增分析](revision_analyses/README.md)完成于原始版本归档之后。

## 许可

LROT 源码采用 [MIT 许可证](LICENSE)。第三方数据和软件保留[各自的许可与署名要求](docs/external_resources.md)。
