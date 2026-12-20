# 木霉温度效应论文结果复现

## 结论先行

本次复现支持论文的核心生物学结论：两种木霉菌的最适生防表现随温度改变。20°C 下 *Trichoderma atroviride* P1 的菌丝生长、土壤定殖和多个抗虫指标优于 *T. afroharzianum* T22；25°C 下方向反转，T22 整体更强。

但这不是“所有图表数值完全复现”。按从公开原始表直接重算的结果，36 个可核对统计量中有 20 个与论文或作者工作簿数值在 1% 相对误差内一致，16 个不一致；不一致主要集中在昆虫存活曲线的 log-rank 统计量，以及少数繁殖、CFU 指标。论文的主结论仍得到方向和总体显著性支持，但若干精确统计值不能由当前公开原始表独立推出。

## 论文与数据

- 论文：Di Lelio I, Coppola M, Comite E, et al. **Temperature Differentially Influences the Capacity of Trichoderma Species to Induce Plant Defense Responses in Tomato Against Insect Pests.** *Frontiers in Plant Science*. 2021;12:678830.
- DOI：[10.3389/fpls.2021.678830](https://doi.org/10.3389/fpls.2021.678830)
- 原始数据与补充材料：[Zenodo 7875721](https://doi.org/10.5281/zenodo.7875721)
- 原始 Excel：[raw data Di Lelio et al 2021.xls](raw%20data%20Di%20Lelio%20et%20al%202021.xls)
- 原始 ZIP 中的补充文件已解压到 `supplementary/`。

分析流程依据 GitHub 仓库 [cjh129/data-analysis-skill](https://github.com/cjh129/data-analysis-skill)（提交 `594c475`）中的 `SKILL.md`：先定义问题和行粒度，再画像与质量核查，按问题选择统计方法，用替代处理做验证，最后区分观察证据、推断、局限和建议。

校验和：

- `raw data Di Lelio et al 2021.xls`：MD5 `9ea5c0fab9765acba92be5c671bdbf75`
- `temperature_suppl_data.zip`：MD5 `35f3ac2383193c70fd064e37b76ea239`

## 问题与数据粒度

分析问题：温度是否改变 P1 与 T22 的菌丝生长、根际定殖、害虫存活、成虫寿命和繁殖力，从而改变其植物保护效果？

- 菌丝生长：每个“菌株 × 温度 × 时间”有 4 个培养皿重复，测量单位 mm。
- 土壤 CFU：每个“菌株 × 温度”有 3 个重复，原始表按 log10 CFU 量级记录。
- *Spodoptera littoralis*：寿命和产卵量均以单个成虫为一行；存活表以天为单位记录存活数和当日死亡数。
- *Macrosiphum euphorbiae*：存活表与繁殖表分别按群体逐日计数和单株/个体计数；25°C 繁殖表每行可视为一个繁殖单位。
- 因原始文件是包含多张图的排版型工作簿，不能把整个工作表直接当作标准矩形数据。直接用数据画像脚本读取首个工作表会出现大量“缺失值”和“重复行”，这是多块表格与标题行造成的布局现象，不是实际实验缺失。正式分析按图块定位并转换为长表。

## 方法

1. 用作者原始数值重算均值和标准差。
2. 两组比较使用 Student t 检验；多组比较使用单因素 ANOVA、eta-squared 和 Tukey 校正比较。25°C 成虫寿命按论文图注和作者工作簿采用 Kruskal-Wallis 检验。
3. 存活曲线使用逐日死亡数或存活数重建个体时间，再执行 Mantel-Cox log-rank 检验。
4. 对存活表增加一项敏感性分析：若“记录死亡数 M”和“存活数下降量 V”冲突，分别计算，确保不只选取较接近论文的结果。
5. 报告均值、样本量、效应量和 95% 区间，避免只报告 p 值。
6. 对转录组补充表 3 的数据行数独立计数；输出与表型分析分开。

主要代码：

- [analysis.py](analysis.py)
- [test_reproduction.py](test_reproduction.py)
- [requirements.txt](requirements.txt)

## 主要复现结果

### 1. 菌丝生长具有明显温度匹配性

72 h 时：

- 20°C：P1 均为 90 mm，T22 均值 64 mm；ANOVA `F(1,6)=405.60, P=9.73×10⁻⁷`，与论文一致。
- 25°C：T22 均为 90 mm，P1 均值 74 mm；`F(1,6)=76.80, P=1.22×10⁻⁴`，与论文一致。

9 个菌丝生长 ANOVA 统计量全部与论文/workbook 一致。

![菌丝生长与土壤定殖](outputs/figures/figure_radial_growth_and_cfu.png)

### 2. 根际定殖方向与论文一致

- 20°C：P1 的 log10 CFU 均值为 6.210，T22 为 5.207；P1 高约 1.00 log10 单位。公开数据重算 `t(4)=9.66, P=0.00064`；论文报告 `t=9.88`。
- 25°C：T22 为 6.253，P1 为 5.357；T22 高 0.897 log10 单位。`t(4)=14.63, P=0.000127`，与论文 `t=14.632` 一致。

结论方向完全复现，但 20°C 的 t 值存在约 2.2% 差异。

### 3. 害虫存活总体呈温度依赖反转，但具体 log-rank 数值多数不一致

*S. littoralis*：

- 20°C：终末死亡率分别为 Control 3.1%、T22 18.8%、P1 31.3%。用公开存活序列重算总体 `χ²=8.55, P=0.0139`；论文报告 `χ²=16.80, P=0.0002`。
- 25°C：Control 0%、T22 78.1%、P1 21.9%。重算总体 `χ²=53.20, P<0.001`；论文报告 `χ²=31.55, P<0.0001`。

蚜虫：

- 20°C：P1 早期下降更快；Control vs P1 `χ²=4.898, P=0.0269`，与论文完全一致。总体重算 `χ²=5.78, P=0.0555`，而论文为 `χ²=6.74, P=0.0344`。
- 25°C：T22 下降最快；总体重算 `χ²=16.16, P=0.00031`，T22 vs P1 `χ²=11.90, P=0.00056`，后者与论文 `11.92` 一致。Control vs T22 `χ²=12.12, P=0.00050`，论文为 `11.45`。

![昆虫存活曲线](outputs/figures/figure_insect_survival.png)

### 4. 寿命与繁殖力支持“20°C 偏 P1、25°C 偏 T22”

*S. littoralis* 成虫寿命：

- 20°C：Control 12.42 d，T22 10.81 d，P1 8.73 d；`F(2,65)=79.84`，与论文一致。相对 Control，P1 缩短 29.7%，T22 缩短 13.0%。
- 25°C：Control 12.10 d，T22 6.50 d，P1 7.61 d；公开数据重算 Kruskal-Wallis `H=46.34`，与作者工作簿一致。论文正文另报 `F(2,59)=126.1`，但由公开数据重算实际为 `F=106.17`，属于论文内部不一致。

*S. littoralis* 单雌产卵量：

- 20°C：Control 1267.6，T22 1010.3，P1 583.3。重算 `F(2,21)=8.81, P=0.0017`；论文报告 `F(2,24)=13.59`。方向和组均值一致，但自由度和 F 值无法由当前公开表得到。
- 25°C：Control 1245.1，T22 490.4，P1 784.6；`F(2,26)=61.86`，与论文一致；Tukey 显示 T22 低于 P1（校正后 `P=0.0025`）。

蚜虫繁殖力仅提供 25°C 数据：

- 均值：Control 110.8，T22 56.1，P1 106.4；总体 ANOVA `F(2,29)=3.447, P=0.0454`，与论文一致。
- T22 比 Control 低 49.4%，但对原始值做 Tukey 多重校正后 `P=0.067`，并不显著。作者工作簿中的该比较差值写为 71.13，而原始均值差是 54.71，说明作者统计输出与所给原始值至少有一处不一致。

![寿命与繁殖力](outputs/figures/figure_longevity_and_fertility.png)

### 5. 转录组补充表计数核对

独立计数补充表 3 的数据行，得到：

- P1、T22 共同上调：41
- P1、T22 共同下调：35
- P1 下调、T22 上调：73
- P1 上调、T22 下调：48

四项均与论文一致。这是对论文所列差异基因清单的完整性核对，不等于重新执行 RNA-seq 差异分析，因为分析前的表达矩阵未随该 Zenodo 记录提供。

## 数据质量与复现边界

1. **存活表内部不一致**：25°C 蚜虫存活表中，Control 和 T22 各有 1 天出现“记录死亡数”与“存活数下降量”不一致；T22 的记录死亡数合计 56，超过初始样本量 55。主比较采用存活序列重建，并以记录死亡数序列作敏感性分析。
2. **存活曲线 log-rank 不一致**：存活表内部一致的 *S. littoralis* 数据也无法重现论文报告的多数 log-rank χ²。公开材料没有给出 GraphPad 文件的删失设置或数据处理步骤，因此无法判断差异来源。
3. **ANOVA 局部不一致**：*S. littoralis* 20°C 产卵量和 25°C 寿命存在论文正文、作者工作簿和公开原始值三者不完全一致。
4. **qRT-PCR 未纳入数值复现**：原始工作簿有 Ct 表和 ΔCt，但未提供完整的 ΔΔCt 校准、技术重复合并规则和显著性检验输入；且工作簿基因块与论文图注/正文列出的基因名称并不完全对应（例如正文提到 PAL、SAM、HPL，而对应工作表中出现 PT5 等其他标签）。直接计算 2^-ΔΔCt 无法可靠还原论文星号，因此未把猜测性结果作为“复现成功”报告。
5. **外推限制**：这是受控温度、实验室/温室条件下的单一番茄品种和两种害虫；不能直接外推到田间防效或所有作物。论文结果属于处理关联与机制线索，不足以单独证明田间因果效果。

## 输出文件

- [published_vs_reproduced.csv](outputs/published_vs_reproduced.csv)：论文值与重算值逐项比较
- [group_summaries.csv](outputs/group_summaries.csv)：均值、标准差、样本量
- [radial_growth_tests.csv](outputs/radial_growth_tests.csv)：菌丝生长 ANOVA
- [soil_cfu_tests.csv](outputs/soil_cfu_tests.csv)：CFU t 检验和效应量
- [grouped_outcome_anova.csv](outputs/grouped_outcome_anova.csv)：寿命和繁殖力总体检验
- [grouped_outcome_tukey.csv](outputs/grouped_outcome_tukey.csv)：Tukey 多重比较
- [survival_tests.csv](outputs/survival_tests.csv)：两种存活序列处理下的 log-rank 检验
- [survival_data_quality.csv](outputs/survival_data_quality.csv)：存活表质量核查
- [supplementary_transcriptome_counts.csv](outputs/supplementary_transcriptome_counts.csv)：转录组清单计数

## 重跑

在项目目录执行：

```powershell
python -m pip install -r requirements.txt
python analysis.py
python -m pytest -q
```

当前验证结果：`6 passed`。
