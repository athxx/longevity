# Longevity Lab

本地优先、可复现的衰老与寿命研究工作台。第一阶段接入 **DrugAge**（HAGR 维护的、经人工整理的"模式生物寿命干预化合物"数据库），提供数据下载与溯源、清洗、自动验证、DuckDB 查询和 Streamlit Web 工作台。

> ⚠️ 本项目展示的是**已发表的动物/模式生物实验记录**，不构成医疗、用药或保健建议。

## 快速开始

需要 macOS/Linux 和 [uv](https://docs.astral.sh/uv/)（`brew install uv`）。uv 会自动安装 Python 3.13。

```bash
uv sync                                   # 安装依赖（含开发依赖）
uv run longevity-lab fetch-drugage        # 下载 DrugAge → data/raw/drugage/<快照ID>/
uv run longevity-lab fetch-pubmed         # 获取被引文献的书目信息（NCBI E-utilities）
uv run longevity-lab fetch-pubchem        # 第二阶段：化合物名 → PubChem 结构（约 5–10 分钟）
uv run longevity-lab fetch-chembl         # → ChEMBL 已整理的作用机制与靶点
uv run longevity-lab fetch-reactome       # → Reactome 人类通路
uv run longevity-lab fetch-itp            # 第三阶段：ITP 小鼠个体寿命（Mouse Phenome Database）
uv run longevity-lab build                # 验证 + 清洗 + 构建 data/processed/longevity_lab.duckdb
uv run streamlit run app/streamlit_app.py # 打开 http://localhost:8501
```

其他命令：

```bash
uv run longevity-lab status [-v]          # 查看快照与数据库状态（-v 显示 manifest）
uv run longevity-lab validate             # 仅验证最新原始快照
uv run longevity-lab reproduce            # 论文发表值 vs 原始数据重算值（Miller et al. 2011 表 2）
uv run longevity-lab crosscheck           # DrugAge 中 164 条 ITP 记录 vs 原始数据逐条重算
uv run longevity-lab fetch-pmc            # 下载人工复核引用的论文原文（PMC 全文 / PubMed 摘要）
uv run longevity-lab review               # 人工复核结论及每条引文的核对结果
uv run longevity-lab fetch-structures     # PubChem 母体化合物 / 组分（盐、混合物的结构复核用）
uv run longevity-lab structures           # 每个化合物的分析用结构、结构复核结果
uv run longevity-lab fetch-hagr           # GenAge / CellAge / AnAge 官方数据文件（4 个 zip）
uv run longevity-lab fetch-descriptors    # PubChem 计算性质（与 RDKit 交叉核对）
uv run longevity-lab chemistry [化合物名]  # RDKit 描述符、与 PubChem 的一致性、结构最相似的化合物
uv run longevity-lab fetch-alliance       # Alliance 同源基因（人类 ↔ 线虫/果蝇/酵母/小鼠等）
uv run longevity-lab genes                # 化合物靶点中的衰老相关基因；DrugAge 物种的最长寿命
uv run longevity-lab fetch-bioactivity    # 第六阶段：ChEMBL 实验活性（pChEMBL），按复核后的结构对应
uv run longevity-lab bioactivity [化合物名] # 每个化合物测得作用的靶点、强度（pChEMBL）
uv run longevity-lab fetch-chembl-structures  # ChEMBL 发布版全部结构（约 290 MB，官方 SHA-256 校验）
uv run longevity-lab analogues --run      # 在 ChEMBL 中搜索"多篇论文报告延寿"化合物的结构类似物（数分钟）
uv run longevity-lab analogues [化合物名]   # 查看类似物（DrugAge 中没有记录的 = 研究线索，不是结论）
uv run longevity-lab build --snapshot 20261209T111029Z   # 用指定快照构建（可复现旧结果）
uv run pytest                              # 全部测试（真实数据测试在数据不存在时自动跳过）
uv run pytest -m realdata                  # 仅针对本地真实数据的测试
uv run jupyter lab notebooks/              # 探索性分析
```

## 工作台功能

| 标签页 | 内容 |
|---|---|
| 化合物与研究结果 | 化合物 × 物种汇总；单个化合物的逐条实验结果点图和明细（含剂量、品系、性别、PubMed 链接） |
| 作用机制（靶点 · 通路） | 化合物的 PubChem 结构与匹配可信度、ChEMBL 已整理的作用机制与靶点、靶点蛋白参与的 Reactome 人类通路；靶点/通路总览（统计关联） |
| 化学结构 | 每个化合物用于结构分析的分子（盐取母体、含金属与混合物排除、错误 CID 经复核更正）；结构复核与逐条核对结果 |
| 化学空间 · 相似性 | RDKit 分子描述符（计算值）、化学空间图（结构分布，不是活性）、任一化合物的 10 个结构近邻、与 PubChem 计算值对比 |
| 衰老基因 · 物种寿命 | 化合物的 ChEMBL 人类靶点中哪些被 GenAge 人类 / CellAge 收录（统计关联，不是因果）；GenAge 收录理由的原文定义；DrugAge 实验物种在 AnAge 中的最长寿命 |
| ITP 小鼠生存分析 | ITP 每只小鼠的数据：Kaplan-Meier 生存曲线（95% CI）、中位数与 P90、按实验点分层的 log-rank 检验、原始记录（文件名 + 行号）；Miller 2011 复现检查；DrugAge ↔ ITP 逐条交叉核对；人工复核结论与原文引文。不受顶部筛选影响 |
| 统计图表 | 平均寿命变化分布（按显著性分层）、各物种记录数、研究最多的化合物；每张图都有数据表视图 |
| 文献来源 | 当前筛选涉及的全部论文（标题、期刊、年份、DOI、PubMed 链接） |
| 数据质量与局限性 | 所有自动验证结果 + 解读注意事项 |
| 数据来源与引用 | 引用格式、许可证、完整 manifest、构建信息 |

筛选条件（化合物名称、物种、显著性、仅 ITP）在页面顶部，作用于所有标签页。

## 数据与溯源

- 每次下载都写入一个**不可变快照目录** `data/raw/<source>/<UTC时间戳>/`，包含原始文件和 `manifest.json`（URL、下载时间、HTTP 头、SHA-256、版本号、许可证、引用）。
- 数据库中 `drugage_raw` 原样保存 CSV（全文本），`drugage` 为清洗后的类型化表，两者通过 `record_id`（原始 CSV 行号，从 1 开始）关联。
- `data/` 不进入 git；任何人都可以用上面的命令重新生成。

**DrugAge 版本（2026-12-10）：** 官网公告 Build 6（2026-11-15，3,441 条），但官方 `dataset.zip` 仍是 **Build 5（2024-11-29，3,423 行）**。因此 `fetch-drugage` 同时下载官方 CSV 包和网站检索表背后的 JSON 接口（`/drugs/data/data_drugage.php`，3,441 条，**未公开文档**），`build` 优先使用 JSON，并在“数据质量与局限性”页列出两者的逐条差异（新增 18 条；57 组记录被修订；无删除）。详见 [docs/data_sources.md](docs/data_sources.md)。

## 引用与许可

DrugAge 及 HAGR 数据采用 [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/) 许可，使用条款见 <https://genomics.senescence.info/legal.html>。使用本平台的结果时请引用：

- Barardo, D., et al. (2017) "The DrugAge database of ageing-related drugs." *Aging Cell* 16(3):594-597.
- de Magalhaes, J. P., et al. (2024) "Human Ageing Genomic Resources: updates on key databases in ageing research." *Nucleic Acids Research* 52(D1):D900-D908.

第二阶段数据源（各自的许可与引用也写入了 manifest）：

| 来源 | 许可 | 引用 |
|---|---|---|
| PubChem | NCBI 政策：美国政府创建的信息属公共领域；部分由提交者提供的数据可能另有条款（<https://www.ncbi.nlm.nih.gov/home/about/policies/>） | Kim S, et al. PubChem 2025 update. *Nucleic Acids Res.* 2025;53(D1):D1516-D1525. PMID 39558165 |
| ChEMBL | CC BY-SA 3.0 | Zdrazil B, et al. The ChEMBL Database in 2023. *Nucleic Acids Res.* 2024;52(D1):D1180-D1192. PMID 37933841 |
| Reactome | 数据为 CC0 | Milacic M, et al. The Reactome Pathway Knowledgebase 2024. *Nucleic Acids Res.* 2024;52(D1):D672-D678. PMID 37941124 |
| HAGR GenAge / AnAge | CC BY 3.0 | de Magalhaes JP, et al. Human Ageing Genomic Resources: updates on key databases in ageing research. *Nucleic Acids Res.* 2024;52(D1):D900-D908. PMID 37933854 |
| Alliance of Genome Resources（同源基因） | CC BY 4.0 | Alliance of Genome Resources Consortium. Updates to the Alliance of Genome Resources central infrastructure. *Genetics* 2024;227(1):iyae049. PMID 38552170 |
| HAGR CellAge | CC BY 3.0 | Avelar RA, et al. A multidimensional systems biology analysis of cellular senescence in aging and disease. *Genome Biol.* 2020;21(1):91. PMID 32264951 |

ITP 个体寿命数据来自 Mouse Phenome Database 项目 ITP1（<https://phenome.jax.org/projects/ITP1>）。MPD 使用条款：数据贡献者放弃版权，数据可自由再利用，但必须遵循学术引用规范（<https://phenome.jax.org/about/termsofuse>）。引用：ITP1 项目（Miller RA, Strong R, Korstanje R, Harrison DE, Rosenthal NA）及 Bogue MA, et al. *Nucleic Acids Res.* 2023;51(D1):D1067-D1074（PMID 36330959，RRID:SCR_003212）；具体结果请引用对应的原始论文（工作台中列出）。

文献书目信息来自 NCBI PubMed E-utilities。默认不发送任何邮箱；如需更高请求速率，可自行设置 `NCBI_EMAIL` / `NCBI_API_KEY` 环境变量。

## 文档

- [docs/research_plan.md](docs/research_plan.md) — 研究目标、现状与差距、证据层次讲解、分阶段计划

- [docs/glossary.md](docs/glossary.md) — **名词解释**（DNA、蛋白质、靶点、通路、mTOR、p 值、各种 ID……）
- [docs/architecture.md](docs/architecture.md) — 架构、数据流、表结构
- [docs/data_sources.md](docs/data_sources.md) — DrugAge 字段字典与生物学背景（中文讲解）
- [docs/validation.md](docs/validation.md) — 验证规则与当前数据质量结论
- [docs/roadmap.md](docs/roadmap.md) — 后续阶段规划
- [CLAUDE.md](CLAUDE.md) — AI 助手开发约定
