# CLAUDE.md — Longevity Lab 开发约定

## 项目
本地 AI 生物科研平台，研究衰老、寿命延长、相关化合物与机制。用户是软件工程师、没有系统生物学背景：**用中文解释涉及的生物学知识**。

## 科研诚信（硬性规则）
- 不编造实验数据、文献、引用或结论。引用文本必须来自官方页面或 PubMed 原始记录，并注明来源 URL。
- 明确区分四类陈述：**已验证事实**（原始数据/原文直接给出）、**统计关联**、**计算预测**、**科学假设**。UI 和文档里要标注清楚。
- 所有结果必须能追溯到 `record_id`（原始文件中的行号）/ `drugage_id` → 快照 `manifest.json` → 源 URL / PubMed ID。
- 不给出人体用药、自我实验或湿实验操作建议。动物结果不外推为人类效果。
- 测试夹具只能使用**明显合成**的数据：化合物名加 `TEST_` 前缀，PubMed ID 用 90000000+。

## 命令
```bash
uv sync
uv run longevity-lab fetch-drugage | fetch-pubmed | fetch-pubchem | fetch-chembl | fetch-reactome | fetch-itp | fetch-pmc | fetch-structures | fetch-hagr | fetch-alliance | fetch-descriptors | fetch-bioactivity | fetch-chembl-structures
uv run longevity-lab validate | build [--force] | status [-v] | reproduce | crosscheck | review | structures | genes | chemistry | bioactivity | analogues [--run]
uv run pytest                 # 全部测试；-m realdata 仅跑真实数据测试
uv run ruff check src app tests
uv run streamlit run app/streamlit_app.py
```

## 结构
- `src/longevity_lab/sources/` — 每个外部数据源一个模块：URL、许可、引用、下载、版本解析
- `provenance.py` — 快照 ID、SHA-256、manifest 读写；`SnapshotWriter` 原子写入新快照
- `sources/http.py` — 统一 User-Agent、限速、重试；HTTP 失败被记录而不是抛出
- `annotations.py` — 第二阶段表（PubChem → ChEMBL → Reactome）、视图、按 `derived_from` 溯源链选择快照
- `sources/itp.py` + `lifespan.py` — ITP 个体寿命（MPD）：白名单下载 xlsx、解析处理对照表；build 时加载为 `itp_*` 表
- `crosscheck.py` — DrugAge ITP 记录 → ITP 原始数据（按 PubMed→批次→剂量+月龄确定性匹配，8 种文献口径重算）
- `curation.py` + `curation/drugage_itp_review.toml` — 人工复核层：对照原文的结论、组别代号别名；build 时逐字核对引文（`sources/pmc.py` 用 E-utilities 下载 PMC 全文 / PubMed 摘要），`resolve_to` 让交叉核对得到 `matched_by_review`
- `structures.py` + `curation/structure_review.toml` + `sources/pubchem_structure.py` — 每个化合物的分析用结构（规则：无机 / 含金属排除，盐用 PubChem 母体，其余复核）；复核证据是结构化事实，build 时与原始响应比对
- `sources/hagr.py` + `ageing_genes.py` — GenAge / CellAge / AnAge（4 个官方 zip，白名单成员，表头逐字核对）；化合物 → ChEMBL 人类靶点基因（`GENE_SYMBOL`）→ GenAge / CellAge 精确符号匹配；DrugAge 物种 → AnAge
- `chemistry.py` + `sources/pubchem_descriptors.py` — RDKit 描述符 / Morgan 近邻 / Murcko 骨架 / 化学空间（只用可用结构），与 PubChem 计算值交叉核对
- `bioactivity.py` + `sources/chembl_activity.py` — 第六阶段：ChEMBL pChEMBL 活性（按**复核后的分析用结构** InChIKey 精确对应，或复核认定的同一化合物；立体异构体不用），附实验置信度、文献 PubMed ID；视图 `compound_target_activity`、`compound_activity_ageing_genes`
- `analogues.py` + `sources/chembl_bulk.py` — ChEMBL 发布版结构文件（官方 SHA-256 校验）上本地 RDKit 相似性搜索；查询 = ≥2 篇论文报告平均寿命显著延长的化合物；结果是派生快照 `data/derived/analogues/`
- `survival.py` — Kaplan-Meier / log-rank（无 I/O，已与 lifelines、statsmodels 交叉验证）；`reproduce.py` — 论文发表值（原文照录）vs 重算值
- `clean.py` — 原始表 → 清洗表（不删行、不推断）
- `validate.py` — `CheckResult` 规则：error 阻止构建，warning/info 展示给用户
- `build.py` — 构建 DuckDB（临时文件 + 原子替换）
- `queries.py` — 参数化只读查询（应用和 notebook 共用）
- `charts.py` — Altair 图表（调色板已通过色盲安全验证，见文件头）
- `app/streamlit_app.py` — Web 工作台；`notebooks/` — 探索分析

## 约定
- 原始快照不可修改；新数据 = 新快照目录。`data/` 不提交到 git。
- 新增数据源：在 `sources/` 新建模块，必须写 manifest（URL、下载时间、HTTP 头、checksum、版本、许可、引用），并为其添加验证规则和测试。
- 清洗规则保守：保留原文（如剂量文本），不做单位换算或含义推断；有疑问就标记，而不是修改。
- 对下载的压缩包只按白名单提取成员（不使用 `extractall`）。
- DrugAge 优先使用网站 JSON 接口（未公开文档，Build 6），CSV 包（Build 5）同快照保存并做逐条差异；含义未核实的 JSON 字段（`symbol_hugo`、`significance`）只保存、不解读。
- 化合物 → PubChem：优先用 DrugAge 提供的 CID，没有时才做名称匹配。
- 所有 SQL 使用参数绑定。
- 名称 → 结构的匹配是**自动匹配**：多个候选时绝不自动选择；盐/混合物（CovalentUnitCount > 1）要标记。
- 结构分析（描述符、指纹、相似度）只用 `compound_structures` 中 `structure_status` ∈ single_component / salt_parent / reviewed 的结构；含金属的盐不能用 PubChem 母体（那是去掉金属的另一种物质）。
- ChEMBL：mechanism 是人工整理的机制；bioactivity 只导入有 pChEMBL 值的测量（用户 2026-12-10 同意导入），是单次体外实验的测量事实，不是机制、不说明寿命效果；去掉 `data_validity_comment` / 可能重复的测量后再汇总。“无机制 / 无活性数据”表示未整理 / 无可比较测量，不表示无靶点或无作用。
- 结构类似物“DrugAge 中没有记录”不等于“没人研究过”；“结构相似 → 可能也延寿”是假设，不是用药建议。
- 许可证和引用必须从官方页面/PubMed 核实后再写入代码（例如 Reactome 数据是 CC0，插图才是 CC BY 4.0）。
- Streamlit 不会热重载 `src/` 中的模块：修改 `src/` 后需重启 streamlit。
- 生存分析：退出研究的个体 = 删失，不当作死亡也不丢弃；ITP 论文口径的中位数/P90 排除退出个体（Miller 2011 表 2 注），KM 中位数把它们当作删失——两者都展示并注明。
- DrugAge 的 `avg_lifespan_change_pct = 0` 且不显著时，常常只表示"不显著"，不是测得 0%（交叉核对 11 条已证实），不要把它当测量值用。
- 人工复核：每条结论必须附原文引文（`source` = PMC<id> / PMID<id> / MPD_ITP1；外部查询用 `url` + `observed` + 日期）；AI 起草的条目 `reviewer = "ai_drafted"`；经第二遍独立 AI 复查并按意见修改的为 `ai_rechecked`；只有人确认后才改为 `user_confirmed`（AI 不能代替人标记 user_confirmed）。复核不覆盖不同的自动匹配。PMC 网页有人机验证，不绕过，只用 E-utilities。
- 复现检查的发表值必须从原文照录并注明表号和 URL；对不上时如实记录，不调参数去"凑"数字。
- 衰老基因：化合物靶点与 GenAge / CellAge 的重叠是统计关联，不推断作用方向；基因符号和物种名只做精确匹配（同义名不自动匹配）；模式生物 GenAge 基因只经 Alliance 预测的同源基因（`sources/alliance.py`，计算预测）与人类靶点关联，并标注为预测。HAGR 只按需下载官方数据文件，不爬网页。
- 隐私：不向外部服务发送用户个人信息（NCBI 邮箱为可选的环境变量）。
- 每个开发任务都要有可独立运行的测试；提交前运行 `ruff` 和 `pytest`。
