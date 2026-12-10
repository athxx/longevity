# 数据验证

规则定义见 `src/longevity_lab/validate.py`。级别：
- **error**：数据不可信，`build` 中止（除非 `--force`，此时 `build_info.forced = true`）
- **warning**：真实存在的数据质量问题，工作台中展示
- **info**：完整性等描述性事实

## 规则一览

| 类别 | 规则 | 级别 |
|---|---|---|
| 完整性 | 原始文件 SHA-256 与 manifest 一致 | error |
| 结构 | 列名与预期 DrugAge 表头完全一致 | error |
| 必填 | `compound_name` / `species` / `pubmed_id` 非空；PubMed ID 为数字 | error |
| 词表 | 显著性只含 `S/NS/NA`；`ITP` 只含 `Yes/No` | error |
| 数值 | 效应列可解析为数字；寿命变化 ≥ −100%（寿命不可能缩短超过 100%） | error |
| 数值 | \|寿命变化\| ≥ 200% 视为极端值，需核对原文 | warning |
| 一致性 | 报告了显著性但没有对应数值 | warning |
| 重复 | 完全相同的行（保留，不删除） | warning |
| 格式 | 首尾空格；化合物名中的 Unicode 连字符 | info |
| 清洗 | 清洗前后行数一致、`record_id` 唯一、没有原始值在映射/解析中丢失 | error |
| 版本 | CSV 行数与下载包版本说明的条目数对比 | info |
| 版本 | CSV 快照：下载包版本与官网公告版本一致；JSON 快照：条目数与官网公告一致 | warning |
| JSON | `iTotalRecords` 与条目数一致、字段一致、DrugAge id 唯一且为数字、CID 为数字 | error |
| JSON | 同一化合物只有一个 DrugAge CID | warning |
| 版本 | 同一快照中 CSV 包与 JSON 的逐条差异 | info |
| 文献 | 被引 PubMed ID 的元数据覆盖率 | warning |
| ITP | xlsx 文件 SHA-256 与 manifest 一致；每个工作表都有 11 个预期列（列名别名只接受 `Rx(ppm)`、`age_initiation(mo)`、`age(days)` 三个精确写法） | error |
| ITP | 批次与文件名一致；状态只含 dead/removed；`dead` 与状态一致；年龄为正数；性别只含 m/f；组别非空 | error |
| ITP | 实验点只含 TJL/UM/UT；年龄 > 1800 天；同一批次内小鼠编号重复（保留） | warning |
| ITP | 多出的列（保存为 `file_note`）；非数字剂量（如组合用药，保留原文）；退出研究的小鼠数；组别代号是否在 MPD 对照表中（只做精确匹配和"代号_剂量后缀"匹配，不做模糊匹配）；未下载的文件 | info |
| ITP | Miller 2011 表 2 复现结果 | info |
| 交叉核对 | DrugAge 的 ITP 记录与原始数据重算值的比较；存在"所有口径都不一致"或"找不到对应组"的记录时为 FAIL（不阻止构建） | warning |
| 交叉核对 | 未匹配、数值 / 显著性 / 名称不一致的记录都有人工复核；没有复核与自动匹配冲突（`crosscheck.review_queue`） | warning |
| 结构 | 结构复核文件：取值合法、编号唯一、化合物存在、`use_cid` 的 CID 有保存的性质且是单个共价单元（`structures.review_schema`） | error |
| 结构 | 复核中的每个事实与保存的 PubChem / ChEMBL / DrugAge / 论文原文一致（`structures.evidence`） | error |
| 结构 | 没有 `needs_review`；所有与 ChEMBL 骨架不同、DrugAge 名称在 PubChem 中指向别的骨架、或只来自名称匹配的都有复核（`structures.review_queue`） | warning |
| 结构 | 各状态的化合物数（`structures.summary`）；DrugAge 名称核对的分布（`structures.name_check`） | info |
| 化学 | RDKit 能解析每个分析用结构（`chemistry.parse`） | error |
| 化学 | RDKit 分子式 = PubChem 分子式（`chemistry.formula`） | warning |
| 化学 | 与 PubChem 计算值（TPSA、XLogP3、氢键数、可旋转键）的一致程度（`chemistry.pubchem_agreement`）；近邻数（`chemistry.similarity`） | info |
| HAGR | GenAge / CellAge / AnAge 文件 SHA-256 与 manifest 一致（`hagr.checksums`） | error |
| HAGR | 每个数据文件的表头与预期逐字一致（`hagr.<表>.columns`） | error |
| HAGR | 数值列中的非数字值（存为 NULL 并报告，`hagr.<表>.numeric`）；GenAge ID / HAGRID 唯一（`hagr.<表>.ids_unique`）；`why` 代码都在帮助页定义中（`hagr.genage_why`） | warning |
| 同源基因 | Alliance 文件 SHA-256（`alliance.checksums`）、表头逐字一致（`alliance.columns`） | error |
| 同源基因 | 人类同源对数（`alliance.orthologs`）；GenAge 模式生物基因有人类同源基因的比例（`alliance.genage_models`） | info |
| HAGR | 行数与 release.html（`hagr.rows`）；人类靶点基因在 GenAge / CellAge 的覆盖（`hagr.target_genes`）；DrugAge 物种在 AnAge 的覆盖与大小写写法（`hagr.anage_species`） | info |
| 实验活性 | ChEMBL 活性快照 SHA-256（`chembl_activity.checksums`） | error |
| 实验活性 | 请求失败（`bioactivity.requests`）；复核后新对应的 ChEMBL 母体没有被查询（`bioactivity.queried`，需重新 fetch）；pChEMBL 与 −log₁₀(标准值) 不一致（`bioactivity.pchembl`，解析校验） | warning |
| 实验活性 | 对应方式统计与覆盖（`bioactivity.coverage`）；整理机制靶点中有活性测量的比例（`bioactivity.mechanism_targets`）；整理机制所属化合物的结构被复核排除（`annotations.mechanism_structure`） | info |
| 结构类似物 | 类似物派生快照 SHA-256（`analogues.checksums`） | error |
| 结构类似物 | 查询化合物或其结构在搜索后有变化（`analogues.inputs`，需重新运行）；在 ChEMBL 文件中存在的查询化合物没有以相似度 1 找到自己（`analogues.self_match`，搜索正确性校验） | warning |
| 结构类似物 | 命中数、DrugAge 中有 / 无记录的分布（`analogues.summary`） | info |
| 人工复核 | 复核文件结构：结论 / 类别 / 复核人在允许的取值内、编号唯一、记录号存在、`resolve_to` 的组和别名代号在 ITP 文件中存在（`curation.schema`） | error |
| 人工复核 | 每条引文都能在所引原文（PMC 全文 / PubMed 摘要 / MPD 项目页）中逐字找到（`curation.quotes`） | error |
| 人工复核 | 原文没有下载，引文无法核对（`curation.quotes_unchecked`）；证据来自 DrugAge 记录所引论文以外的文章（`curation.same_paper`） | warning |
| 人工复核 | 各结论类型的条数；多少条还是 AI 起草、未经人确认（`curation.status`） | info |

## 当前结论（快照 20261210T021259Z，DrugAge 网站 JSON，3,441 条）

共 69 项检查，**0 个 error**。需要注意的问题：

| 问题 | 行数 | 处理 |
|---|---|---|
| 官方 CSV 包仍为 Build 5（3,423 行）；JSON 接口 3,441 条，与官网公告 Build 6 一致 | — | 使用 JSON；CSV 包保存在同一快照中用于比对 |
| 与 CSV 包相比：3,271 行相同；57 组（化合物+物种+论文）被修订（152 → 152 行）；11 组新增（18 行）；无删除 | — | 逐条差异见工作台“数据质量与局限性” |
| 报告了平均寿命显著性但没有数值 | 40 | 保留；这些行不进入分布图 |
| 完全重复的行（按 15 个公开字段比较） | 7 | 保留并标记 |
| 平均寿命变化 ≥ 200% | 4 | 保留并标记，建议核对原文 |
| 剂量文本中“微”有 µ（U+00B5，1,335 行）和 μ（U+03BC，354 行）两种写法；289 行含窄空格/不换行空格 | 289 | 保留原文 |
| PubChem 记录为盐/混合物（152 个，其中 5 个来自名称匹配） | 152 | 标记；ChEMBL 解析到母体分子 |
| PubChem 与 ChEMBL 对同名物质的结构表示不同 | 40 | 标记；使用 ChEMBL 分子 |
| 化合物名含 Unicode 连字符 | 12 | 原名保留；搜索键规范化 |

## ITP 快照 20261210T030749Z

17 个批次、36,975 只小鼠，**0 个 error**。需要注意：C2020 有 3 行共用小鼠编号（2 个编号）；1 行带文件内备注 "corrected (was 1644)"；1,763 行的剂量是文字（组合用药、"see publication" 等）；10 个组别代号不在 MPD 对照表中（如 `OH-EST` 与表中的 `OH-Est`）；1,678 只小鼠退出研究（按删失处理）。

完整、实时的结果见工作台的“数据质量与局限性”标签页，或运行 `uv run longevity-lab validate`。
