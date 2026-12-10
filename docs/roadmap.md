# 路线图

原则：每一阶段都是小而真实、可运行、可验证的增量；不训练大型模型。

## 第一阶段（已完成）
- [x] 环境检查，uv + Python 3.13 + DuckDB + pandas + JupyterLab + Streamlit
- [x] DrugAge 下载、不可变快照、manifest（版本/时间/来源/许可/引用/SHA-256）
- [x] 清洗（保守、不删行）与 30+ 条自动验证规则
- [x] PubMed 书目元数据
- [x] Web 工作台：搜索、物种筛选、结果明细、统计图、文献、数据质量、引用
- [x] 测试（合成数据单元测试 + 真实数据集成测试 + 应用冒烟测试）、文档

## 第二阶段（已完成）：化合物 → 靶点 → 通路
- [x] DrugAge 名称 → PubChem CID / InChIKey（自动匹配 + 可信度标记：唯一/多个/未找到、标题一致、多组分）
- [x] InChIKey → ChEMBL 分子 → 母体分子 → 已整理作用机制 → 靶点 → UniProt 蛋白
- [x] UniProt → Reactome 人类通路 + 上层类别
- [x] 溯源链（每个快照记录 `derived_from`），覆盖率与匹配质量验证
- [x] 工作台“作用机制”标签页；名词解释文档

## 第三阶段（已完成）：科学基线——ITP 个体寿命数据与复现
- [x] MPD ITP1 项目页 → 17 个批次的寿命 xlsx（白名单下载；带 "w error" 的旧版文件排除）、官方处理对照表、参考文献
- [x] 生存分析：Kaplan-Meier + Greenwood 95% CI、k 组和分层 log-rank（已用 lifelines 和 statsmodels 交叉验证）
- [x] 复现 Miller et al. 2011 表 2：中位数相关数字 17/20 一致，差异如实记录（`uv run longevity-lab reproduce`）
- [x] 工作台"ITP 小鼠生存分析"页；ITP 验证规则；真实数据回归测试
- 完整的科研路线见 [research_plan.md](research_plan.md)

## 第四阶段（进行中）：证据目录与数据质量
- [x] **DrugAge ↔ ITP 交叉核对**：164 条 ITP 记录中 140 条唯一匹配；严格口径 100 条一致、任一文献口径 126 条一致；11 条"不显著记为 0"；3 条所有口径都不一致；24 条需人工复核（`uv run longevity-lab crosscheck`）
- [x] **人工复核（交叉核对部分）**：28 条结论 + 6 个组别代号别名，37 条原文引文构建时自动逐字核对；164/164 条记录匹配；发现 DrugAge 4 条显著性与论文不一致（`uv run longevity-lab fetch-pmc`、`review`）
- [x] **名称 → 结构复核**：`compound_structures` 给每个化合物定出分析用结构（761/1054 可用）；152 个多组分、40 个 PubChem/ChEMBL 不一致全部处理；26 条复核、90 个事实构建时自动核对（`uv run longevity-lab fetch-structures`、`structures`）
- [x] **第二遍独立复查**：交叉核对 28 条 + 别名 6 个、结构 S01–S26 逐条复查，按意见更正（`reviewer = ai_rechecked`，仍不是人工确认）
- [x] **DrugAge 名称核对 + 同义词匹配抽查**：330 个标题不同的化合物逐个反查 PubChem；新增 53 条结构复核（S27–S79），复核队列清空
- [ ] 人工抽查（`user_confirmed`）——需要一位懂化学/生物的人
- [x] **GenAge / CellAge / AnAge**：142 个有人类靶点的化合物中 47 个的靶点被 GenAge 人类或 CellAge 收录（【统计关联】）；DrugAge 35 个物种中 10 个在 AnAge 有最长寿命，覆盖 3,118/3,441 条记录（`uv run longevity-lab fetch-hagr`、`genes`）
- [x] **同源基因映射**（Alliance，计算预测）：1,434/2,205 个 GenAge 模式生物基因有人类同源基因；39 个化合物经同源基因连到模式生物衰老基因（`fetch-alliance`）
- [ ] 证据类型字段贯穿所有表

## 第五阶段（已完成基础部分）：化学信息学
- [x] RDKit 描述符、Morgan 指纹近邻、Murcko 骨架、化学空间图；与 PubChem 计算值交叉核对（`uv run longevity-lab fetch-descriptors`、`chemistry`）

## 候选的下一阶段（需确认后再做）
1. ~~同义词匹配抽查~~ → 已并入 DrugAge 名称核对。
2. **剂量单位解析**：只解析可无歧义识别的格式（如 `µM`、`mM`、`mg/kg`），其余保留原文并统计覆盖率。
3. ~~接入更多 HAGR 数据库~~ → 第四阶段 d 已接入 GenAge / CellAge / AnAge。后续可选：模式生物同源基因映射（让线虫、果蝇的 GenAge 基因也能与化合物关联）、GenDR、LongevityMap。
4. ~~ITP 专题视图~~ → 第三阶段已改为基于个体数据的生存分析页。
5. **DrugAge Build 6**：当官方下载包更新后获取新快照，生成两个版本之间的差异报告。

## 更远期
- 衰老通路知识图谱（化合物—靶点—通路—基因），所有边附带来源。
- 计算预测（如基于结构的相似化合物）——结果必须标注为"计算预测"，并与已验证事实分开展示。
