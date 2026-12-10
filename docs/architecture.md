# 架构

## 数据流

```
genomics.senescence.info/drugs/dataset.zip (+ data/data_drugage.php JSON)   eutils.ncbi.nlm.nih.gov
            │ fetch-drugage                                   │ fetch-pubmed
            ▼                                                 ▼
data/raw/drugage/<snapshot>/                      data/raw/pubmed/<snapshot>/
  dataset.zip  drugage.csv  release.html  data.json  esummary_000.json ...
  manifest.json (URL, 时间, HTTP头, SHA-256,          manifest.json
                 版本, 许可, 引用)
            │                                                 │
            └──────────────┬──────────────────────────────────┘
                           ▼  build
         validate_raw ─► clean_drugage ─► validate_clean ─► PubMed 覆盖检查
                           │   (任一 error 则中止，除非 --force)
                           ▼
         data/processed/longevity_lab.duckdb  (临时文件 + 原子替换)
                           │
              ┌────────────┴────────────┐
              ▼                         ▼
   app/streamlit_app.py        notebooks/*.ipynb
        (queries.py, charts.py — 只读连接)
```

### 第二阶段：注释链

```
drugage 快照 ──fetch-pubchem──► pubchem 快照 (derived_from.drugage)
                                 name_lookup.jsonl, properties.jsonl
             ──fetch-chembl───► chembl 快照 (derived_from.pubchem)
                                 molecules / mechanisms / targets .jsonl
             ──fetch-reactome─► reactome 快照 (derived_from.chembl)
                                 uniprot_pathways.jsonl + ReactomePathways*.txt
```

`build` 沿着 `derived_from` 选择与所用 DrugAge 快照一致的下游快照；对不上时使用最新快照并给出警告。

### 第三阶段：ITP 个体寿命数据

```
phenome.jax.org/projects/ITP1 ──fetch-itp──► itp 快照（独立于 DrugAge）
                                               project_page.html（文件列表 / 处理对照表 / 参考文献）
                                               ITP_C<年>_Lifespan.xlsx × 17
        build: lifespan.load ─► validate_itp ─► itp_mice / itp_files / itp_treatments / itp_references
                              └► reproduce.compare（论文发表值 vs 重算值）─► itp_reproduction
        build: crosscheck.compare(DrugAge 清洗表, itp_*, 人工复核) ─► drugage_itp_crosscheck
```

### 第四阶段 c：分析用结构

```
pubchem 快照 ──fetch-structures──► pubchem_structure 快照（母体 / 组分 / 名称与 InChIKey 查询 / 记录描述）
        build: structures.load（规则 1–7 + curation/structure_review.toml，事实逐条比对原始响应）
               ─► compound_structures / structure_reviews / structure_review_evidence
```

### 第四阶段 b：人工复核层

```
curation/drugage_itp_review.toml（进 git）──fetch-pmc──► pmc 快照（PMC 全文 XML、PubMed 摘要）
        build: curation.load ─► 引文逐字核对（PMC / PubMed / MPD 项目页）、记录号与组别存在性
                              ─► curation_reviews / curation_review_records / curation_evidence /
                                 curation_aliases
                              └► resolve_to 与别名 ─► crosscheck（matched_by_review）、itp_mice.treatment_match
工作台 / CLI: survival.py（Kaplan-Meier、log-rank）在查询结果上实时计算
```
API 响应以“状态码 + 原始响应文本”逐条保存在 JSONL 中，解析后的表随时可以从原始响应重新生成。

## 设计决策

| 决策 | 理由 |
|---|---|
| 不可变快照目录 + manifest | 可复现：任何结果都能指回具体下载文件和时间；`--snapshot` 可重建旧版本 |
| 原始表与清洗表并存 | 清洗不会丢信息；`record_id` 让每条清洗记录都能对回原始行 |
| 构建时验证、error 即中止 | 坏数据不会静默进入分析 |
| DuckDB 单文件 | 无服务、零配置；SQL 分析能力强；notebook 和应用共用 |
| 单一 `queries.py` | UI 与 notebook 的数字一致，且所有 SQL 参数化 |
| Streamlit 只监听 localhost、关闭遥测 | 本地优先、隐私（`.streamlit/config.toml`） |
| 连接缓存以 (路径, mtime) 为键 | 重新 build 后应用自动读取新库 |

### 第四阶段 d：HAGR 衰老基因与物种寿命

```
fetch-hagr ──► hagr 快照（4 个官方 zip 原样保存 + 白名单成员 + release.html）
        build: ageing_genes.load（表头逐字核对；ChEMBL 快照 targets.jsonl → 基因符号）
               ─► genage_human / genage_models / cellage / anage / target_component_genes
               ─► 视图 compound_ageing_genes、drugage_species_longevity
fetch-alliance ──► alliance 快照（同源基因 tsv.gz 原样保存）─► human_orthologs ─► 视图 compound_model_ageing_genes
```

### 第五阶段：化学信息学

```
pubchem_structure 快照 ──fetch-descriptors──► pubchem_descriptors 快照（PubChem 计算性质）
        build: chemistry.load（RDKit；只用可用的分析结构）
               ─► compound_descriptors / compound_similarity / chemical_space
```

### 第六阶段：实验活性与结构类似物

```
compound_structures（复核后的分析用结构）
   ──fetch-bioactivity──► chembl_activity 快照（分子 / 活性 / 实验 / 靶点 / 文献，ChEMBL API 原始响应）
        build: bioactivity.load ─► compound_activity_molecules / chembl_activities /
               activity_target_genes + 视图 compound_target_activity / compound_activity_ageing_genes
ChEMBL FTP ──fetch-chembl-structures──► chembl_bulk 快照（chemreps 文件 + 官方 checksums）
   ──analogues --run（本地 RDKit，多进程）──► data/derived/analogues/<id>/（派生快照，manifest 记录输入与参数）
        build: analogues.load（按 InChIKey 与 DrugAge 比对）─► analogue_queries / compound_analogues
               + 视图 analogue_candidates
```

`fetch-bioactivity` 遇到失败的批次（例如 ChEMBL 服务器临时返回 HTTP 500）时，会把这批拆成两半重试，
一直拆到单个 ID；仍失败的 ID 等 5 分钟后再试一次。失败尝试的原始响应保存在
`superseded_attempts.jsonl`，build 不读取它。这样主文件里每个 ID 只有最后一次尝试，不会产生重复行；
仍失败的请求计入 `n_failed_requests`，并触发 `bioactivity.requests` 警告。

设计要点：活性按**分析用结构**的 InChIKey 对应 ChEMBL，而不是 DrugAge 给的 CID（第二、三遍复核发现
DrugAge 的一些 CID 是另一种分子）；类似物搜索在本地对官方发布文件做，结果可复现、不依赖在线
相似性接口（每次约 15 秒），派生快照与原始快照分开存放。

## 数据库表

| 表 | 内容 |
|---|---|
| `drugage_raw` | 原始记录的文本表（JSON 快照：15 个 CSV 字段 + 16 个 JSON 额外字段；CSV 快照：15 个字段），加 `record_id` |
| `drugage_release_diff` | 同一快照中官方 CSV 包与 JSON 接口的逐条差异（added / revised / removed） |
| `drugage` | 清洗后记录（字段见 [data_sources.md](data_sources.md)） |
| `pubmed_articles` | `pubmed_id, found, error, title, journal, pub_date, pub_year, authors, first_author, doi` |
| `dataset_snapshots` | `source, snapshot_id, manifest_json` |
| `validation_results` | `check_id, severity, passed, message, affected_rows, example_record_ids` |
| `build_info` | 构建时间、工具版本、DuckDB 版本、是否 `--force` |
| `compound_identifiers` | 每个 DrugAge 化合物的 PubChem 匹配结果与可信度标记 |
| `chembl_molecules` / `chembl_mechanisms` / `chembl_targets` / `target_components` | ChEMBL 分子、已整理机制、靶点、靶点的蛋白组分（UniProt） |
| `protein_pathways` / `reactome_accession_status` | 蛋白 → Reactome 人类通路（含上层类别）；每个蛋白是否有通路 |
| 视图 `compound_mechanisms` → `compound_target_proteins` → `compound_pathways` | 逐级展开的化合物 → 机制 → 蛋白 → 通路 |
| `itp_mice` | 每只小鼠一行：`record_id`（拼接后的位置）、`source_file` + `source_row`（xlsx 中的行号，表头为第 1 行）、批次、实验点、性别、组别代号、剂量原文、状态、年龄（天）、`event`（1 = 死亡，0 = 删失） |
| `itp_files` | 每个工作表：原始表头、多出/缺失的列、MPD 文件 id、URL、SHA-256 |
| `itp_treatments` / `itp_references` | MPD 项目页上的处理对照表（原文照录）和参考文献列表（含 PubMed ID） |
| `itp_reproduction` | 论文发表值与重算值的逐项对比（见 `reproduce.py`） |
| `drugage_itp_crosscheck` | DrugAge 每条 ITP 记录：匹配状态与说明（matched / matched_by_review / …）、对应的 ITP 批次和组、8 种口径的重算值、最接近的口径、核对结果（consistent / recorded_as_zero / differs）、显著性对比、人工复核编号（见 `crosscheck.py`） |
| `curation_reviews` / `curation_review_records` | 人工复核结论（问题、结论类型、中文说明、对应的组、结构标记、复核人）；复核 ↔ DrugAge 记录号 |
| `curation_evidence` | 每条证据：来源（PMC / PMID / MPD_ITP1 / url）、位置、引文、`quote_check`（verified / not_found / source_not_fetched / not_applicable）、`same_paper` |
| `compound_structures` | 每个 DrugAge 化合物：原 PubChem 记录、`structure_status`、依据（规则或复核编号）、分析用结构（CID、名称、分子式、InChIKey、SMILES）、与 ChEMBL 结构的比较 |
| `structure_reviews` / `structure_review_evidence` | 结构复核结论；每个事实的期望值、保存的记录中的值、核对结果 |
| `genage_human` / `genage_models` / `cellage` / `anage` | HAGR 数据原文照录 + `source_row`（原始文件行号）+ `snapshot_id` |
| `human_orthologs` | Alliance 预测的人类 → 模式生物同源基因（`source_row` = 解压后文件行号；算法一致数 / 总数；IsBestScore 原值） |
| 视图 `compound_model_ageing_genes` | 化合物 → 人类靶点 → 同源基因 → GenAge 模式生物基因，以及该化合物在该物种中的 DrugAge 记录数 |
| `target_component_genes` | ChEMBL 靶点组分 → HGNC 基因符号（`GENE_SYMBOL`）及靶点物种 |
| 视图 `compound_ageing_genes` / `drugage_species_longevity` | 化合物 → 人类靶点基因 → GenAge / CellAge（精确符号）；DrugAge 物种 → AnAge 最长寿命 |
| `compound_descriptors` | RDKit 描述符（分子量、cLogP、TPSA、氢键、可旋转键、环、Fsp3、电荷、Murcko 骨架、Lipinski 违反数）与 PubChem 计算值并列 |
| `compound_similarity` | 每个化合物的 10 个最近邻（Morgan r=2 / 2048 位，Tanimoto），是否同骨架 |
| `chemical_space` | 描述符 PCA 的二维坐标 |
| `curation_aliases` | ITP 文件组别代号 → MPD 对照表代号或化合物名称（人工复核） |

## 扩展点
- 新数据源：`sources/<name>.py`（fetch + manifest）→ `build.py` 中加载 → `validate.py` 加规则 → 测试。
- 新页面：在 `app/streamlit_app.py` 加标签页，查询放在 `queries.py`。
