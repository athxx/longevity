# 数据源

## DrugAge

- 主页：<https://genomics.senescence.info/drugs/>
- 下载：<https://genomics.senescence.info/drugs/dataset.zip>（含 `drugage.csv` 和 `release.html`）
- 维护者：Human Ageing Genomic Resources (HAGR)，de Magalhães 实验室
- 许可：CC BY 3.0；条款 <https://genomics.senescence.info/legal.html>
- 引用：Barardo et al. (2017) *Aging Cell* 16(3):594-597

### 两种获取方式（2026-12-10 起优先使用 JSON）
| | 官方 CSV 包 `dataset.zip` | 网站数据接口 `data/data_drugage.php` |
|---|---|---|
| 地址 | <https://genomics.senescence.info/drugs/dataset.zip> | <https://genomics.senescence.info/drugs/data/data_drugage.php> |
| 是否有文档 | 有（下载页） | **无**：这是网站检索表格背后的 JSON 接口，由用户发现 |
| 版本 | 包内版本说明为 Build 5（2024-11-29），3,423 行 | 3,441 条，与官网公告的 Build 6 条目数一致 |
| 字段 | 15 个 | 31 个（含 CSV 的 15 个，`gender` 在 JSON 中叫 `sex`） |

`fetch-drugage` 把两者都下载进同一个快照；`build` 优先使用 JSON，并生成与 CSV 包的逐条差异表 `drugage_release_diff`。
JSON 接口获取失败时会记录在 manifest 中，并退回使用 CSV。
接口没有文档，字段含义以 DrugAge 网站显示为准；下表中标注"含义未核实"的字段只保存、不解读。

JSON 额外字段：

| JSON 字段 | 平台字段 | 说明 |
|---|---|---|
| `id` | `drugage_id` | DrugAge 自己的记录编号（网站上没有可验证的单条记录页面，因此不生成链接） |
| `pubchem_cid` | `drugage_pubchem_cid` | DrugAge 为化合物标注的 PubChem 编号；第二阶段**优先使用它**，比自动名称匹配可靠 |
| `control_average` | `control_average` | 对照组寿命，**单位未给出**（随物种和论文而异） |
| `pvalue` | `pvalue` | 原文报告的 p 值文本（多数为空） |
| `notes` | `notes` | DrugAge 备注 |
| `title`/`journal`/`author`/`year`/... | `paper_*`（仅原始表） | 论文书目信息（平台仍以 PubMed 为准） |
| `iupac_name`, `synonyms` | 仅原始表 | 化学名与同义词 |
| `symbol_hugo` | 仅原始表 | 基因符号列表，**含义未核实** |
| `significance` | `significance_summary`（仅原始表） | 取值 Y/N/ND，**含义未核实**（与 `avg_lifespan_significance` 不同） |

### 它是什么
DrugAge 由研究人员从已发表论文中**人工整理**：每一行是一次"给某种生物使用某化合物，观察到寿命变化"的记录。它只收录**模式生物**（酵母、线虫、果蝇、小鼠、大鼠等），不包含人体数据。

### 字段字典

| 原始字段 | 清洗后字段 | 说明 |
|---|---|---|
| `compound_name` | `compound_name`, `compound_key` | 化合物名；`compound_key` 为搜索用的规范化名（小写、Unicode 连字符→`-`） |
| `species` | `species` | 物种拉丁学名 |
| `strain` | `strain` | 品系（同一物种内遗传背景不同的群体，如线虫 N2、小鼠 C57BL/6 或 UM-HET3） |
| `dosage` | `dosage` | 剂量，**保留原文**，单位不统一 |
| `age_at_initiation` | 同名 | 开始给药时的年龄（大多缺失） |
| `treatment_duration` | 同名 | 给药时长（大多缺失） |
| `avg_lifespan_change_percent` | `avg_lifespan_change_pct` | 平均（或中位）寿命相对对照组的变化 % |
| `avg_lifespan_significance` | 同名 | `S`→`significant`，`NS`→`not_significant`，`NA`→`not_reported` |
| `max_lifespan_change_percent` | `max_lifespan_change_pct` | 最大寿命变化 %（大多缺失） |
| `max_lifespan_significance` | 同名 | 同上映射 |
| `gender` | `gender` | Male / Female / Hermaphrodite / Pooled / Unknown |
| `weight_change_percent` | `weight_change_pct` | 体重变化 % |
| `weight_change_significance` | 同名 | 同上映射 |
| `ITP` | `is_itp` | 是否来自 NIA Interventions Testing Program |
| `pubmed_id` | `pubmed_id`, `pubmed_url` | 原始论文 |
| — | `record_id` | 在原始数据文件中的行号（1 起；JSON 快照即 `data` 数组中的位置），溯源用 |
| — | `snapshot_id` | 数据来自哪个下载快照 |

`not_reported` 的含义是"DrugAge 未提供显著性"，平台**不推断**它等于不显著。

## 生物学背景（给软件工程师）

**为什么用模式生物？** 人的寿命约 80 年，无法在一个研究周期内做寿命实验。模式生物寿命短、遗传背景清楚、易于大规模实验：
- 酿酒酵母 (*Saccharomyces cerevisiae*)：单细胞，研究"复制寿命/时序寿命"。
- 秀丽隐杆线虫 (*Caenorhabditis elegans*)：约 1 mm，寿命约 2–3 周，DrugAge 中记录最多。
- 果蝇 (*Drosophila melanogaster*)：寿命约 2–3 个月。
- 小鼠 (*Mus musculus*)：哺乳动物，寿命约 2–3 年，与人更接近但实验昂贵。

许多与衰老相关的通路（如胰岛素/IGF-1 信号、mTOR 营养感知通路、AMPK 能量感知）在这些物种和人之间是**部分保守**的——这正是模式生物有参考价值的原因，也是不能直接外推的原因。

**平均寿命 vs 最大寿命。** 平均（或中位）寿命反映整个群体；最大寿命（常用最长寿 10% 个体）更接近"衰老速度本身"是否改变。一种干预可能只是减少早期死亡（提高平均寿命），却不改变最大寿命。

**ITP 是什么？** 美国国家衰老研究所 (NIA) 资助的 Interventions Testing Program 在三个独立实验室同时用遗传异质性小鼠 (UM-HET3) 测试化合物，设计预先确定、样本量大，因此被认为比单个实验室的研究更可靠。

**为什么同一化合物结果会相反？** 剂量、性别、品系、给药开始年龄、对照组状态都会影响结果。DrugAge 中的两个例子（均可在工作台中按记录号核对）：
- 剂量：二甲双胍在小鼠中 1,000 ppm 饲料组平均寿命 +6%（显著，记录 1444），10,000 ppm 组 −14%（显著，记录 1443），两者来自同一论文（PubMed 23900241）。
- 性别：17α-雌二醇在 ITP 中，雄性小鼠 +11% ~ +19%（显著，记录 1532、2057、3305、3306），雌性 0% ~ +1%（不显著，记录 1531、2056）。

## PubMed（NCBI E-utilities）
- 接口：ESummary，<https://www.ncbi.nlm.nih.gov/books/NBK25497/>
- 只存书目元数据（标题、期刊、年份、作者、DOI），不存摘要或全文。
- 默认不发送邮箱；速率限制为无 API key 3 次/秒，代码中每批 200 个 ID、批间延迟 0.4 秒。

## 第二阶段：化合物 → 靶点 → 通路

### 为什么需要这一步
DrugAge 告诉我们"给动物用了 X，寿命变了多少"，但不告诉我们 **X 作用在什么分子上**。
要理解"为什么有效"，需要三步：

```
化合物名称 ──► 化学结构（PubChem）──► 作用机制 + 靶点蛋白（ChEMBL）──► 蛋白参与的生物通路（Reactome）
```

### PubChem（名称 → 结构）
- **优先使用 DrugAge 提供的 CID**（`id_source = drugage`）；只有 DrugAge 没给 CID 的化合物才按名称匹配（`id_source = name_lookup`）。
  在 Build 6 数据上，DrugAge 的 CID 与我们的自动名称匹配有 61 处不一致，例如阿卡波糖（DrugAge 41774 vs 名称匹配 9811704）、维生素 E（DrugAge 14985 = α-生育酚 vs 名称匹配到的钙盐）。
- 名称匹配接口：PUG-REST `compound/name/cids`（按同义词匹配名称），再取 `Title, InChIKey, MolecularFormula, MolecularWeight, SMILES, CovalentUnitCount`。
- **证据类型：自动名称匹配。** 每条结果带有标记：
  - `match_status`：unique（唯一）/ multiple（多个候选，**不自动选择**）/ not_found / error
  - `title_matches`：PubChem 的首选名与 DrugAge 名称是否一致（忽略大小写和标点）
  - `multi_component`：由多个独立分子组成（盐、水合物、混合物），需要复核
- 已知陷阱：名称 "Vitamin E" 在 PubChem 中被匹配到"维生素 E 琥珀酸钙"；"Acarbose" 被匹配到 CID 9811704，而 ChEMBL 的阿卡波糖结构对应 CID 41774。

### ChEMBL（结构 → 作用机制 → 靶点）
- 匹配顺序：
  1. 用 PubChem 的 **InChIKey 完全一致**查找 ChEMBL 分子；
  2. 找不到时，用 DrugAge 名称做 ChEMBL **同义词精确匹配**（不区分大小写），且只接受唯一的母体分子；
  3. 若第 2 步找到的分子与 PubChem 结构不同，标记 `pubchem_structure_mismatch`（两个数据库对该物质的结构表示不一致）。
- 盐会解析到**母体分子**（如盐酸二甲双胍 → 二甲双胍），作用机制按母体查询。
- 只导入 ChEMBL **人工整理的 mechanism 记录**（附参考来源：药品说明书、论文等），不导入实验活性数据（IC50 等）。
- **没有机制 ≠ 没有靶点**：ChEMBL 主要为已上市或临床阶段的药物整理机制。例如二甲双胍、白藜芦醇在 ChEMBL 中没有整理机制，这与学界对它们的机制仍有争议是一致的。
- 有些机制没有具体分子靶点（如"Supplement""Unknown""Glutathione precursor"），单独列出。

### Reactome（靶点蛋白 → 人类通路）
- 接口：ContentService `/data/mapping/UniProt/{accession}/pathways?species=9606`，返回该蛋白参与的**最低层级**通路。
- 同时保存官方层级文件 `ReactomePathways.txt` / `ReactomePathwaysRelation.txt`，用于把每条通路归到上层类别（如 "Signal Transduction"）。
- 只覆盖人类通路；非人类靶点（如细菌蛋白）没有对应通路。
- **"蛋白在通路中" ≠ "化合物改变了整条通路"**。

### 一个例子：雷帕霉素
| 层级 | 内容 | 来源 |
|---|---|---|
| DrugAge | 小鼠中 24 条记录，平均寿命变化中位数 +11% | DrugAge 记录（工作台可查） |
| PubChem | Sirolimus，CID 5284616 | PubChem |
| ChEMBL | 机制："FK506-binding protein 1A inhibitor"（FKBP12 抑制剂） | ChEMBL mechanism（参考 DailyMed 说明书） |
| Reactome | FKBP1A 参与 "mTORC1-mediated signalling" 等通路 | Reactome |

这说明了为什么常说"雷帕霉素抑制 mTOR"：它先与 FKBP12 结合，复合物再抑制 mTORC1。
