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
- 第二阶段只导入 ChEMBL **人工整理的 mechanism 记录**（附参考来源：药品说明书、论文等）。第六阶段另用 `fetch-bioactivity` 导入有 pChEMBL 值的实验测量（包括 IC50，即某个实验中达到一半抑制效果的浓度）。【已验证事实】指该实验报告了这个值，不是已证实的作用机制或延寿效果。按靶点汇总时排除标有数据质量问题或可能重复的测量；没有可比较的测量不代表没有作用。
- **没有机制 ≠ 没有靶点**：ChEMBL 主要为已上市或临床阶段的药物整理机制。例如二甲双胍、白藜芦醇在 ChEMBL 中没有整理机制，这与学界对它们的机制仍有争议是一致的。
- 有些机制没有具体分子靶点（如"Supplement""Unknown""Glutathione precursor"），单独列出。

### Reactome（靶点蛋白 → 人类通路）
- 接口：ContentService `/data/mapping/UniProt/{accession}/pathways?species=9606`，返回该蛋白参与的**最低层级**通路。
- 同时保存官方层级文件 `ReactomePathways.txt` / `ReactomePathwaysRelation.txt`，用于把每条通路归到上层类别（如 "Signal Transduction"）。
- 只覆盖人类通路；非人类靶点（如细菌蛋白）没有对应通路。
- **"蛋白在通路中" ≠ "化合物改变了整条通路"**。

### 分析用结构（`compound_structures`，第四阶段 c）
PubChem 记录不一定就是结构分析应该用的分子。每个 DrugAge 化合物按下面的**固定规则**确定 `structure_status` 和"分析用结构"（实现见 `structures.py`）：

| 顺序 | 条件 | 状态 | 分析用结构 |
|---|---|---|---|
| 1 | `curation/structure_review.toml` 中有复核 | `reviewed` / `excluded_by_review` | 复核指定的 CID / 无 |
| 2 | 没有唯一的 PubChem 记录 | `no_structure` | 无 |
| 3 | 分子式不含碳 | `excluded_inorganic` | 无 |
| 4 | 含锂、钠、钾、铷、铯以外的金属 | `excluded_metal` | 无 |
| 5 | 只有一个共价单元 | `single_component` | 原记录 |
| 6 | 盐 / 水合物，PubChem 登记的母体化合物是单个有机分子 | `salt_parent` | PubChem 母体 |
| 7 | 其他 | `needs_review` | 待复核 |

- **母体化合物来源**：PubChem 记录页的 "Parent Compound" 一节（PUG-View `heading=Parent Compound`），组分用 PUG-REST `cids_type=component`；`uv run longevity-lab fetch-structures` 下载并保存为快照 `data/raw/pubchem_structure/<id>/`（manifest 记录它来自哪个 PubChem 快照）。
- **为什么含金属的不用母体**：PubChem 给金属盐 / 配合物的"母体"是去掉金属的有机部分。例如醋酸铅 → 醋酸、葡萄糖酸铜 → 葡萄糖酸、EUK-8 → 去掉锰的配体、叶绿素 → 去掉镁的脱镁叶绿素。这些都是**不同的物质**，而且金属本身常常是活性所在。
- **与 ChEMBL 比较**（`chembl_check`）：same（InChIKey 相同）、same_record（ChEMBL 存的是同一个盐记录）、same_connectivity（InChIKey 第一段相同：骨架一样，立体构型 / 电荷 / 质子化不同）、differs（骨架不同）。所有 differs 都必须有复核。
- **复核证据是结构化事实**，构建时逐条与保存的原始响应比对：PubChem 性质、母体、组分、名称查询、InChIKey 查询、记录描述原文；ChEMBL 分子的名称 / InChIKey / 分子式；DrugAge 给的 CID；论文原文（PMC 全文 / PubMed 摘要）。对不上就是构建错误。

**结果**（2026-12-10）：1,054 个化合物中 **761 个有分析用结构**：单一分子 646、盐 → 母体 99、复核后指定 16；排除 64（无机物 33、含金属 21、复核排除 10）；229 个名称在 PubChem 中查不到（多为植物提取物）。复核 26 条，90 个事实全部核对一致。

复核发现的问题：

| 问题 | 例子 |
|---|---|
| **DrugAge 的 CID 是另一种分子** | L-缬氨酸：CID 24900695 的分子式是 C25H32FN5O3（缬氨酸是 C5H11NO2），改用 CID 6287 |
| **记录名称与论文研究的物质不同** | "Silymarin"（水飞蓟素）：所引论文研究的是 2,3-脱氢水飞蓟宾 A/B，DrugAge 的 CID 是水飞蓟宾的一个异构体——都不对，排除 |
| **提取物被自动匹配成单一化合物** | "Ginseng extract" → 人参皂苷 Ro；"Curare" → 筒箭毒碱氯化物。排除 |
| 混合物 / 聚合物 | 短杆菌肽、Lovaza（鱼油乙酯）、ω-6 脂肪酸、BHA（两种异构体）、司维拉姆（聚合物）。排除 |
| 盐没有登记母体 | β-氨基丙腈富马酸盐、甲氯芬酯焦谷氨酸盐、苯乙肼硫酸盐、利扎曲普坦苯甲酸盐：按组分取有效成分 |
| 立体构型 | 硫酸奎尼丁的 PubChem 母体只部分标明立体构型（奎尼丁与奎宁是立体异构体），改用 ChEMBL 结构对应的 CID 441074 |
| 互变异构体 | 四环素类（多西环素、米诺环素、地美环素、四环素）：PubChem 和 ChEMBL 写法不同，保留 PubChem 按名称给出的记录；**氢键供体数等描述符会随写法变化** |
| 两个数据库对同名分子画法不同 | 甜菊糖苷 A（Rebaudioside A）：分子式相同、连接方式不同，至少一方有误，暂用 PubChem，标为不确定 |

另有 16 个 same_connectivity（如 DL-丙氨酸 vs L-丙氨酸、"An inositol" vs 肌醇）只标记、不修改：DrugAge 给的 CID 没有指明立体构型，论文用的具体是哪种异构体，需要看原文。

### 第二轮结构复核与"DrugAge 名称核对"（2026-12-10）
- **独立复查**：S01–S26 由第二遍独立 AI 复查逐条核对，结论全部成立；按复查意见更正了 4 条说明（S02 水飞蓟素记录测的就是水飞蓟素本身，排除理由是"混合物"；S10、S26 删去没有原文依据的推断；S18 经 RDKit 解析和 PubChem 说明确认 PubChem 的莱鲍迪苷 A 是分支三糖、ChEMBL 画成了直链）。这些条目标为 `ai_rechecked`——**不是**人工确认。
- **DrugAge 名称核对**（`compound_structures.name_check`）：对 PubChem 标题与 DrugAge 名称不同的 330 个化合物，用 PubChem 按 DrugAge 名称反查 CID：206 个反查结果就是所用的 CID（`confirms`），40 个反查到同一骨架的另一个记录（`same_skeleton`，只差立体 / 电荷 / 水合标注），16 个指向骨架不同的分子（`points_elsewhere`），43 个 PubChem 不认识这个名称，25 个本身就来自名称匹配（`from_name_lookup`，无法独立核对）。`points_elsewhere` 和 `from_name_lookup` 全部进入复核队列。
- **结果**：新增 53 条复核（S27–S79）。发现 DrugAge 自带的 CID 是另一种分子：椴树苷 → 偶氮磷酸酯、"PropanthelineBromide" → comanic acid、可的索酮马来酸盐 → 萘磺酰胺、NMN → 分子式不符的试剂记录、对-托泊林 → 其葡萄糖苷、PDMP → 少一个羟基的类似物【事实】；名称匹配把可拉酸（多糖）配成胆烷酸、把松果体提取物 epithalamin 配成合成四肽 Epitalon【事实】；维生素 E、磷脂酰丝氨酸、原花青素、酪蛋白等是一类物质或蛋白质，被当成单一分子。复核后 1,054 个化合物中 743 个有分析用结构。
- **第三遍独立复查**（2026-12-10）：更正 S27–S79 中 13 条的说明（例如 S36 的正确 CID 是 688715，初稿写错了 PubChem 的名称查询结果），新增 S80–S86：AA26-9（与 AA26-8 共用一个 PubChem 记录，无法区分）、Dafachronic Acid（DrugAge 备注是 Δ7 形式，CID 是饱和形式）、JSK（CID 是叠氮亚氨基糖，同一论文的 JS-K 是 NO 供体）、3,5-二羟基-4'-乙基二苯乙烯（CID 是 4-乙基位置异构体）、5'-羟基五甲氧基黄酮（CID 是 5-羟基异构体）、Q3M（PubChem 记录自相矛盾）、IBet（指代不明）【事实，均可在保存的 PubChem / DrugAge 记录中核对】。S27–S79 标为 `ai_rechecked`，S80–S86 仍是 `ai_drafted`。最终 1,054 个化合物中 **737** 个有分析用结构（single_component 591、salt_parent 94、reviewed 52；按复核排除 34）。
- **混合物规则**（写在复核文件开头，统一执行）：组分只差立体构型 / 双键构型 / 互变异构 → 保留一个代表结构并注明；组分骨架不同（同系物、位置异构体、一类物质、提取物、聚合物、蛋白质）→ 排除。
- **修正了我们自己的一个比较缺陷**：PubChem 标题与 DrugAge 名称比较时原来去掉了所有标点，"3,4'-二羟基黄酮"和"3',4'-二羟基黄酮"（两种不同的化合物）被当成相同。现在保留撇号、希腊字母和 (+)/(−) 旋光符号。

### 一个例子：雷帕霉素
| 层级 | 内容 | 来源 |
|---|---|---|
| DrugAge | 小鼠中 24 条记录，平均寿命变化中位数 +11% | DrugAge 记录（工作台可查） |
| PubChem | Sirolimus，CID 5284616 | PubChem |
| ChEMBL | 机制："FK506-binding protein 1A inhibitor"（FKBP12 抑制剂） | ChEMBL mechanism（参考 DailyMed 说明书） |
| Reactome | FKBP1A 参与 "mTORC1-mediated signalling" 等通路 | Reactome |

这说明了为什么常说"雷帕霉素抑制 mTOR"：它先与 FKBP12 结合，复合物再抑制 mTORC1。

## 第五阶段：化学信息学（RDKit，`chemistry.py`）

### 是什么（给软件工程师）
- **分子描述符**：从二维结构计算出的数值特征，相当于给分子算"特征向量"：分子量、cLogP（脂溶性估算，越大越容易溶于油、越难溶于水）、TPSA（极性表面积估算，与能否穿过细胞膜相关）、氢键供体 / 受体数、可旋转键数、环数、sp3 碳比例（分子"立体程度"）等。
- **Morgan 指纹**：把分子中每个原子周围 2 个键以内的局部结构哈希成 2048 位的位向量；两个分子的 **Tanimoto 相似度** = 共同置位数 / 并集置位数（0–1）。
- **Murcko 骨架**：去掉所有侧链后剩下的环系和连接链，用来把化合物按"母核"分组。
- **化学空间图**：对 10 个标准化后的描述符做主成分分析（PCA）投影到二维。

### 规则与证据级别
- 只对 `compound_structures` 中 `structure_status` ∈ single_component / salt_parent / reviewed 的 737 个结构计算。
- 全部是【计算预测】：cLogP / XLogP3 / TPSA 都是估算值，不是实测；"结构相似"是计算事实，"结构相似 → 作用相似"是【科学假设】，例外很多。化学空间图是**结构分布图，不是活性地图**。
- 小分子（如二甲双胍）的指纹位很少，Tanimoto 普遍偏低：二甲双胍与同类药丁双胍、苯乙双胍的相似度只有约 0.27——低相似度不代表"不同类"。
- RDKit 2026.09.3 的 `MurckoDecompose` 会报 "bad any cast" 错误，因此 Murcko 骨架用逐步剪除末端非环原子的方法实现（保留与环相连的双键原子，与 RDKit 的定义一致），有单元测试。

### 与 PubChem 计算值的交叉核对（`fetch-descriptors`，717 个 CID）
- 分子式：737/737 与 PubChem 一致。氢键供体：736/736 一致（1 个结构 PubChem 未给计算值）。
- TPSA：按 Ertl 原始定义（只计 N、O，RDKit 默认）542/736 与 PubChem 相差 ≤ 1 Å²；把 S、P 也计入（PubChem 的做法）后 611/736，中位差 0.04。其余差异来自两个程序对芳香环中原子的参数不同。两种值都保存（`tpsa`、`tpsa_with_sp`）。
- cLogP（RDKit Crippen）与 XLogP3（PubChem）：相关系数 0.94，中位差 0.46——两种不同的估算算法，数值不同是正常的。
- 氢键受体 501/736、可旋转键 602/736 一致：两个程序的定义不同（例如是否把酰胺 N、芳香 N 算作受体）。

### 例子
- 雷帕霉素最相似的是依维莫司（Tanimoto 0.87，同一骨架的衍生物）；白藜芦醇最相似的是白皮杉醇、紫檀芪（0.63–0.64，同为二苯乙烯类）。
- 737 个化合物中 568 个不违反 Lipinski 五规则（口服药物的经验规则，不代表活性）。

## 第四阶段 d：HAGR 衰老基因与物种寿命（GenAge / CellAge / AnAge）

### 它们是什么（生物学背景）
- **GenAge 人类基因**（307 个）：HAGR 人工整理的、可能与人类衰老相关的基因。每个基因有收录理由 `why`，可以有多个（逗号分隔），定义原文见 <https://genomics.senescence.info/help.html>，例如 `human` = "Evidence directly linking the gene product to ageing in humans"，`putative` = "Indirect or inconclusive evidence linking the gene product to ageing"。基因符号遵循 HGNC（人类基因命名委员会）标准（同一帮助页）。
- **GenAge 模式生物基因**（2,205 条）：在酵母、线虫、果蝇、小鼠等物种里，改变某个基因（敲除、过表达等）会改变寿命。`longevity influence` 原值如 Pro-Longevity（该基因促进长寿）/ Anti-Longevity。
- **CellAge**（949 行，同一基因可有多行，对应不同细胞类型或衰老类型）：驱动**细胞衰老**的人类基因。细胞衰老指细胞永久停止分裂但不死亡的状态，这类细胞随年龄积累、分泌炎症因子。论文摘要原文："a manually curated database of 279 human genes driving cellular senescence"（Avelar 2020，PMID 32264951，那是第 1 版；本快照是 Build 3）。`Senescence Effect`：Induces（促进细胞衰老）/ Inhibits（抑制）/ Unclear。
- **AnAge**（4,645 行）：动物的寿命与生活史（成熟年龄、体重、**最长记录寿命**等）。最长寿命是观察到的最长寿个体，不是平均寿命；每条有数据质量和样本量。

### 来源与许可
| 文件 | URL | 版本（release.html） |
|---|---|---|
| GenAge 人类 | <https://genomics.senescence.info/genes/human_genes.zip> | Build 21，2023-08-28 |
| GenAge 模式生物 | <https://genomics.senescence.info/genes/models_genes.zip> | Build 21，2023-08-28 |
| AnAge | <https://genomics.senescence.info/species/dataset.zip> | Build 15，2023-07-03 |
| CellAge | <https://genomics.senescence.info/cells/cellAge.zip>（成员 `cellage3.tsv`） | Build 3，2023-04-23 |

- 许可：CC BY 3.0（<https://genomics.senescence.info/legal.html>）。引用：HAGR 2024（PMID 37933854）；CellAge 另引 Avelar et al. 2020（PMID 32264951）。均已在 PubMed 核实。
- 获取方式：HAGR 下载页请用户不要用自动化方式从网站获取数据。`uv run longevity-lab fetch-hagr` 只下载这 4 个官方数据文件，每个一次请求、间隔 2 秒，不爬页面；zip 原样保存，只按白名单提取数据文件和 `release.html`。
- 文件为 UTF-8、CRLF 换行；构建时检查表头与预期逐字一致（不一致 = error）。

### 数据库中的表
- `genage_human` / `genage_models` / `cellage` / `anage`：原文照录，`source_row` = 原始文件行号（表头为第 1 行）。只有整格是数字的才转成数值，其余保留文本（例如模式生物的寿命变化列保留原文 `avg_lifespan_change_max_obsv_raw`）。
- `target_component_genes`：ChEMBL 靶点组分 → 基因符号（ChEMBL 的 `GENE_SYMBOL` 同义名），来自构建所用 ChEMBL 快照中保存的 `targets.jsonl`。
- 视图 `compound_ageing_genes`：DrugAge 化合物 → ChEMBL 人工整理的机制 → **人类**靶点基因 → 是否在 GenAge 人类 / CellAge 中（基因符号**精确**匹配，不做别名、模糊匹配）。
- 视图 `drugage_species_longevity`：DrugAge 物种 → AnAge（"属名 种名"精确匹配，不区分大小写，不做同义名）。

### 同源基因（Alliance of Genome Resources）
- **同源基因（ortholog）**：不同物种中由同一个祖先基因演化来的基因，例如人 MTOR ↔ 线虫 let-363 ↔ 酵母 TOR1 / TOR2。DrugAge 大多数实验在线虫、果蝇、酵母里做，而 ChEMBL 靶点是人类蛋白，需要同源映射才能把两者联系起来。
- 文件：<https://fms.alliancegenome.org/download/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz>（Alliance 9.0.0，2026-04-05 生成，Stringent 过滤），`uv run longevity-lab fetch-alliance` 一次请求下载，原样保存。
- 许可：CC BY 4.0——"All annotations and data produced by Alliance members that are accessible from alliancegenome.org are distributed under a CC BY 4.0 license."（<https://www.alliancegenome.org/privacy-warranty-licensing>）。引用：Alliance of Genome Resources Consortium, *Genetics* 2024;227(1):iyae049，PMID 38552170（PubMed 核实）。
- 文件中每对基因正反各列一次；只保留人类基因在前的行（原样，不交换），共 153,495 对。`IsBestScore` 除 Yes / No 外还有 `Yes_Adjusted`，含义文件中未说明，原样保存、不解读。
- **证据级别**：同源关系是【计算预测】（每行列出哪些算法一致）。`compound_model_ageing_genes` = 化合物 → 人类靶点 → 预测的同源基因 → GenAge 模式生物基因，是建立在预测上的【统计关联】。
- GenAge 模式生物基因 `longevity influence` 原文定义（help.html）：Pro-longevity = "genes whose decreased expression (due to knockout, mutations or RNA interference) reduces lifespan and/or whose overexpression extends lifespan"；Anti-longevity = "those whose decreased expression extends lifespan and/or whose overexpression decreases it"。
- 覆盖：2,205 个 GenAge 模式生物基因中 1,434 个在 Alliance 中有人类同源基因（物种内精确符号）：酵母 611/911、线虫 564/889、果蝇 128/202、小鼠 130/136；裂殖酵母、柄孢霉等不在 Alliance 中。
- 结果：39 个化合物经同源基因连到 GenAge 模式生物基因；其中在对应物种做过实验的例子：pictilisib（PI3K 抑制剂）→ 线虫 age-1（Anti-Longevity）；石杉碱甲（huperzine A，乙酰胆碱酯酶抑制剂）→ ACHE → 线虫 ace-1；维生素 D3 → VDR → 线虫 daf-12（只有 3/9 个算法支持，弱）。这些都是值得查原文的【科学假设】线索。

### 当前结果（2026-12-10 快照）
- 142 个有人类靶点基因的化合物中，47 个至少有一个靶点被 GenAge 人类（31 个化合物）或 CellAge（36 个）收录；涉及 248 个靶点基因中的 16 个 GenAge 基因、26 个 CellAge 基因【事实：两份数据库各自的记录】。最多的是 PTGS2（COX-2，9 个非甾体抗炎药，GenAge `putative`，CellAge `Induces`）、NR3C1（糖皮质激素受体，7 个）。
- **证据级别**：化合物靶点与衰老基因的重叠是【统计关联】，不说明化合物通过这个基因延长寿命；"抑制一个促进细胞衰老的基因可能延缓衰老"是【科学假设】，平台不做方向推断。ChEMBL 靶点是人类蛋白，而 DrugAge 大多数实验在线虫、果蝇里做；模式生物中的同源基因用 Alliance 的预测映射（见上节）。
- DrugAge 的 35 个物种（按不区分大小写计）中 10 个在 AnAge 有记录，覆盖 3,441 条中的 3,118 条记录。没找到的大多是 AnAge 未收录的无脊椎动物（轮虫、蚊、其他果蝇物种等）；DrugAge 的 "Canis lupus familiaris" 在 AnAge 写作 "Canis familiaris"，属于同义名，**不自动匹配**。
- DrugAge 有 3 个物种存在大小写不同的写法（"Mus Musculus" / "Mus musculus" 等），视图按不区分大小写合并并列出原文写法。
- AnAge 数据文件 4,645 行，release.html 写 "Number of entries: 4,671"，相差 26 行，原因未知，如实记录。

## 第三阶段：ITP 小鼠个体寿命（Mouse Phenome Database）

### 为什么需要个体数据
DrugAge 中每条记录只有一个汇总数字（如"平均寿命 +18%"）。有了**每只小鼠**的死亡或退出年龄，就能自己画生存曲线、做检验、计算置信区间，并检查论文和数据库里的汇总数字能不能被复现。

### 来源
- 项目页：<https://phenome.jax.org/projects/ITP1>（MPD:508；ITP 1 号项目，2004–2026）
- 文件：项目页上的 `ITP_C<年>_Lifespan.xlsx`（每个批次一个文件）。`fetch-itp` 只下载**完全匹配**这个文件名的文件；页面上标为 "Deprecated file" 的 `... w error.xlsx` 旧版不下载，并记录在 manifest 的 `skipped_files` 中。
- 项目页本身也保存进快照（`project_page.html`），从中解析：
  - **处理对照表**：化合物名称、文件中使用的代号、批次、食物中剂量（原文）、开始给药年龄（原文）、MPD 自己的寿命结果摘要（只保存不使用）、参考文献编号；
  - **参考文献列表**：编号 → 引用文字 → PubMed ID。
- 使用条款（2026-12-10 核实，<https://phenome.jax.org/about/termsofuse>）："MPD data contributors waive copyright and related rights … Scholarly citation norms must be followed"。
- 引用：MPD 页面要求引用 RRID:SCR_003212 和 MPD 论文（Bogue et al. 2023, PMID 36330959）；具体数据请引用对应的 ITP 原始论文。

### 字段（`itp_mice`）
| 原始列 | 平台字段 | 说明 |
|---|---|---|
| `population` | 同名 | 都是 UM-HET3 |
| `cohort` | 同名 | 批次，如 C2006；验证规则检查它与文件名一致 |
| `site` | 同名 | TJL / UM / UT |
| `sex` | 同名 | m / f |
| `id` | `mouse_id` | 小鼠编号 |
| `group` | `group_code` | 组别代号（Control 或处理代号，如 Rapa、Res_hi） |
| `dose` / `Rx(ppm)` | `dose_raw`（原文）, `dose_value`（能解析为数字时） | 组合用药等写成文字，原样保留 |
| `age_initiation` / `age_initiation(mo)` | `age_initiation_raw`, `age_initiation_months` | 开始给药年龄（月）；对照组为空 |
| `status` | 同名 | dead = 死亡；removed = 退出研究（删失） |
| `dead` | 同名 | 1 / 0，与 status 一致 |
| `age` / `age(days)` | `age_days` | 死亡或退出时的年龄（天） |
| 没有表头的额外列 | `file_note` | 例如 C2020 中的 "corrected (was 1644)" |
| — | `source_file`, `source_row` | xlsx 文件名和行号（表头为第 1 行），可以在 Excel 中直接核对 |
| — | `treatment_match` | 代号与 MPD 对照表的匹配方式：exact / dose_suffix（如 Res_hi → Res）/ alias（人工复核的别名，见下文"人工复核"）/ 空（不在表中，不猜测） |

C2018–C2020 三个文件把单位写进了列名（`Rx(ppm)`、`age_initiation(mo)`、`age(days)`），平台只接受这三个精确的别名。

### 交叉核对：DrugAge 的 ITP 记录 vs 原始数据（`drugage_itp_crosscheck`）
DrugAge 中 164 条 ITP 记录逐条用原始数据重算（`uv run longevity-lab crosscheck`，实现见 `crosscheck.py`）。

**匹配规则**（确定性，不猜名称）：DrugAge `pubmed_id` → MPD 参考文献编号 → 引用该文献的批次 → 批次内**剂量数字**（DrugAge 剂量文字中 "ppm food" 前的数字，忽略括号里的体重换算）**和开始给药月龄**都相同的唯一一组。两组剂量和月龄完全相同时（如 C2007 的姜黄素和绿茶提取物都是 2000 ppm、4 个月），才用规范化后完全一致的名称区分。同剂量下还有开始年龄不是纯数字的组（不同给药方案，如雷帕霉素"连续 / 隔月 / 停药"）时不匹配，留给人工复核。

**重算口径**：DrugAge 的"平均寿命变化"按原论文报告的平均数或中位数录入，ITP 论文的汇总方式也不同，所以每条记录都在 8 种口径下重算：统计量（中位数 / 平均数）× 汇总（合并实验点 / 各实验点平均）× 对象（全部小鼠 / 活到开始给药年龄的小鼠）。月龄换算为天时按 ITP 论文自己的写法用每月 30 天（Miller 2011：9 个月 = 270 天；Harrison 2009：20 个月 = 600 天）。相差 ≤ 1 个百分点算一致；同时单独报告只用默认口径（合并实验点的中位数，全部小鼠）的严格结果。

**结果**（2026-12-10 快照；括号中是加入人工复核之前的数字）：

| | 条数 |
|---|---|
| 匹配到原始数据 | 164 / 164：自动 142（含 TM5441 经别名匹配的 2 条），人工复核 22（之前：自动 140，未匹配 24） |
| 平均寿命变化一致：严格（默认口径） | 121 / 164（100 / 140） |
| 平均寿命变化一致：宽松（任一口径） | 149 / 164（126 / 140） |
| DrugAge 记为 0%（不显著），原始数据并非 0 | 11 |
| 所有口径都不一致 | 4：卡格列净 C2020 雄性（论文 +14%，现数据 +12.6%）；雷帕霉素 C2009 高剂量雄性（论文 +23%）；亚甲蓝雌性（论文 +1%，现数据对照组中位数变了）——这 3 条 DrugAge 与论文一致；硫代硫酸钠雄性（无法确定） |
| 显著性与分层 log-rank 一致 / 不一致 | 160 / 4：4 条都经原文核实是 **DrugAge 与论文不一致**（见人工复核 R25–R28） |

<details><summary>加入人工复核之前（phase 4a）的结果</summary>

| | 条数 |
|---|---|
| 唯一匹配到原始数据 | 140 / 164 |
| 平均寿命变化一致：严格（默认口径） | 100 / 140 |
| 平均寿命变化一致：宽松（任一口径） | 126 / 140 |
| DrugAge 记为 0%（不显著），原始数据并非 0 | 11 |
| 所有口径都不一致 | 3（卡格列净 C2020 雄性 16 月龄起；雷帕霉素 C2009 高剂量雄性；硫代硫酸钠 C2020 雄性：DrugAge −1%，原始数据 +4% 到 +5%） |
| 显著性与分层 log-rank 一致 / 不一致 | 137 / 3 |
| 未匹配（剂量、月龄或方案对不上或不唯一） | 24：亚甲蓝 DrugAge 27 ppm vs MPD 28 ppm；富马酸二甲酯 10 vs 9 个月；SG1002 16 vs 18 个月、"5–9 个月"；非瑟酮和 C2015 雷帕霉素有多种给药方案；PB125 和 Protandim 是组合或分段剂量；TM5441 的文件代号 `TM` 不在 MPD 对照表中 |

</details>

经原文核实的例子：DrugAge 记录 2608（雷帕霉素，20 个月起，雄性）记为 +9%。按中位数重算是 +19.5%，看似错误。但 Harrison 2009（PMID 19587680，PMC2786175）正文写的是"Mean lifespan increases for males were 5%, 8%, and 15% (TJL, UM, UT)"，三点平均正是 9%。只统计活到 600 天开始给药的小鼠时，重算为 4.9% / 7.5% / 15.1%。所以 DrugAge 是对的，差异来自统计口径。

名称差异由程序只标记、不判断；逐条判断见下面的人工复核（R16–R23）。

### 人工复核（`curation/drugage_itp_review.toml`）
自动交叉核对无法确定的记录，逐条对照**论文原文**写出结论。这是单独的、进 git 的一层：不修改 DrugAge 和 ITP 原始数据，构建时读入 `curation_*` 表。

- **原文来源**：`uv run longevity-lab fetch-pmc` 用 NCBI E-utilities（efetch，db=pmc / db=pubmed）下载复核文件中引用的 PMC 全文 XML 和 PubMed 摘要，保存为快照 `data/raw/pmc/<id>/`，manifest 记录每篇文章自己的许可声明。PMC 网页对自动访问显示人机验证，平台不绕过，只用官方 API。出版商不允许通过接口提供全文的文章（如 PMC3021372、PMC11336000）只能用摘要。原文只在本地用于核对引文，不提交、不分发。
- **自动核对**（每次 build）：每条引文规范化（Unicode NFKC、统一引号 / 破折号 / 空格、合并空白）后必须能在所引原文中**逐字找到**，找不到是 error；引用来源是否就是该 DrugAge 记录所引的论文（`same_paper`）；记录号、`resolve_to` 指向的组、别名的文件代号都必须存在。`source = "url"` 的证据（如 PubChem 查询）只记录查询 URL、看到的结果和日期，无法离线复核。
- **对交叉核对的作用**：`resolve_to` 把自动匹配失败的记录连到指定组，`match_status = matched_by_review`，并在 `match_note` 中写明复核编号和自动匹配失败的原因。复核**不会**覆盖与之不同的自动匹配——那种情况标为 `review_conflict`。组别代号别名（如 C2014 文件代号 `TM` = MPD 表中的 `TM5441`）让 10 个原本对不上 MPD 对照表的代号有了化合物名称。
- **复核人**：`ai_drafted` = AI 根据引文起草，尚未经人确认；人抽查后改为 `user_confirmed`。

**结论**（28 条，2026-12-10）：

| 结论 | 条数 | 例子 |
|---|---|---|
| DrugAge 与论文一致（另一来源不同） | 12 | 富马酸二甲酯：论文表 1 写 10 个月开始，DrugAge 照录，MPD 写 9 个月；卡格列净雄性 +14%、雷帕霉素雄性 +23% 都是论文原值 |
| 论文自身前后不一致 | 3 | 亚甲蓝：结果部分 27 mg/kg，方法部分 28 ppm；SG1002：表 1 写 16 个月，方法写 18 个月；HBX：名称是 benzo**thiazole**，同一句的 CAS 号 835-64-3 在 PubChem 中是 benzo**xazole** |
| **DrugAge 与论文不一致** | 4 | 显著性：阿卡波糖 400 ppm 雌性（论文 p = 0.03，DrugAge 记不显著）；美克洛嗪、霉酚酸、Protandim 的雌性记录（论文写明不显著，DrugAge 记显著） |
| 同一物质的不同写法 | 6 | 4-OH-PBN、MIF098、L-亮氨酸、INT-767、草酰乙酸、中链甘油三酯 |
| 按排除法确定 | 1 | C2014 文件代号 `TM` = TM5441 |
| 公开资料无法确定 | 2 | 硫代硫酸钠雄性数值；DrugAge "16-alpha-hydroxyestradiol"（PubChem 中是雌三醇的同义名）与论文 "16α-hydroxyestriol"（PubChem 查不到）是否同一物质 |

另有 3 条结构标记：HBX、16α-羟基雌三醇（`uncertain`：结构不确定）；PB125、Protandim、中链甘油三酯（`mixture`：混合物，没有单一结构）。后续结构分析应排除或单独处理这些化合物。

### 复现检查：Miller et al. 2011 表 2
- 论文：Miller RA, et al. *J Gerontol A Biol Sci Med Sci.* 2011;66(2):191-201. PMID 20974732，全文 <https://pmc.ncbi.nlm.nih.gov/articles/PMC3021372/>。
- 表 2 给出 C2006 批次每个实验点、每种性别的对照组与雷帕霉素组中位寿命和 P90，口径是"排除退出研究的小鼠"。发表值从原文照录在 `reproduce.py` 中。
- 结果（快照 20261210T030749Z）：12 个中位数中 11 个与论文一致（差 ≤ 0.5 天），UT 雄性对照组复现为 813 天、论文为 780 天，**原因未明**；P90 有 6/12 一致，雷帕霉素组普遍偏高。
- 论文写明的事实：C2006 入组 2,173 只，125 只退出，分析截止 2010-05-12 时有 4 只仍存活。当前文件为 2,172 只、137 只退出，没有存活记录——数据在论文发表后有更新。P90 偏高的一种可能解释（**假设**）是那几只当时还活着的小鼠后来死亡并被补录。
