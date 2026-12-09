# 数据源

## DrugAge

- 主页：<https://genomics.senescence.info/drugs/>
- 下载：<https://genomics.senescence.info/drugs/dataset.zip>（含 `drugage.csv` 和 `release.html`）
- 维护者：Human Ageing Genomic Resources (HAGR)，de Magalhães 实验室
- 许可：CC BY 3.0；条款 <https://genomics.senescence.info/legal.html>
- 引用：Barardo et al. (2017) *Aging Cell* 16(3):594-597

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
| — | `record_id` | 原始 CSV 行号（1 起），溯源用 |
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
