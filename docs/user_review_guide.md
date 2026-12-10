# 人工抽查指南：5 条最值得看的复核

下面的条目是 AI 起草的；`ai_rechecked` 表示又经过一次独立 AI 复查，`ai_drafted`（如 S82）没有。两种状态都不表示人已确认。
下面 5 条**影响最大**，而且**不需要生物学背景**：只要打开官方页面，对照一个名字、一个数字或一句原文。

确认无误后，把对应条目的 `reviewer = "ai_rechecked"`（或 `"ai_drafted"`）改成
`reviewer = "user_confirmed"`，然后运行 `uv run longevity-lab build`。
觉得不对，就不要改，并记下哪里不对。只有人才能标 `user_confirmed`，AI 不会改这个字段。

定位这五条时使用 [DrugAge 快照清单](../data/raw/drugage/20261210T021259Z/manifest.json)；
对应的 `record_id` 示例为 S01 → 1802、S36 → 87、S82 → 1708、R26 → 1908、R27 → 2094。

---

## 1. S01 L-缬氨酸：DrugAge 给的结构是另一种分子
文件：`curation/structure_review.toml`，`id = "S01"`

- **核对什么**：DrugAge 给 L-Valine 的 PubChem 编号是 24900695。
- **怎么看**：
  1. 打开 https://pubchem.ncbi.nlm.nih.gov/compound/24900695 ，页面标题不是 valine，分子式是 C25H32FN5O3。
  2. 再打开 https://pubchem.ncbi.nlm.nih.gov/compound/6287 ，标题是 L-Valine，分子式 C5H11NO2。
- **为什么重要**：如果用了错的结构，这个氨基酸的分子量、相似性、靶点全都会算错。

## 2. S36 3,4'-二羟基黄酮：撇号位置不同就是另一种分子
文件：`curation/structure_review.toml`，`id = "S36"`

- **核对什么**：名称 3,4'-Dihydroxyflavone 与 DrugAge 给的 CID 145726 的标题是否相同。
- **怎么看**：
  1. 打开 https://pubchem.ncbi.nlm.nih.gov/compound/145726 ，标题是 **3',4'**-Dihydroxyflavone，3 后面多一个撇号。
  2. 打开 https://pubchem.ncbi.nlm.nih.gov/compound/688715 ，标题是 **3,4'**-Dihydroxyflavone。
- **背景**：撇号表示羟基在另一个苯环上，所以这两个名字是羟基位置不同的两种分子。
- **为什么重要**：我们的名称比较曾经忽略撇号，结果漏掉了这类错误（同类错误还有 S83、S84）。

## 3. S82 JSK：DrugAge 给的结构不是 JS-K
文件：`curation/structure_review.toml`，`id = "S82"`（`ai_drafted`：第三遍复查时新写的，还没有经过独立复查）

- **核对什么**：DrugAge 引用[同一篇论文](https://pubmed.ncbi.nlm.nih.gov/33008901/)的果蝇记录（1708）写作 JSK，线虫记录（1706、1707）写作 JS-K，两组记录给的 PubChem 编号不同。先区分数据库写了什么，再判断论文本身能否确定实验用的是哪个分子。
- **怎么看**：
  1. 打开 https://pubchem.ncbi.nlm.nih.gov/compound/138454288 （DrugAge 给 JSK 的编号）。
  2. 打开 https://pubchem.ncbi.nlm.nih.gov/compound/5473268 （JS-K，一氧化氮供体）。
  3. 对比两者的分子式和结构图，确认是两种完全不同的分子。
- **结论**：这条的结论是"不用于结构分析"，没有替 DrugAge 改成 JS-K，因为那只是推断。

## 4. R26 美克洛嗪雌性：DrugAge 标"显著"，论文说"不显著"
文件：`curation/drugage_itp_review.toml`，`id = "R26"`

- **核对什么**：论文原文是否写着 "Neither Asta nor Mec significantly altered the female lifespan"。
- **怎么看**：
  1. 打开 https://pmc.ncbi.nlm.nih.gov/articles/PMC10828146/ （网页可能要求人机验证，人可以正常通过）。
  2. 在 Results 部分搜索这句话。Mec = meclizine（美克洛嗪）。
- **为什么重要**：直接用 DrugAge 的标记，会把论文报告的“不显著”读成“显著”。不显著也不等于已证明没有效果。

## 5. R27 霉酚酸雌性：p = 0.05 算不算显著
文件：`curation/drugage_itp_review.toml`，`id = "R27"`

- **核对什么**：同一篇论文（PMC10828146）。
  1. 标题里有 "mycophenolic acid ... do not significantly affect lifespan in either sex"。
  2. 表 1 中霉酚酸（MPA）雌性一行写着 p = 0.05。
  3. 方法部分写显著的标准是 "p < 0.05"。
- **背景**：0.05 不小于 0.05，所以按论文自己的标准不显著；DrugAge 却标成了显著。
  我们用原始数据重算，p = 0.054。

---

**另外**：`curation/` 里还有 S80–S86 共 7 条是第三遍复查时新写的（`ai_drafted`），还没有经过独立复查，如果有时间也可以看。
看法同上：打开 PubChem 页面，对照名称和分子式。
