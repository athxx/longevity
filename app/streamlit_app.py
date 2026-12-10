"""Longevity Lab - DrugAge research workbench.

Run: ``uv run streamlit run app/streamlit_app.py``
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import streamlit as st

from longevity_lab import ageing_genes, charts, config, crosscheck, queries, reproduce, survival
from longevity_lab.charts import SIG_LABEL, SIG_ORDER
from longevity_lab.clean import normalize_name
from longevity_lab.sources import alliance, chembl, chembl_bulk, hagr, pubchem, reactome
from longevity_lab.sources import itp as itp_source

st.set_page_config(page_title="Longevity Lab · DrugAge", layout="wide")


@st.cache_resource(max_entries=2)
def get_con(db: str, mtime_ns: int):
    """Cached per (path, mtime): a rebuilt database is picked up without restarting the app."""
    return queries.connect(Path(db))


try:
    db = config.db_path()
    if not db.is_file():
        raise FileNotFoundError(f"Database not found at {db}. Run `longevity-lab build` first.")
    con = get_con(str(db), db.stat().st_mtime_ns)
except FileNotFoundError as e:
    st.error(str(e))
    st.code("uv run longevity-lab fetch-drugage\nuv run longevity-lab fetch-pubmed\n"
            "uv run longevity-lab build", language="bash")
    st.stop()

theme = getattr(st.context, "theme", None)
MODE = "dark" if theme is not None and getattr(theme, "type", None) == "dark" else "light"

snaps = {s["source"]: s for s in queries.snapshots(con)}
da = snaps["drugage"]["manifest"]
bundled = da.get("bundled_release") or {}
site = da.get("site_announced_release") or {}

# ---------------------------------------------------------------- header ----------------------
st.title("Longevity Lab · DrugAge 科研工作台")
FMT = queries.build_info(con).get("drugage_format", "csv")
N_ROWS = con.execute("SELECT count(*) FROM drugage").fetchone()[0]
if FMT == "json":
    same = site.get("entries") == N_ROWS
    st.caption(
        f"数据：DrugAge 网站数据接口（JSON，{N_ROWS} 条"
        + (f"，与官网公告 Build {site.get('build')} 的条目数一致）" if same else "）")
        + f" · 快照 {da['snapshot_id']} · 下载于 {da['downloaded_at_utc']} · 许可 {da['license']}")
    if not same:
        st.warning(f"JSON 接口返回 {N_ROWS} 条，官网公告 Build {site.get('build')} 为 "
                   f"{site.get('entries')} 条。")
    st.caption(f"说明：官方 CSV 下载包仍为 Build {bundled.get('build', '?')}"
               f"（{bundled.get('release_date', '?')}），平台改用网站检索表背后的 JSON 接口"
               "（未公开文档）；两者的逐条差异见“数据质量与局限性”。")
else:
    st.caption(
        f"数据：DrugAge Build {bundled.get('build', '?')}"
        f"（发布日期 {bundled.get('release_date', '?')}）"
        f" · 快照 {da['snapshot_id']} · 下载于 {da['downloaded_at_utc']} · 许可 {da['license']}"
    )
    if site.get("build") and bundled.get("build") and site["build"] != bundled["build"]:
        st.warning(
            f"DrugAge 官网公告 Build {site['build']}（{site.get('release_date')}，"
            f"{site.get('entries')} 条），但官方下载包内的版本说明为 Build {bundled['build']}。"
            "本平台展示的是实际下载到的数据。"
        )
st.info(
    "本平台展示的是**模式生物**（线虫、果蝇、小鼠等）中已发表的寿命实验记录，"
    "不构成任何医疗或用药建议。动物实验中的寿命延长不代表对人类有效或安全。",
    icon=":material/info:",
)

# ---------------------------------------------------------------- filters (one row) -----------
sp = queries.species_counts(con)
sp_label = {r.species: f"{r.species} ({r.n_records})" for r in sp.itertuples()}
c1, c2, c3, c4 = st.columns([3, 4, 3, 1.4])
text = c1.text_input("化合物名称（包含匹配）", placeholder="如 rapamycin, metformin")
species = c2.multiselect("物种", sp["species"].tolist(), format_func=sp_label.get,
                         placeholder="全部物种")
sig = c3.multiselect("平均寿命显著性", SIG_ORDER, format_func=SIG_LABEL.get,
                     placeholder="全部")
itp = c4.checkbox("仅 ITP", help="NIA Interventions Testing Program：多中心、预注册的小鼠实验")
flt = dict(text=text, species=species, significance=sig, itp_only=itp)

records = queries.search_records(con, **flt)
st.markdown(f"**当前筛选：{len(records)} 条记录 · "
            f"{records['compound_name'].nunique()} 种化合物 · "
            f"{records['pubmed_id'].nunique()} 篇文献**")

LINK = st.column_config.LinkColumn
REC_COLS = {
    "record_id": st.column_config.NumberColumn("记录号", help="在原始数据文件中的行号（1 起）"),
    "drugage_id": st.column_config.NumberColumn("DrugAge ID", format="%d",
                                                help="DrugAge 自己的记录编号（JSON 接口提供）"),
    "compound_name": "化合物", "species": "物种", "strain": "品系", "gender": "性别",
    "dosage": "剂量", "age_at_initiation": "起始年龄", "treatment_duration": "处理时长",
    "avg_lifespan_change_pct": st.column_config.NumberColumn("平均寿命变化 %", format="%.1f"),
    "avg_lifespan_significance": "平均寿命显著性",
    "max_lifespan_change_pct": st.column_config.NumberColumn("最大寿命变化 %", format="%.1f"),
    "max_lifespan_significance": "最大寿命显著性",
    "weight_change_pct": st.column_config.NumberColumn("体重变化 %", format="%.1f"),
    "weight_change_significance": "体重显著性", "is_itp": "ITP",
    "pubmed_id": st.column_config.NumberColumn("PubMed ID", format="%d"),
    "pubmed_url": LINK("文献链接", display_text="PubMed"),
    "paper_title": "论文标题", "pub_year": st.column_config.NumberColumn("年份", format="%d"),
    "journal": "期刊", "control_average": "对照组寿命（原文单位）", "pvalue": "p 值（原文）",
    "notes": "DrugAge 备注",
}

# Compounds in the current filter, most-studied first (used by several tabs).
names = records["compound_name"].value_counts().index.tolist()

(tab_search, tab_mech, tab_struct, tab_chem, tab_act, tab_genes, tab_itp, tab_stats, tab_refs,
 tab_quality, tab_source) = st.tabs(
    ["化合物与研究结果", "作用机制（靶点 · 通路）", "化学结构", "化学空间 · 相似性",
     "实验活性 · 结构类似物", "衰老基因 · 物种寿命", "ITP 小鼠生存分析", "统计图表",
     "文献来源", "数据质量与局限性", "数据来源与引用"])

# ---------------------------------------------------------------- search ----------------------
with tab_search:
    summary = queries.compound_summary(con, **flt)
    st.subheader("化合物 × 物种 汇总")
    st.caption("描述性统计：同一化合物的条目在剂量、品系、性别和实验方案上各不相同，"
               "且同一论文的多条记录并不独立。中位数不是 meta 分析的效应量。")
    st.dataframe(summary, hide_index=True, column_config={
        "compound_name": "化合物", "species": "物种", "n_records": "条目数",
        "n_publications": "文献数", "n_with_avg_value": "有平均寿命数值",
        "median_avg_change_pct": st.column_config.NumberColumn("中位平均寿命变化 %",
                                                               format="%.1f"),
        "min_avg_change_pct": st.column_config.NumberColumn("最小 %", format="%.1f"),
        "max_avg_change_pct": st.column_config.NumberColumn("最大 %", format="%.1f"),
        "n_sig_increase": "显著延长条目", "n_sig_decrease": "显著缩短条目", "any_itp": "含 ITP",
    })

    if names:
        st.subheader("单个化合物：逐条实验结果")
        default = 0
        if text:
            exact = [i for i, n in enumerate(names) if n.casefold() == text.strip().casefold()]
            default = exact[0] if exact else 0
        chosen = st.selectbox("选择化合物", names, index=default)
        rec = records[records["compound_name"] == chosen]
        st.altair_chart(charts.compound_dotplot(rec, MODE), width="stretch")
        st.caption("每个点 = DrugAge 中的一条记录（一个剂量/品系/性别组合）。"
                   "竖直虚线 = 0%（与对照组相同）。纵向抖动仅为避免重叠。")
        st.dataframe(rec, hide_index=True, column_config=REC_COLS)
    else:
        st.info("没有符合条件的记录。")

# ---------------------------------------------------------------- mechanisms ------------------
with tab_mech:
    cov = queries.annotation_coverage(con)
    if not cov["queried"]:
        st.info("尚未获取作用机制数据。依次运行：")
        st.code("uv run longevity-lab fetch-pubchem\nuv run longevity-lab fetch-chembl\n"
                "uv run longevity-lab fetch-reactome\nuv run longevity-lab build", language="bash")
    else:
        st.markdown("""
| 这一页的数据 | 证据类型 |
|---|---|
| DrugAge 名称 → PubChem 化合物 | **自动名称匹配**，可能出错，请看下方的匹配标记 |
| ChEMBL 作用机制与靶点 | **人工整理**的已知机制，附参考来源；主要覆盖已上市/临床药物 |
| Reactome 通路 | **人工整理**的人类通路成员关系 |
| 靶点/通路汇总 | **统计关联**（描述性），不代表该靶点导致寿命变化 |
""")
        m1, m2, m3, m4, m5 = st.columns(5)
        m1.metric("DrugAge 化合物", cov["compounds"])
        m2.metric("PubChem 唯一匹配", cov["pubchem_unique"])
        m3.metric("在 ChEMBL 中", cov["in_chembl"])
        m4.metric("有已整理机制", cov["with_mechanism"])
        m5.metric("涉及人类通路", cov["pathways"])

        st.subheader("单个化合物：结构 → 靶点 → 通路")
        mech_keys = {r[0] for r in con.execute(
            "SELECT DISTINCT compound_key FROM compound_mechanisms").fetchall()}
        only_mech = st.checkbox("只列出有已整理作用机制的化合物", value=True)
        opts = [n for n in names if not only_mech or normalize_name(n) in mech_keys]
        if not opts:
            st.info("当前筛选中没有符合条件的化合物。")
        else:
            pw_keys = {r[0] for r in con.execute(
                "SELECT DISTINCT compound_key FROM compound_pathways").fetchall()}
            first_pw = next((i for i, n in enumerate(opts) if normalize_name(n) in pw_keys), 0)
            if text:
                exact = [i for i, n in enumerate(opts) if normalize_name(n) == normalize_name(text)]
                first_pw = exact[0] if exact else first_pw
            pick = st.selectbox("选择化合物", opts, index=first_pw, key="mech_compound")
            ident = queries.compound_identity(con, pick)
            if ident is None:
                st.warning("该化合物不在 PubChem 快照中。")
            else:
                status = ident["match_status"]
                if status == "unique":
                    st.caption("CID 来源：" + ("DrugAge 提供" if ident["id_source"] == "drugage"
                                              else "PubChem 名称自动匹配"))
                    st.markdown(
                        f"**PubChem:** [{ident['pubchem_title']} (CID {ident['pubchem_cid']})]"
                        f"({ident['pubchem_url']}) · 分子式 `{ident['molecular_formula']}` · "
                        f"InChIKey `{ident['inchikey']}`")
                    if ident["multi_component"]:
                        st.warning("PubChem 记录由多个组分构成（盐、水合物或混合物），"
                                   "请确认这是 DrugAge 指的物质。")
                    if ident["title_matches"] is False:
                        st.caption(f"通过同义词匹配：DrugAge 名称“{pick}”≠ PubChem 标题"
                                   f"“{ident['pubchem_title']}”。")
                elif status == "multiple":
                    st.warning(f"名称对应多个 PubChem 化合物 {ident['all_cids']}，未自动选择。")
                else:
                    st.info("PubChem 中没有按名称找到该物质（提取物、混合物或非标准名称常见）。")
                if isinstance(ident.get("molecule_chembl_id"), str):
                    phase = ident["max_phase"]
                    phase_txt = ("已批准上市 (4)" if phase == 4 else
                                 f"最高临床阶段 {phase:g}" if phase == phase and phase
                                 else "无临床阶段信息")
                    st.markdown(
                        f"**ChEMBL:** [{ident['chembl_pref_name'] or ident['molecule_chembl_id']}]"
                        f"(https://www.ebi.ac.uk/chembl/explore/compound/"
                        f"{ident['parent_chembl_id']}) · 母体 `{ident['parent_chembl_id']}` · "
                        f"{phase_txt} · 匹配方式："
                        + ("结构 InChIKey 完全一致" if ident["match_method"] == "inchikey"
                           else "ChEMBL 同义词精确匹配"))
                    if ident.get("pubchem_structure_mismatch") is True:
                        st.warning("PubChem 记录的结构与 ChEMBL 中同名分子的结构不一致"
                                   "（两个数据库对该物质的结构表示不同），此处使用 ChEMBL 的分子。")
            mech = queries.compound_mechanisms(con, pick)
            if mech.empty:
                st.info("ChEMBL 没有为该化合物整理作用机制。这表示“未被整理”，"
                        "不表示它没有靶点。")
            else:
                st.markdown("**已整理的作用机制（ChEMBL）**")
                st.dataframe(mech, hide_index=True, column_config={
                    "mechanism_of_action": "作用机制", "action_type": "作用类型",
                    "target_name": "靶点", "target_type": "靶点类型",
                    "target_organism": "靶点物种", "direct_interaction": "直接作用",
                    "target_chembl_id": None, "uniprot": "UniProt 蛋白",
                    "references": "机制来源",
                    "chembl_target_url": LINK("ChEMBL", display_text="查看靶点")})
                pw = queries.compound_pathways(con, pick)
                st.markdown(f"**靶点蛋白参与的人类通路（Reactome，{len(pw)} 条）**")
                st.caption("通路成员关系 ≠ 该化合物改变了整条通路；"
                           "同一蛋白常参与多条通路。")
                st.dataframe(pw, hide_index=True, column_config={
                    "pathway_name": "通路", "top_level_pathways": "上层类别",
                    "reactome_id": None, "reactome_url": LINK("Reactome", display_text="查看"),
                    "via_proteins": "经由蛋白", "via_targets": "经由靶点"})

        st.subheader("靶点总览（统计关联）")
        st.caption("统计 DrugAge 中作用于每个靶点的化合物数，以及其中至少有一条“显著延长平均寿命”"
                   "记录的化合物数。物种筛选生效。注意：研究得多的化合物更容易出现显著结果；"
                   "这里只是描述，不能说明靶点与寿命之间的因果关系。")
        tov = queries.target_overview(con, species=species)
        if tov.empty:
            st.info("当前筛选下没有带靶点信息的化合物。")
        else:
            st.altair_chart(charts.target_bar(tov.head(20), MODE), width="stretch")
            with st.expander(f"全部 {len(tov)} 个靶点（数据表）"):
                st.dataframe(tov, hide_index=True, column_config={
                    "target_name": "靶点", "target_type": "类型", "target_organism": "物种",
                    "target_chembl_id": "ChEMBL ID", "n_compounds": "化合物数",
                    "n_compounds_sig_increase": "有显著延长记录",
                    "n_compounds_sig_decrease": "有显著缩短记录", "n_records": "DrugAge 条目",
                    "compounds": "化合物"})
        tl = queries.targetless_mechanisms(con)
        if not tl.empty:
            n_tl = int(tl.n_compounds.sum())
            with st.expander(f"没有特定分子靶点的已整理机制（{n_tl} 个化合物）"):
                st.caption("ChEMBL 把一些物质的机制记录为“补充剂”“未知”“抗氧化”等，"
                           "没有对应的蛋白质靶点，因此不计入上面的靶点总览。")
                st.dataframe(tl, hide_index=True, column_config={
                    "mechanism_of_action": "ChEMBL 记录的机制", "n_compounds": "化合物数",
                    "compounds": "化合物"})
        st.subheader("通路总览（统计关联）")
        st.caption("注意：排在前面的多是**已知药物靶点集中**的通路（例如 G 蛋白偶联受体信号），"
                   "这反映的是 ChEMBL 中已整理药物的分布，而不是通路与衰老的关联强度。"
                   "一个蛋白往往参与很多条通路，所以同一个化合物会被计入多条通路。")
        pov = queries.pathway_overview(con, species=species)
        if not pov.empty:
            st.dataframe(pov, hide_index=True, column_config={
                "pathway_name": "通路", "top_level_pathways": "上层类别", "reactome_id": "ID",
                "n_compounds": "化合物数", "n_compounds_sig_increase": "有显著延长记录",
                "n_compounds_sig_decrease": "有显著缩短记录"})

# ---------------------------------------------------------------- ITP survival ----------------
SEX_LABEL = {"f": "雌性 (f)", "m": "雄性 (m)"}
STAT_LABEL = {"control_median": "对照组中位寿命（天）", "treated_median": "处理组中位寿命（天）",
              "median_pct_change": "中位寿命变化 %", "control_p90": "对照组 P90（天）",
              "treated_p90": "处理组 P90（天）", "p90_pct_change": "P90 变化 %"}

with tab_struct:
    cs = queries.compound_structures(con)
    if cs.empty:
        st.info("尚未获取结构数据。运行 `uv run longevity-lab fetch-pubchem`、"
                "`fetch-structures`，然后 `build`。")
    else:
        STATUS = {"single_component": "单一分子，直接使用",
                  "salt_parent": "盐 / 水合物 → 使用 PubChem 母体化合物",
                  "reviewed": "人工复核后指定结构",
                  "excluded_inorganic": "排除：无机物（不含碳）",
                  "excluded_metal": "排除：含金属（活性物种可能是金属本身）",
                  "excluded_by_review": "排除：人工复核（混合物 / 提取物 / 结构不确定）",
                  "needs_review": "待复核",
                  "no_structure": "没有 PubChem 结构（名称查不到）"}
        CHECK = {"same": "完全相同", "same_record": "ChEMBL 存的是同一个盐记录",
                 "same_connectivity": "骨架相同，立体构型 / 电荷不同",
                 "differs": "骨架不同（均已人工复核）", "no_chembl": "ChEMBL 中没有",
                 "no_chembl_structure": "ChEMBL 记录没有结构",
                 "not_applicable": "没有分析用结构"}
        usable = cs["structure_status"].isin(["single_component", "salt_parent", "reviewed"])
        st.subheader("每个化合物用于结构分析的化学结构")
        st.markdown(f"""
DrugAge 提供的 PubChem 记录，或按名称自动匹配到的记录，不一定是结构分析应该用的分子：
- **盐**：例如"盐酸二苯海拉明"的有效成分是二苯海拉明，氯化氢只是让药物更稳定、更易溶的成盐部分；
- **含金属的盐或配合物**：例如铜盐真正起作用的可能是铜离子，PubChem 给的"母体"却是
  去掉金属的有机部分，那是另一种物质；
- **混合物或提取物**：例如鱼油、植物提取物，没有单一结构；
- **CID 错误**：例如 DrugAge 给 L-缬氨酸的 CID 实际是另一种分子。

本表按固定规则处理，规则处理不了的逐条人工复核；复核中的每个事实都会在构建时与保存的
PubChem / ChEMBL / 论文原文自动核对。**{int(usable.sum())}/{len(cs)}** 个化合物有可用于分析的结构。
""")
        cnt = cs["structure_status"].map(STATUS).value_counts().rename("化合物数")
        st.dataframe(cnt, width="content")
        pick = st.multiselect("状态", list(STATUS), default=["reviewed", "excluded_by_review",
                                                            "excluded_metal", "salt_parent"],
                              format_func=STATUS.get, key="struct_status")
        view = cs[cs["structure_status"].isin(pick)] if pick else cs
        st.dataframe(view.assign(structure_status=view["structure_status"].map(STATUS),
                                 chembl_check=view["chembl_check"].map(CHECK)),
                     hide_index=True, column_config={
            "compound_key": None, "compound_name": "化合物（DrugAge）",
            "record_cid": st.column_config.NumberColumn("原记录 CID", format="%d"),
            "id_source": "CID 来源", "record_title": "原记录名称", "record_formula": "原记录分子式",
            "covalent_unit_count": "组分数", "structure_status": "状态", "basis": "依据",
            "note": "说明",
            "analysis_cid": st.column_config.NumberColumn("分析用 CID", format="%d"),
            "analysis_title": "分析用结构名称", "analysis_formula": "分子式",
            "analysis_inchikey": "InChIKey", "analysis_smiles": "SMILES",
            "molecule_chembl_id": "ChEMBL 分子", "chembl_inchikey": None,
            "chembl_check": "与 ChEMBL 结构比较", "review_id": "复核编号", "reviewer": "复核人"})
        st.caption("CID 来源：drugage = DrugAge 提供；name_lookup = 按名称自动匹配"
                   "（未经人工整理）。组分数 > 1 表示盐、水合物或混合物"
                   "（PubChem CovalentUnitCount）。")

        rv = queries.structure_reviews(con)
        if not rv.empty:
            st.subheader("结构人工复核")
            ev = queries.structure_review_evidence(con)
            n_draft = int((rv["reviewer"] != "user_confirmed").sum())
            n_re = int((rv["reviewer"] == "ai_rechecked").sum())
            st.markdown(f"{len(rv)} 条复核，{int((ev['check'] == 'verified').sum())}/{len(ev)} "
                        f"个事实已与保存的原始记录核对一致。"
                        f"**{n_draft} 条由 AI 起草、尚未经人确认**（其中 {n_re} 条已经过"
                        "第二遍独立 AI 复查并按复查意见修改）。")
            rid = st.selectbox("查看复核", rv["review_id"].tolist(), key="struct_rid",
                               format_func=lambda i: f"{i} · " + rv.loc[
                                   rv["review_id"] == i, "compound_name"].iloc[0])
            r = rv[rv["review_id"] == rid].iloc[0]
            act = (f"使用 CID {int(r['analysis_cid'])}" if r["decision"] == "use_cid"
                   else "不用于结构分析")
            st.markdown(f"**{r['compound_name']}** · {r['conclusion']} · **{act}**\n\n"
                        f"{r['explanation']}")
            CHK = {"verified": "✅ 与保存的记录一致", "mismatch": "❌ 与保存的记录不一致",
                   "not_fetched": "⚠️ 记录未下载", "not_applicable": "ℹ️ 无法离线核对",
                   "invalid": "❌ 格式错误"}
            st.dataframe(ev[ev["review_id"] == rid].assign(
                check=lambda d: d["check"].map(CHK)), hide_index=True, column_config={
                "review_id": None, "evidence_no": "#", "source": "来源", "key": "对象",
                "field": "字段", "expected": "复核中写的值 / 引文", "observed": "保存的记录",
                "check": "核对"})

with tab_chem:
    desc = queries.compound_descriptors(con)
    if desc.empty:
        st.info("尚未计算分子描述符。运行 `uv run longevity-lab fetch-structures`，然后 `build`。")
    else:
        st.subheader("分子描述符与结构相似性（RDKit 计算）")
        st.markdown(f"""
只对"化学结构"页中有分析用结构的 **{len(desc)}** 个化合物计算（盐用母体、混合物和含金属的排除）。

- **分子描述符**：从二维结构**计算**出来的数，例如分子量、cLogP（脂溶性的**估算**值，越大越"油"）、
  TPSA（极性表面积的估算，与能否穿过细胞膜有关）、氢键供体 / 受体数、可旋转键数。
  都是【计算预测】，不是实验测量值；不同算法（RDKit 与 PubChem）的结果会有差别，下面列出两者的比较。
- **Lipinski 五规则**：口服药物的经验规则（分子量 ≤ 500、cLogP ≤ 5、供体 ≤ 5、受体 ≤ 10），
  只是经验，不代表活性好坏。
- **结构相似性**：用 Morgan 指纹（把分子拆成局部片段的"条形码"）计算 Tanimoto 相似度，0–1，
  越大越像。"结构相似"是计算事实；"结构相似 → 作用相似"只是【科学假设】，例外很多。
""")
        sp = queries.chemical_space(con)
        pick = st.selectbox("选一个化合物，查看结构最相似的化合物", sorted(desc["compound_name"]),
                            index=None, key="chem_pick", placeholder="（可选）")
        nb = queries.similar_compounds(con, pick) if pick else pd.DataFrame()
        hl = ([pick] + nb.loc[nb["rank"] <= 5, "neighbour_name"].tolist()) if pick else []
        st.markdown("**化学空间图**：每个点是一个化合物，位置由 10 个描述符做主成分分析得到；"
                    "距离近 = 描述符相近。**这是结构分布图，不是活性地图。**")
        st.altair_chart(charts.chemical_space_scatter(sp, hl, MODE), width="stretch")
        if pick:
            st.markdown(f"**{pick}** 的 10 个最相似化合物（Tanimoto，Morgan 指纹 r=2）")
            st.dataframe(nb, hide_index=True, column_config={
                "rank": "排名", "neighbour_name": "化合物", "tanimoto": "相似度",
                "same_scaffold": "Murcko 骨架相同", "n_drugage_records": "DrugAge 记录数"})
            st.caption("近邻也来自 DrugAge（都是做过寿命实验的化合物）。相似度高并不意味着"
                       "实验结果相同，请到\"化合物与研究结果\"页查看各自的原始记录。")
        with st.expander("描述符明细与 PubChem 计算值对比"):
            st.dataframe(desc.drop(columns=["compound_key"]), hide_index=True)
            for r in con.execute("""SELECT check_id, message FROM validation_results
                                    WHERE check_id LIKE 'chemistry.%'""").fetchall():
                st.caption(f"`{r[0]}`：{r[1]}")
            st.caption("PubChem 的 XLogP3 与 RDKit 的 Crippen cLogP 是不同的估算方法，"
                       "数值不同是正常的；TPSA 两者定义接近，应基本一致。")

with tab_act:
    cov = queries.activity_coverage(con)
    st.subheader("ChEMBL 实验活性：化合物在体外实验中对哪些蛋白有作用、作用多强")
    if cov.empty:
        st.info("尚未获取 ChEMBL 活性数据。运行 `uv run longevity-lab fetch-bioactivity`，"
                "然后 `build`。")
    else:
        st.markdown("""
- **活性数据**：论文里报告的体外实验结果，例如"化合物 X 抑制蛋白 Y 的 IC50 = 10 nM"
  （IC50 = 把蛋白活性抑制一半所需的浓度）。ChEMBL 从论文中整理出来。
- **pChEMBL** 把不同类型的测量（IC50、EC50、Ki、Kd 等）换成同一个刻度：
  pChEMBL = −log₁₀(摩尔浓度)。**6 = 1 µM，7 = 100 nM，9 = 1 nM，数值越大作用越强。**
  只导入有 pChEMBL 值的结果（有确切数值的剂量-反应实验），所以"没有数据"只表示没有可比较的测量，
  **不表示没有作用**。
- 【已验证事实】"在某个实验中测得 pChEMBL = 7"。
- 【不能推出】体外对蛋白有作用 ≠ 这就是它延长寿命的机制；一次实验也可能有误差。
  "作用机制"页的靶点是人工整理的机制，本页是原始测量，两者用"是整理机制靶点"一列对应。
- 化合物用**复核后的分析用结构**（"化学结构"页）对应到 ChEMBL，只用 InChIKey 完全一致，
  或经复核确认是同一化合物的不同写法；立体异构体不同的不使用（立体异构体的活性可以差很多）。
""")
        st.dataframe(cov, hide_index=True, column_config={
            "match_method": "对应方式", "n_compounds": "化合物数"})
        st.caption("analysis_inchikey = InChIKey 完全一致；"
                   "review_same_compound = 复核确认同一化合物；"
                   "stereo_differs = ChEMBL 只有另一个立体异构体（不使用）；"
                   "ambiguous = 一个 InChIKey 对应多个 ChEMBL 母体（不使用）；"
                   "not_in_chembl = ChEMBL 中没有。")
        act_names = con.execute("""SELECT DISTINCT compound_name FROM compound_target_activity
                                   ORDER BY 1""").df()["compound_name"].tolist()
        c1, c2 = st.columns([3, 1])
        apick = c1.selectbox("选择化合物", act_names, index=None, key="act_pick",
                             placeholder=f"{len(act_names)} 个化合物有活性数据")
        minp = c2.number_input("最低 pChEMBL（中位数）", 0.0, 12.0, 6.0, 0.5, key="act_min")
        if apick:
            ta = queries.compound_activity(con, apick, minp)
            st.dataframe(ta.drop(columns=["parent_chembl_id"]), hide_index=True,
                         column_config={
                             "target_name": "靶点", "target_organism": "物种",
                             "target_type": "靶点类型", "median_pchembl": "pChEMBL 中位数",
                             "min_pchembl": "最小", "max_pchembl": "最大",
                             "n_activities": "测量数", "n_assays": "实验数",
                             "n_documents": "文献数", "standard_types": "测量类型",
                             "assay_types": "实验类型", "max_confidence": "靶点置信度",
                             "is_mechanism_target": "是整理机制靶点",
                             "target_chembl_id": "ChEMBL 靶点"})
            st.caption("实验类型：B = 结合实验，F = 功能实验。靶点置信度 9 = 实验直接针对单个蛋白；"
                       "较低的值表示靶点是蛋白复合物、同源蛋白、细胞系或生物体。"
                       "已去掉 ChEMBL 标注为数据可疑（data_validity_comment）或可能重复的测量。")
            tsel = st.selectbox("查看某个靶点的每一条测量", ta["target_chembl_id"].tolist(),
                                format_func=lambda x: ta.set_index("target_chembl_id")
                                .loc[x, "target_name"], index=None, key="act_target")
            if tsel:
                st.dataframe(queries.activity_records(con, apick, tsel), hide_index=True)
                st.caption("每条测量可追溯：activity_id → ChEMBL "
                           "https://www.ebi.ac.uk/chembl/api/data/activity/<activity_id>.json；"
                           "pubmed_id = 原始论文；raw_line = 快照 activities.jsonl 中的行号。")
        st.markdown("**测得作用的人类靶点中，哪些是已知衰老相关基因**（只用靶点置信度 9 的"
                    "单蛋白实验，按 pChEMBL 中位数筛选）")
        st.dataframe(queries.activity_ageing_genes(con, minp), hide_index=True, column_config={
            "compound_name": "化合物", "gene_symbol": "基因", "target_name": "靶点",
            "median_pchembl": "pChEMBL 中位数", "n_activities": "测量数", "n_documents": "文献数",
            "in_genage_human": "GenAge", "genage_why": "GenAge 收录理由",
            "in_cellage": "CellAge", "cellage_senescence_effects": "CellAge：对细胞衰老的作用",
            "is_mechanism_target": "是整理机制靶点"})
        st.caption("【统计关联】化合物在体外对该蛋白有作用，且该基因被 GenAge / CellAge 收录。"
                   "不说明作用方向，也不说明化合物通过它影响寿命。")
        for r in con.execute("""SELECT check_id, message FROM validation_results
                                WHERE check_id LIKE 'bioactivity.%'""").fetchall():
            st.caption(f"`{r[0]}`：{r[1]}")

    st.divider()
    st.subheader("结构类似物：与\"多篇论文报告延寿\"的化合物结构相似、但 DrugAge 中没有记录的分子")
    aq = queries.analogue_queries(con)
    if aq.empty:
        st.info("尚未运行类似物搜索。运行 `uv run longevity-lab fetch-chembl-structures`，"
                "然后 `uv run longevity-lab analogues --run`，再 `build`。")
    else:
        st.markdown(f"""
- **出发点**：{len(aq)} 个化合物，在 DrugAge 中至少有 **2 篇不同论文**报告平均寿命显著延长
  （任何物种）。这个"至少 2 篇"是我们定的规则，用来排除只有一篇报告的结果。
- **搜索范围**：ChEMBL 发布版中的全部化合物结构（约 250 万个），用与"化学空间"页相同的
  Morgan 指纹计算 Tanimoto 相似度。
- **"DrugAge 中没有记录"** 只表示 DrugAge 里没有这个结构的寿命实验，**不表示没人研究过**。
- 【科学假设】结构相似的分子可能有相似的作用——只是研究线索，例外很多；动物结果也不能外推到人。
  **这里不是用药建议。**
""")
        st.dataframe(aq, hide_index=True, column_config={
            "compound_name": "出发化合物", "n_papers_increase": "报告显著延寿的论文数",
            "n_papers_decrease": "报告显著缩短寿命的论文数", "n_papers_total": "论文总数",
            "species": "报告延寿的物种", "n_hits": "相似分子数 (≥0.6)",
            "found_itself": "在 ChEMBL 中找到自身",
            "search_smiles_source": "用于比较的结构写法"})
        st.caption("同一个分子可以有不同的写法（互变异构体：氢原子和双键的位置不同），指纹会因此不同"
                   "——例如二甲双胍在 PubChem 和 ChEMBL 中的写法，相似度只有 0.36。所以出发化合物"
                   "在 ChEMBL 中存在时，用 ChEMBL 自己的写法（chembl）比较；否则用分析用结构"
                   "（pubchem_analysis），这时相似度可能被低估。")
        mint = st.slider("最低相似度（Tanimoto）", 0.6, 1.0, 0.7, 0.05, key="ana_min")
        cand = queries.analogue_candidates(con, mint)
        st.markdown(f"**{len(cand)}** 个 DrugAge 中没有记录的分子（相似度 ≥ {mint}）。"
                    "\"相似的出发化合物数\"越多，说明它同时像好几个延寿化合物。")
        st.dataframe(cand, hide_index=True, column_config={
            "chembl_id": "ChEMBL ID", "chembl_pref_name": "ChEMBL 名称",
            "max_phase": "最高研发阶段", "best_tanimoto": "最高相似度",
            "most_similar_to": "最像的出发化合物", "n_query_compounds": "相似的出发化合物数",
            "similar_to": "相似的出发化合物", "canonical_smiles": "结构 (SMILES)"})
        st.caption("最高研发阶段（ChEMBL max_phase）：4 = 已批准药物，1–3 = 临床试验阶段，"
                   "空 = 未进入临床或 ChEMBL 名称查询未完成。")
        qpick = st.selectbox("查看某个出发化合物的相似分子", aq["compound_name"].tolist(),
                             index=None, key="ana_pick")
        if qpick:
            st.dataframe(queries.compound_analogues(con, qpick, mint, None), hide_index=True,
                         column_config={"drugage_status": "DrugAge 状态",
                                        "drugage_match": "对应的 DrugAge 化合物"})
            st.caption("in_drugage = 同一结构在 DrugAge 中有记录；same_skeleton_as_drugage = "
                       "骨架相同但立体构型 / 电荷等不同；not_in_drugage = DrugAge 中没有记录。")
        for r in con.execute("""SELECT check_id, message FROM validation_results
                                WHERE check_id LIKE 'analogues.%'""").fetchall():
            st.caption(f"`{r[0]}`：{r[1]}")

with tab_genes:
    if not queries.hagr_available(con):
        st.info("尚未获取 GenAge / CellAge / AnAge。运行 `uv run longevity-lab fetch-hagr`，"
                "然后 `build`。")
    else:
        st.subheader("化合物的靶点是否是已知的衰老相关基因")
        st.markdown("""
- **GenAge（人类）**：HAGR 人工整理的、与人类衰老可能相关的基因。每个基因有收录理由
  （`why`），例如 `human` = 有直接证据把它与人类衰老联系起来，`putative` = 证据间接或不确定。
- **CellAge**：人工整理的、驱动**细胞衰老**的人类基因。细胞衰老（cellular senescence）指细胞
  永久停止分裂、但并不死亡的状态，这类细胞随年龄积累。`Induces` = 该基因促进细胞衰老，
  `Inhibits` = 该基因抑制细胞衰老。
- 靶点来自 ChEMBL **人工整理的作用机制**；按 HGNC 基因符号**精确**匹配，不做别名或模糊匹配。

**怎么读这张表**
- 【已验证事实】“化合物 X 的整理靶点是基因 G”和“G 被 GenAge / CellAge 收录”，两者分别来自原始数据。
- 【统计关联】两者放在一起只是**重叠**，不说明化合物通过 G 影响寿命。
- 【科学假设】“抑制一个促进细胞衰老的基因可能延缓衰老”只是假设，本页不做方向推断。
- 局限：ChEMBL 靶点是**人类**蛋白，而 DrugAge 大多数实验在线虫、果蝇里做；
  模式生物中的对应基因见本页下方“经同源基因连到模式生物的衰老基因”（计算预测）。
""")
        gs = queries.ageing_gene_summary(con)
        st.dataframe(gs, hide_index=True, column_config={
            "gene_symbol": "基因", "genage_why": "GenAge 收录理由", "n_compounds": "化合物数",
            "cellage_senescence_effects": "CellAge：对细胞衰老的作用",
            "compounds": "化合物（PubChem 名称）", "action_types": "化合物对靶点的作用"})
        with st.expander("GenAge 收录理由代码的原文定义"):
            st.dataframe(pd.DataFrame(ageing_genes.WHY_CODES.items(),
                                      columns=["代码", "定义（原文）"]), hide_index=True)
            st.caption(f"来源：{ageing_genes.HELP_URL}（2026-12-10 查阅）。"
                       "一个基因可以有多个代码，用逗号分隔。")
        g = st.selectbox("查看基因", gs["gene_symbol"].tolist(), key="gene_pick")
        if g:
            st.markdown("**ChEMBL 作用机制**")
            st.dataframe(queries.compound_ageing_genes(con).query("gene_symbol == @g")[
                ["pubchem_title", "mechanism_of_action", "action_type", "target_chembl_id",
                 "target_name", "accession"]], hide_index=True)
            for label, df in (("GenAge human 原始行", queries.genage_human(con, g)),
                              ("CellAge 原始行", queries.cellage(con, g))):
                if not df.empty:
                    st.markdown(f"**{label}**")
                    st.dataframe(df, hide_index=True)
            st.caption("source_row = 原始文件中的行号（表头为第 1 行）；CellAge 的 Reference "
                       "列是 PubMed ID。")

        st.subheader("经同源基因连到模式生物的衰老基因")
        st.markdown("""
**同源基因**：不同物种中由同一个祖先基因演化来的基因，例如人的 MTOR 与线虫的 let-363、
人的 PI3K 催化亚基与线虫的 age-1。DrugAge 大多数实验在线虫、果蝇里做，所以把化合物的
**人类**靶点映射到这些物种，再看对应基因是否被 GenAge 模式生物数据收录（改变它会改变寿命）。

- 【计算预测】同源关系来自 Alliance of Genome Resources，由多个算法预测（表中"算法一致数 /
  算法总数"越高越可靠；本文件用 Alliance 的 Stringent 过滤）。
- 【统计关联】在此基础上的"化合物—模式生物衰老基因"连接，离"化合物通过这个基因起作用"
  还隔着两步，只是值得查阅原文的线索。
- 基因符号在物种内精确匹配；GenAge 中旧的基因名可能匹配不到。
""")
        with st.expander("GenAge 模式生物 longevity influence 的原文定义"):
            st.dataframe(pd.DataFrame(ageing_genes.LONGEVITY_INFLUENCE.items(),
                                      columns=["值", "定义（原文）"]), hide_index=True)
            st.caption(f"来源：{ageing_genes.HELP_URL}（2026-12-10 查阅）。"
                       "Anti-Longevity 指降低该基因表达会延长寿命。")
        mo = queries.compound_model_ageing_genes(con)
        if mo.empty:
            st.info("尚未获取同源基因数据。运行 `uv run longevity-lab fetch-alliance`，"
                    "然后 `build`。")
        else:
            only = st.checkbox("只看在该物种中做过实验的化合物", value=True, key="orth_tested")
            v = mo[mo["n_drugage_records_in_species"] > 0] if only else mo
            st.dataframe(v.drop(columns=["compound_key"]).drop_duplicates(), hide_index=True,
                         column_config={
                "pubchem_title": "化合物", "action_type": "对人类靶点的作用",
                "human_gene": "人类靶点基因", "ortholog_species": "物种",
                "ortholog_symbol": "同源基因", "ortholog_gene_id": "基因编号",
                "algorithms_match": "算法一致数", "out_of_algorithms": "算法总数",
                "is_best_score": "IsBestScore（原值）",
                "is_best_rev_score": "IsBestRevScore（原值）",
                "genage_id": "GenAge ID", "longevity_influence": "对寿命的影响（GenAge）",
                "lifespan_effect": "寿命效应（GenAge）",
                "avg_lifespan_change_max_obsv_raw": "寿命变化（GenAge 原文）",
                "n_drugage_records_in_species": "该物种中的 DrugAge 记录数"})
            st.caption(f"{mo['compound_key'].nunique()} 个化合物有这种连接。"
                       "例：化合物抑制人类靶点 + 该靶点的线虫同源基因是 Anti-Longevity，"
                       "只是一个可以检验的【科学假设】，不是结论。")

        st.subheader("DrugAge 实验物种的最长寿命（AnAge）")
        st.markdown("""
AnAge 收录各物种的**最长记录寿命**（maximum longevity，观察到的最长寿个体，不是平均寿命）。
用来理解尺度：线虫约几周、小鼠约 4 年，同样“延长 20%”在不同物种中意义不同，
也不能外推到人。按“属名 种名”精确匹配（不区分大小写），不做同义名匹配。
""")
        sp = queries.drugage_species_longevity(con)
        st.dataframe(sp, hide_index=True, column_config={
            "species_spellings": "DrugAge 物种（原文写法）", "n_records": "记录数",
            "n_compounds": "化合物数", "anage_species": "AnAge 物种", "hagrid": "HAGRID",
            "common_name": "俗名", "class": "纲",
            "max_longevity_yrs": st.column_config.NumberColumn("最长寿命（年）", format="%.2f"),
            "data_quality": "数据质量", "sample_size": "样本量", "specimen_origin": "来源"})
        st.caption("空白 = AnAge 中没有这个物种名（AnAge 以脊椎动物为主，很多无脊椎动物未收录）。"
                   "数据质量、样本量、来源是 AnAge 原值。")

with tab_itp:
    if not queries.itp_available(con):
        st.info("尚未获取 ITP 个体寿命数据。运行：")
        st.code("uv run longevity-lab fetch-itp\nuv run longevity-lab build", language="bash")
    else:
        st.markdown("""
**本页不受上方 DrugAge 筛选条件影响。** 数据是 NIA Interventions Testing Program（ITP）存放在
Mouse Phenome Database 的**每只小鼠的记录**（死亡或退出研究时的年龄），不是论文里的汇总百分比。

| 这一页的内容 | 陈述类型 |
|---|---|
| 每只小鼠的年龄、状态、组别 | **已验证事实**（原始存放数据，可按文件名 + 行号核对） |
| 化合物名称、剂量文字、开始年龄 | MPD 项目页上的**官方对照表**（原文照录） |
| 生存曲线、中位数、log-rank p 值 | 本平台对原始数据的**统计分析** |
| 与论文数字的差异原因 | 除非注明来源，均为**假设** |
""")
        coh = queries.itp_cohorts(con)
        c1, c2, c3, c4 = st.columns([2, 4, 2, 3])
        cohort = c1.selectbox("批次 (cohort)", coh["cohort"].tolist(),
                              index=coh["cohort"].tolist().index("C2006")
                              if "C2006" in coh["cohort"].tolist() else 0)
        groups = queries.itp_groups(con, cohort)
        treated_opts = groups.loc[groups["group_code"] != "Control", "group_code"].tolist()

        def _glabel(code: str) -> str:
            r = groups[groups["group_code"] == code].iloc[0]
            name = r["compound_name"]
            return f"{code} · {name if isinstance(name, str) else '（对照表中无此代号）'}"

        treated = c2.selectbox("处理组（与同批次 Control 比较）", treated_opts,
                               format_func=_glabel)
        sex = c3.radio("性别", ["f", "m"], format_func=SEX_LABEL.get, horizontal=True)
        site_opt = c4.radio("实验点", ["all", "TJL", "UM", "UT"], horizontal=True,
                            format_func=lambda s: "三个合并（按实验点分层检验）"
                            if s == "all" else s)
        site_f = None if site_opt == "all" else site_opt

        g = groups[groups["group_code"] == treated].iloc[0]
        if g["treatment_match"] is None or pd.isna(g["treatment_match"]):
            st.warning(f"代号 `{treated}` 不在 MPD 对照表中（大小写或写法不同），"
                       "平台不猜测它对应的化合物，请到 MPD 项目页核对。")
        else:
            st.markdown(
                f"**{g['compound_name']}**（MPD 对照表）· 食物中剂量：{g['dose_text']} · "
                f"开始给药年龄：{g['age_at_initiation_text']} · 本文件中该组剂量值："
                f"`{g['dose_in_file']}`"
                + (" · 注：代号带剂量后缀，按 `代号_后缀` 对应到对照表" if
                   g["treatment_match"] == "dose_suffix" else "")
                + (f" · 注：文件代号与对照表写法不同，按人工复核别名 {g['alias_id']} 对应"
                   + "（" + ("已人工确认" if g["alias_reviewer"] == "user_confirmed"
                            else "AI 起草并复查、未经人工确认")
                   + (f"；{g['alias_note']}" if isinstance(g['alias_note'], str) else "") + "）"
                   if g["treatment_match"] == "alias" else ""))
            if isinstance(g["ref_numbers"], str):
                refs = queries.itp_references(con, [int(x) for x in g["ref_numbers"].split(",")])
                for r in refs.itertuples():
                    link = (f" [PubMed {r.pubmed_id}](https://pubmed.ncbi.nlm.nih.gov/"
                            f"{r.pubmed_id}/)" if pd.notna(r.pubmed_id) else "")
                    st.caption(f"[{r.ref_number}] {r.citation}{link}")

        mice = queries.itp_mice(con, cohort, ["Control", treated], sex, site_f)
        km_parts = []
        for code in ["Control", treated]:
            sub = mice[mice["group_code"] == code]
            if len(sub):
                km_parts.append(survival.kaplan_meier(sub["age_days"], sub["event"])
                                .assign(label=code))
        if len(km_parts) < 2:
            st.info("所选条件下其中一组没有小鼠。")
        else:
            km = pd.concat(km_parts, ignore_index=True)
            show_ci = st.checkbox("显示 95% 置信区间（Greenwood，log-log 变换）", value=True)
            st.altair_chart(charts.survival_curves(km, MODE, ["Control", treated], show_ci),
                            width="stretch")
            st.caption(f"Kaplan-Meier 曲线：{cohort} · {SEX_LABEL[sex]} · "
                       f"{'三个实验点合并' if site_f is None else site_f}。"
                       "退出研究的小鼠在退出年龄处删失（不算死亡）。"
                       "处理开始前死亡的小鼠也计入处理组。")
            summ = survival.group_summary(mice, "group_code", reference="Control")
            st.dataframe(summ, hide_index=True, column_config={
                "group_code": "组", "n": "小鼠数", "n_died": "死亡", "n_censored": "退出（删失）",
                "km_median_days": st.column_config.NumberColumn("KM 中位生存（天）", format="%.0f"),
                "median_age_at_death": st.column_config.NumberColumn(
                    "中位死亡年龄（天，ITP 论文口径）", format="%.1f"),
                "p90_age_at_death": st.column_config.NumberColumn("P90 死亡年龄（天）",
                                                                  format="%.1f"),
                "median_age_at_death_pct_vs_ref": st.column_config.NumberColumn(
                    "中位数 vs Control %", format="%+.1f"),
                "p90_age_at_death_pct_vs_ref": st.column_config.NumberColumn(
                    "P90 vs Control %", format="%+.1f")})
            lr = survival.logrank(mice["age_days"], mice["event"], mice["group_code"],
                                  strata=mice["site"] if site_f is None else None)
            st.markdown(
                f"**Log-rank 检验**{'（按实验点分层）' if lr['stratified'] else ''}："
                f"χ² = {lr['chi2']:.2f}，自由度 {lr['df']}，p = {lr['p_value']:.2g}")
            st.caption("p 值衡量的是：在这个实验里，两组生存分布不同的统计证据有多强。"
                       "它不说明机制，不等于效应大小，也不能外推到其他品系、物种或人。"
                       "本页可以任意切换组别和性别，多次比较会放大假阳性，"
                       "应以论文预先设定的比较为准。")
            with st.expander("查看原始记录（可按文件名 + 行号在 xlsx 中核对）"):
                st.dataframe(mice, hide_index=True)
            with st.expander("曲线数据表"):
                st.dataframe(km, hide_index=True)

        st.subheader("复现检查：Miller et al. 2011 表 2")
        ref = reproduce.MILLER_2011
        if ref.cohort not in coh["cohort"].tolist():
            st.info(f"当前数据中没有批次 {ref.cohort}，无法做这项复现检查。")
        else:
            rep = queries.itp_reproduction(con, ref.key)
            st.markdown(
                f"论文：[{ref.title}]({ref.source_url})（PMID {ref.pubmed_id}）。"
                "发表值从论文表 2 原文照录；复现值用同样的口径（排除退出研究的小鼠）"
                "从上面的原始数据重新计算。**一致**表示复现值落在发表值的四舍五入区间（±0.5）内。")
            n_ok = int(rep["matches"].sum())
            med = rep[rep["statistic"].str.contains("median")]
            m1, m2 = st.columns(2)
            m1.metric("中位寿命相关数字", f"{int(med['matches'].sum())}/{len(med)} 一致")
            m2.metric("全部数字（含 P90）", f"{n_ok}/{len(rep)} 一致")
            rep_show = rep.assign(statistic=rep["statistic"].map(STAT_LABEL),
                                  sex=rep["sex"].map(SEX_LABEL),
                                  site=rep["site"].replace({"mean": "三点平均"}))
            st.dataframe(rep_show.drop(columns=["reference", "unit"]), hide_index=True,
                         column_config={"sex": "性别", "site": "实验点", "statistic": "指标",
                                        "published": "论文发表值",
                                        "recomputed": st.column_config.NumberColumn("复现值",
                                                                                    format="%.1f"),
                                        "difference": st.column_config.NumberColumn("差值",
                                                                                    format="%+.1f"),
                                        "matches": "一致"})
            c06 = coh[coh["cohort"] == ref.cohort].iloc[0]

            def _v(sex_: str, site_: str, stat: str, col: str = "recomputed") -> float:
                r = rep[(rep["sex"] == sex_) & (rep["site"] == site_) & (rep["statistic"] == stat)]
                return float(r[col].iloc[0])

            bad_medians = med[~med["matches"] & med["statistic"].str.endswith("_median")]
            bad_txt = "；".join(
                f"{SEX_LABEL[r.sex]} {r.site} {STAT_LABEL[r.statistic]}：复现 {r.recomputed:.1f}，"
                f"论文 {r.published:.0f}" for r in bad_medians.itertuples()) or "无"
            st.markdown(f"""
    **怎么理解这些差异**
    - **已验证事实（论文原文）**：C2006 入组 2,173 只，125 只退出研究；分析截止 2010-05-12 时还有
      4 只活着（3 只在雷帕霉素组，都在 TJL）。
    - **已验证事实（当前快照）**：MPD 文件中 {ref.cohort} 有 {int(c06['n_mice'])} 只，
      {int(c06['n_removed'])} 只退出，没有仍存活的记录。所以**现在的数据不是论文分析时的那一版**。
    - **假设（未验证）**：雷帕霉素组的 P90 普遍高于论文值，可能是因为那几只当时还活着的长寿小鼠
      后来死亡并被补录，P90 对最长寿的少数个体很敏感。
    - **未解释的中位数差异**：{bad_txt}。需要查 MPD 数据更正记录或联系 ITP。
    - 三个实验点平均的中位寿命变化：雌性复现 {_v('f', 'mean', 'median_pct_change'):+.1f}%
      （论文 {_v('f', 'mean', 'median_pct_change', 'published'):+.0f}%），雄性复现
      {_v('m', 'mean', 'median_pct_change'):+.1f}%（论文
      {_v('m', 'mean', 'median_pct_change', 'published'):+.0f}%）。
    """)

        # ---------------------------------------------------- DrugAge <-> ITP cross-check
        st.subheader("交叉核对：DrugAge 中的 ITP 记录 vs 原始数据")
        cc = queries.drugage_itp_crosscheck(con)
        if cc.empty:
            st.info("没有交叉核对结果（需要同时有 DrugAge 和 ITP 数据，然后重新 build）。")
        else:
            s = crosscheck.summary(cc)
            st.markdown(f"""
DrugAge 中有 {s['records']} 条 ITP 记录。每一条都按 **PubMed ID → MPD 参考文献 → 该论文的批次
→ 同剂量、同开始年龄的组** 找到原始数据中对应的小鼠，然后重新计算寿命变化，再与 DrugAge 的数字比较。
匹配完全按剂量和开始年龄进行；只有两组剂量、年龄都相同时，才用规范化后完全一致的名称区分。
**不做模糊猜测，匹配不唯一的记录留给人工复核。**

DrugAge 的"平均寿命变化"在不同论文中可能是中位数，也可能是平均数；ITP 论文还会按"合并实验点"或
"各实验点平均"、"全部小鼠"或"活到开始给药年龄的小鼠"来汇总。所以每条记录都在这 8 种口径下重算，
并给出最接近的那个。**严格**一列只看默认口径（合并实验点的中位数，全部小鼠）。
""")
            m1, m2, m3, m4, m5 = st.columns(5)
            m1.metric("唯一匹配到原始数据", f"{s['matched']}/{s['records']}")
            m2.metric("一致（严格：默认口径）", f"{s['avg_consistent_primary']}/{s['matched']}")
            m3.metric("一致（宽松：任一口径）", f"{s['avg_consistent_any']}/{s['matched']}")
            m4.metric("不显著被记为 0%", s["avg_recorded_as_zero"])
            m5.metric("所有口径都不一致", s["avg_differs"])
            st.caption(f"一致 = 相差不超过 ±{crosscheck.TOLERANCE_PP:g} 个百分点。"
                       f"显著性：DrugAge 的 S/NS 与按实验点分层的 log-rank（p < 0.05）一致 "
                       f"{s['sig_agrees']} 条、不一致 {s['sig_disagrees']} 条"
                       "（论文可能用了别的检验）。")
            CHECK_LABEL = {"consistent": "一致", "recorded_as_zero": "DrugAge 记为 0（不显著）",
                           "differs": "不一致", "not_matched": "未匹配",
                           "not_recomputed": "无法重算",
                           "no_drugage_value": "DrugAge 无数值"}
            pick = st.multiselect(
                "只看", ["differs", "recorded_as_zero", "not_matched", "consistent"],
                default=["differs", "recorded_as_zero", "not_matched"],
                format_func=CHECK_LABEL.get)
            view = cc[cc["avg_check"].isin(pick)] if pick else cc
            st.dataframe(view, hide_index=True, column_config={
                "record_id": "DrugAge 记录号", "compound_name": "化合物（DrugAge）",
                "gender": "性别", "dosage": "剂量（DrugAge）", "age_at_initiation": "开始年龄",
                "pubmed_id": st.column_config.NumberColumn("PubMed", format="%d"),
                "match_status": "匹配状态", "match_note": "匹配说明", "cohort": "批次",
                "group_code": "ITP 组", "mpd_compound_name": "化合物（MPD）",
                "name_check": "名称是否一致",
                "drugage_avg_pct": st.column_config.NumberColumn("DrugAge 平均寿命 %",
                                                                 format="%.1f"),
                "avg_best_value": st.column_config.NumberColumn("最接近的重算值 %",
                                                                format="%.1f"),
                "avg_best_definition": "最接近的口径",
                "avg_check": "核对结果", "avg_consistent_primary": "严格口径一致",
                "avg_spread": st.column_config.NumberColumn("各口径极差 %", format="%.1f"),
                "logrank_p_stratified": st.column_config.NumberColumn("分层 log-rank p",
                                                                      format="%.3g"),
                "significance_check": "显著性是否一致",
                "drugage_max_pct": st.column_config.NumberColumn("DrugAge 最大寿命 %",
                                                                 format="%.1f"),
                "max_check": "最大寿命核对", "review_ids": "人工复核编号"})
            st.markdown("""
**怎么读这张表**
- **一致**：DrugAge 的数字能从原始数据算出来（已验证事实 + 统计重算）。
- **DrugAge 记为 0（不显著）**：论文判定不显著时，DrugAge 常把变化写成 0%，
  原始数据中的真实变化并不是 0。直接拿这些 0 做统计（如"平均效应"），会把结果压向 0。
- **不一致**：所有口径都对不上。可能是录入错误、数据在发表后被修订，或者论文用了我们没复现的方法。
  表格只说明**哪个数字不同**，不判断原因。
- **未匹配**：剂量、开始年龄或给药方案在 DrugAge 与 MPD 之间不一致或不唯一
  （例如亚甲蓝 27 vs 28 ppm），需要人工对照原文。
- **人工复核匹配**（matched_by_review）：自动匹配失败，按下方人工复核记录对照原文后确定的组。
""")

            # ------------------------------------------------ manual review layer
            st.subheader("人工复核：对照论文原文的结论")
            rv = queries.curation_reviews(con)
            if rv.empty:
                st.info("没有人工复核记录（curation/drugage_itp_review.toml）。")
            else:
                ev = queries.curation_evidence(con)
                n_ok = int((ev["quote_check"] == "verified").sum())
                n_bad = int((ev["quote_check"] == "not_found").sum())
                n_draft = int((rv["reviewer"] != "user_confirmed").sum())
                st.markdown(f"""
交叉核对中自动方法无法确定的记录（剂量 / 开始年龄 / 方案对不上、数值或显著性不一致、名称不同），
逐条对照**论文原文**得出结论。每条结论都附上原文引文；构建数据库时，程序会自动检查每条引文能否在
保存下来的原文（PMC 全文、PubMed 摘要或 MPD 项目页）中**逐字找到**——这一次
**{n_ok} 条找到，{n_bad} 条找不到**。
复核结论属于【人工整理】层：不修改 DrugAge 和 ITP 原始数据。
**{n_draft}/{len(rv)} 条由 AI 起草，尚未经人确认**（`ai_rechecked` = 已经过第二遍独立 AI
复查并按复查意见修改）。人抽查原文后才能把 `reviewer` 改为 `user_confirmed`。
""")
                CONCL = {"drugage_matches_source": "DrugAge 与论文一致",
                         "source_internally_inconsistent": "论文自身前后不一致",
                         "drugage_differs_from_source": "DrugAge 与论文不一致",
                         "naming_variant": "同一物质的不同写法",
                         "resolved_by_elimination": "按排除法确定",
                         "undetermined": "公开资料无法确定"}
                counts = rv["conclusion"].map(CONCL).value_counts()
                st.dataframe(counts.rename("条数"), width="content")
                pick_c = st.multiselect("结论类型", list(CONCL), default=list(CONCL),
                                        format_func=CONCL.get, key="cur_concl")
                view = rv[rv["conclusion"].isin(pick_c)]
                st.dataframe(view.assign(conclusion=view["conclusion"].map(CONCL)),
                             hide_index=True, column_config={
                    "review_id": "编号", "topic": "类别", "drugage_record_ids": "DrugAge 记录号",
                    "question": "问题", "conclusion": "结论", "explanation": "说明",
                    "resolve_cohort": "对应批次", "resolve_group_code": "对应 ITP 组",
                    "structure_flag": "结构标记", "reviewer": "复核人",
                    "reviewed_on": "日期", "n_evidence": "证据条数",
                    "n_quotes_verified": "引文已核对", "n_quotes_not_found": "引文找不到"})
                rid = st.selectbox("查看原文证据", view["review_id"].tolist(), key="cur_rid")
                if rid:
                    r = rv[rv["review_id"] == rid].iloc[0]
                    st.markdown(f"**{rid}** · {CONCL.get(r['conclusion'])} — {r['explanation']}")
                    CHECK = {"verified": "✅ 已在原文中逐字找到",
                             "not_found": "❌ 原文中找不到",
                             "source_not_fetched": "⚠️ 原文未下载，无法核对",
                             "not_applicable": "ℹ️ 外部查询记录（无法离线核对）"}
                    for e in ev[ev["item_id"] == rid].itertuples():
                        src = e.source
                        link = (f"https://pmc.ncbi.nlm.nih.gov/articles/{src}/"
                                if src.startswith("PMC") else
                                f"https://pubmed.ncbi.nlm.nih.gov/{src[4:]}/"
                                if src.startswith("PMID") else
                                itp.PROJECT_URL if src == "MPD_ITP1" else e.url)
                        loc = f"，{e.location}" if isinstance(e.location, str) else ""
                        text = e.quote if isinstance(e.quote, str) else e.observed
                        st.markdown(f"> {text}\n\n— [{src}]({link}){loc} · "
                                    f"{CHECK.get(e.quote_check, e.quote_check)}")
                with st.expander("ITP 文件组别代号别名（文件代号与 MPD 对照表写法不同）"):
                    st.dataframe(queries.curation_aliases(con), hide_index=True)

# ---------------------------------------------------------------- stats -----------------------
with tab_stats:
    st.caption("所有图表均基于当前筛选条件；为描述性统计，不代表因果效应或对人类的效果。")
    left, right = st.columns(2)
    with left:
        st.subheader("平均寿命变化分布")
        st.altair_chart(charts.effect_histogram(records, MODE), width="stretch")
        n_missing = int(records["avg_lifespan_change_pct"].isna().sum())
        st.caption(f"{n_missing} 条记录没有平均寿命变化数值，未计入此图。")
        with st.expander("数据表"):
            st.dataframe(charts.histogram_table(records)[["bin_label", "significance_label", "n"]],
                         hide_index=True)
            st.dataframe(
                records.groupby("avg_lifespan_significance", dropna=False)[
                    "avg_lifespan_change_pct"].describe().round(2))
    with right:
        st.subheader("各物种记录数")
        sp_f = (records.groupby("species")
                .agg(n_records=("record_id", "size"), n_compounds=("compound_name", "nunique"),
                     n_publications=("pubmed_id", "nunique"))
                .reset_index().sort_values("n_records", ascending=False))
        st.altair_chart(charts.species_bar(sp_f, MODE), width="stretch")
        with st.expander("数据表"):
            st.dataframe(sp_f, hide_index=True)
    st.subheader("研究最多的化合物（按独立文献数，前 20）")
    top = queries.top_compounds(con, species=species, n=20)
    st.altair_chart(charts.top_compounds_bar(top, MODE), width="stretch")
    st.caption("“研究多”反映的是学术关注度，而不是有效性。")
    with st.expander("数据表"):
        st.dataframe(top, hide_index=True)

# ---------------------------------------------------------------- refs ------------------------
with tab_refs:
    pubs = queries.publications(con, **flt)
    st.subheader(f"文献来源（{len(pubs)} 篇）")
    st.caption("书目信息来自 PubMed E-utilities（快照 "
               f"{snaps.get('pubmed', {}).get('snapshot_id', '未获取')}）。"
               "论文结论请以原文为准；本表只列出 DrugAge 引用的 PubMed ID 对应的元数据。")
    st.dataframe(pubs, hide_index=True, column_config={
        "pubmed_id": st.column_config.NumberColumn("PubMed ID", format="%d"),
        "pubmed_url": LINK("链接", display_text="PubMed"), "title": "标题",
        "first_author": "第一作者", "journal": "期刊",
        "pub_year": st.column_config.NumberColumn("年份", format="%d"), "doi": "DOI",
        "n_records": "条目数", "compounds": "化合物", "species": "物种",
    })

# ---------------------------------------------------------------- quality ---------------------
with tab_quality:
    st.subheader("自动验证结果")
    v = queries.validation_results(con)
    order = {"error": 0, "warning": 1, "info": 2}
    v = v.assign(_o=v["severity"].map(order)).sort_values(["passed", "_o"]).drop(columns="_o")
    n_err = int(((v.severity == "error") & ~v.passed).sum())
    n_warn = int(((v.severity == "warning") & ~v.passed).sum())
    a, b, c = st.columns(3)
    a.metric("错误", n_err)
    b.metric("警告", n_warn)
    c.metric("检查项", len(v))
    st.dataframe(v, hide_index=True, column_config={
        "check_id": "检查", "severity": "级别", "passed": "通过", "message": "说明",
        "affected_rows": "涉及行数", "example_record_ids": "示例记录号"})
    diff = queries.release_diff(con)
    if not diff.empty:
        st.subheader("与官方 CSV 包（Build 5）的逐条差异")
        st.caption("按“化合物 + 物种 + 论文”分组比较 15 个公开字段。修订组同时列出旧行（csv）"
                   "和新行（json），不猜测旧行与新行的一一对应关系。")
        summ = diff.groupby("change_type").agg(
            groups=("group_key", "nunique"),
            csv_rows=("side", lambda s: int((s == "csv").sum())),
            json_rows=("side", lambda s: int((s == "json").sum()))).reset_index()
        summ["change_type"] = summ["change_type"].map(
            {"added": "新增", "revised": "修订", "removed": "删除"})
        st.dataframe(summ, hide_index=True, column_config={
            "change_type": "类型", "groups": "组数", "csv_rows": "CSV 包（旧）行数",
            "json_rows": "JSON（新）行数"})
        kind = st.radio("显示", ["added", "revised", "removed"], horizontal=True,
                        format_func={"added": "新增", "revised": "修订",
                                     "removed": "删除"}.get)
        st.dataframe(diff[diff.change_type == kind].drop(columns=["change_type", "group_key"]),
                     hide_index=True)
    st.subheader("研究局限性（请在解读任何结果前阅读）")
    miss = con.execute("""
        SELECT avg((age_at_initiation IS NULL)::INT), avg((treatment_duration IS NULL)::INT),
               avg((gender IS NULL OR gender = 'Unknown')::INT),
               avg((max_lifespan_change_pct IS NULL)::INT)
        FROM drugage""").fetchone()
    m_age, m_dur, m_sex, m_max = (f"{x:.0%}" for x in miss)
    st.markdown(f"""
1. **模式生物 ≠ 人类。** 绝大多数记录来自线虫 (*C. elegans*)、果蝇 (*Drosophila*) 和小鼠。
   线虫寿命约 2–3 周，小鼠约 2–3 年，它们的衰老机制与人类只有部分保守。
2. **发表偏倚。** 延长寿命的阳性结果更容易发表并被收录，阴性结果可能被低估。
3. **显著性来自原论文作者。** `S/NS` 是原研究报告的统计显著性，本平台没有重新分析原始数据；
   `NA` 表示未提供显著性信息，**不能**解读为“不显著”。
4. **记录不独立。** 同一论文常在不同剂量、性别、品系下产生多条记录，不能把条目数当成独立重复实验数。
5. **剂量不可比。** 剂量单位五花八门（mM、%、ppm、mg/kg……），本平台保留原文，不做单位换算。
6. **对照组寿命不同。** 百分比变化依赖对照组寿命；若对照组本身寿命偏短（饲养条件欠佳），
   “延长”的幅度可能被高估。
7. **信息缺失。** {m_age} 的记录缺少起始年龄，{m_dur} 缺少处理时长，
   {m_sex} 的记录性别为 Unknown，{m_max} 没有最大寿命数据。
8. **ITP 结果更可靠。** NIA ITP 在三个独立实验室用遗传异质性小鼠 (UM-HET3) 进行预先设计的实验，
   重复性一般高于单实验室研究。
9. **寿命 ≠ 健康寿命。** DrugAge 记录的是寿命，不包含健康状况、副作用或毒性。
""")

# ---------------------------------------------------------------- source ----------------------
with tab_source:
    st.subheader("引用")
    st.markdown(f"> {da['citations']['drugage']}")
    st.markdown(f"> {da['citations']['hagr']}")
    st.markdown(f"许可：[{da['license']}]({da['license_url']}) · "
                f"使用条款：{da['terms_url']} · 主页：{da['homepage_url']}")
    st.markdown("**作用机制数据源**")
    st.dataframe(pd.DataFrame([
        {"来源": "PubChem", "用途": "名称 → 化学结构", "许可": pubchem.LICENSE,
         "许可链接": pubchem.LICENSE_URL, "引用": pubchem.CITATION,
         "快照": snaps.get("pubchem", {}).get("snapshot_id")},
        {"来源": "ChEMBL", "用途": "作用机制 / 靶点", "许可": chembl.LICENSE,
         "许可链接": chembl.LICENSE_URL, "引用": chembl.CITATION,
         "快照": snaps.get("chembl", {}).get("snapshot_id")},
        {"来源": "Reactome", "用途": "人类通路", "许可": reactome.LICENSE,
         "许可链接": reactome.LICENSE_URL, "引用": reactome.CITATION,
         "快照": snaps.get("reactome", {}).get("snapshot_id")},
        {"来源": "ITP / Mouse Phenome Database", "用途": "小鼠个体寿命（生存分析）",
         "许可": itp_source.LICENSE, "许可链接": itp_source.LICENSE_URL,
         "引用": " ".join(itp_source.CITATIONS.values()),
         "快照": snaps.get("itp", {}).get("snapshot_id")},
        {"来源": "HAGR GenAge / AnAge", "用途": "衰老相关基因、物种最长寿命",
         "许可": hagr.LICENSE, "许可链接": hagr.LICENSE_URL, "引用": hagr.HAGR_CITATION,
         "快照": snaps.get("hagr", {}).get("snapshot_id")},
        {"来源": "Alliance of Genome Resources", "用途": "同源基因（人类 ↔ 模式生物，计算预测）",
         "许可": alliance.LICENSE, "许可链接": alliance.LICENSE_URL, "引用": alliance.CITATION,
         "快照": snaps.get("alliance", {}).get("snapshot_id")},
        {"来源": "HAGR CellAge", "用途": "细胞衰老相关基因", "许可": hagr.LICENSE,
         "许可链接": hagr.LICENSE_URL, "引用": hagr.CELLAGE_CITATION,
         "快照": snaps.get("hagr", {}).get("snapshot_id")},
        {"来源": "ChEMBL 活性数据", "用途": "体外实验测得的活性（pChEMBL）", "许可": chembl.LICENSE,
         "许可链接": chembl.LICENSE_URL, "引用": chembl.CITATION,
         "快照": snaps.get("chembl_activity", {}).get("snapshot_id")},
        {"来源": "ChEMBL 发布版结构文件", "用途": "结构类似物搜索", "许可": chembl.LICENSE,
         "许可链接": chembl.LICENSE_URL, "引用": chembl_bulk.CITATION,
         "快照": snaps.get("chembl_bulk", {}).get("snapshot_id")},
    ]), hide_index=True, column_config={"许可链接": LINK("许可链接")})
    st.subheader("数据快照与来源清单 (manifest)")
    for s in snaps.values():
        with st.expander(f"{s['source']} · {s['snapshot_id']}"):
            st.json(s["manifest"])
    st.subheader("数据库构建信息")
    st.json(queries.build_info(con))
