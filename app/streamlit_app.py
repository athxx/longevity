"""Longevity Lab - DrugAge research workbench.

Run: ``uv run streamlit run app/streamlit_app.py``
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import streamlit as st

from longevity_lab import charts, config, queries
from longevity_lab.charts import SIG_LABEL, SIG_ORDER
from longevity_lab.clean import normalize_name
from longevity_lab.sources import chembl, pubchem, reactome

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

tab_search, tab_mech, tab_stats, tab_refs, tab_quality, tab_source = st.tabs(
    ["化合物与研究结果", "作用机制（靶点 · 通路）", "统计图表", "文献来源", "数据质量与局限性",
     "数据来源与引用"])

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
    ]), hide_index=True, column_config={"许可链接": LINK("许可链接")})
    st.subheader("数据快照与来源清单 (manifest)")
    for s in snaps.values():
        with st.expander(f"{s['source']} · {s['snapshot_id']}"):
            st.json(s["manifest"])
    st.subheader("数据库构建信息")
    st.json(queries.build_info(con))
