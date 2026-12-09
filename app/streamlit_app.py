"""Longevity Lab - DrugAge research workbench.

Run: ``uv run streamlit run app/streamlit_app.py``
"""

from __future__ import annotations

from pathlib import Path

import streamlit as st

from longevity_lab import charts, config, queries
from longevity_lab.charts import SIG_LABEL, SIG_ORDER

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
    "record_id": st.column_config.NumberColumn("记录号", help="原始 CSV 中的行号（1 起）"),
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
    "journal": "期刊",
}

tab_search, tab_stats, tab_refs, tab_quality, tab_source = st.tabs(
    ["化合物与研究结果", "统计图表", "文献来源", "数据质量与局限性", "数据来源与引用"])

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

    # Ordered by number of records in the current filter (most-studied first).
    names = records["compound_name"].value_counts().index.tolist()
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
    st.subheader("数据快照与来源清单 (manifest)")
    for s in snaps.values():
        with st.expander(f"{s['source']} · {s['snapshot_id']}"):
            st.json(s["manifest"])
    st.subheader("数据库构建信息")
    st.json(queries.build_info(con))
