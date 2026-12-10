"""Altair chart builders for the workbench.

Palette: the validated 3-slot categorical set from the dataviz reference palette
(blue / orange / aqua), checked all-pairs for colour-vision deficiency in light and dark mode.
Light-mode orange/aqua are < 3:1 against white, so every chart ships with a table view and the
dot plot adds shape as a secondary encoding.
"""

from __future__ import annotations

import altair as alt
import pandas as pd

SIG_ORDER = ["significant", "not_significant", "not_reported"]
SIG_LABEL = {"significant": "显著 (S)", "not_significant": "不显著 (NS)",
             "not_reported": "未报告 (NA)"}
PALETTE = {
    "light": {"surface": "#ffffff", "series": ["#257de0", "#f47230", "#00b894"],
              "rule": "#666666", "text": "#1f1f1f"},
    "dark": {"surface": "#191919", "series": ["#338ced", "#e76624", "#00a888"],
             "rule": "#9c9c9c", "text": "#e6e6e6"},
}


_CAT_AXIS = alt.Axis(labelLimit=240, labelOverlap=False)


def _p(mode: str) -> dict:
    return PALETTE["dark" if mode == "dark" else "light"]


def _sig_color(mode: str) -> alt.Color:
    return alt.Color(
        "significance_label:N", title="平均寿命变化显著性",
        scale=alt.Scale(domain=[SIG_LABEL[s] for s in SIG_ORDER], range=_p(mode)["series"]),
        legend=alt.Legend(orient="top", symbolSize=110),
    )


def with_sig_label(df: pd.DataFrame, col: str = "avg_lifespan_significance") -> pd.DataFrame:
    out = df.copy()
    out["significance_label"] = out[col].map(SIG_LABEL)
    return out


def species_bar(df: pd.DataFrame, mode: str = "light", top: int = 15) -> alt.Chart:
    """Records per species (magnitude, single series -> one colour, no legend)."""
    d = df.head(top)
    return (
        alt.Chart(d)
        .mark_bar(color=_p(mode)["series"][0], cornerRadiusEnd=4, size=14)
        .encode(
            x=alt.X("n_records:Q", title="条目数"),
            y=alt.Y("species:N", sort="-x", title=None, axis=_CAT_AXIS),
            tooltip=[alt.Tooltip("species:N", title="物种"),
                     alt.Tooltip("n_records:Q", title="条目数"),
                     alt.Tooltip("n_compounds:Q", title="化合物数"),
                     alt.Tooltip("n_publications:Q", title="文献数")],
        )
        .properties(height=max(120, 24 * len(d)))
    )


def effect_histogram(
    records: pd.DataFrame, mode: str = "light", step: float = 5.0
) -> alt.Chart:
    """Distribution of reported average-lifespan change, stacked by reported significance.

    Bins are computed in pandas (left-closed, width ``step`` %), so the plotted counts are exactly
    the counts in the table view.
    """
    p = _p(mode)
    d = histogram_table(records, step)
    bars = (
        alt.Chart(d)
        .mark_bar(stroke=p["surface"], strokeWidth=1)
        .encode(
            x=alt.X("bin_start:Q", title=f"平均寿命变化 (%)，{step:g}% 分箱",
                    scale=alt.Scale(nice=False)),
            x2="bin_end:Q",
            y=alt.Y("y0:Q", title="条目数"),
            y2="y1:Q",
            color=_sig_color(mode),
            tooltip=[alt.Tooltip("bin_label:N", title="区间 (%)"),
                     alt.Tooltip("significance_label:N", title="显著性"),
                     alt.Tooltip("n:Q", title="条目数")],
        )
    )
    zero = alt.Chart(pd.DataFrame({"x": [0]})).mark_rule(
        color=p["rule"], strokeDash=[4, 3]).encode(x="x:Q")
    return (bars + zero).properties(height=280)


def histogram_table(records: pd.DataFrame, step: float = 5.0) -> pd.DataFrame:
    d = with_sig_label(records.dropna(subset=["avg_lifespan_change_pct"]))
    if d.empty:
        return pd.DataFrame(columns=["bin_start", "bin_end", "bin_label", "significance_label",
                                     "sig_order", "n"])
    v = d["avg_lifespan_change_pct"].astype(float)
    d = d.assign(bin_start=(v // step) * step)
    out = (d.groupby(["bin_start", "significance_label"], observed=True)
           .size().rename("n").reset_index())
    out["bin_end"] = out["bin_start"] + step
    pairs = zip(out.bin_start, out.bin_end, strict=True)
    out["bin_label"] = [f"[{a:g}, {b:g})" for a, b in pairs]
    order = {SIG_LABEL[s]: i for i, s in enumerate(SIG_ORDER)}
    out["sig_order"] = out["significance_label"].map(order)
    out = out.sort_values(["bin_start", "sig_order"]).reset_index(drop=True)
    out["y1"] = out.groupby("bin_start")["n"].cumsum()
    out["y0"] = out["y1"] - out["n"]
    return out


def top_compounds_bar(df: pd.DataFrame, mode: str = "light") -> alt.Chart:
    return (
        alt.Chart(df)
        .mark_bar(color=_p(mode)["series"][0], cornerRadiusEnd=4, size=14)
        .encode(
            x=alt.X("n_publications:Q", title="独立文献数 (PubMed ID)"),
            y=alt.Y("compound_name:N", sort="-x", title=None, axis=_CAT_AXIS),
            tooltip=[alt.Tooltip("compound_name:N", title="化合物"),
                     alt.Tooltip("n_publications:Q", title="文献数"),
                     alt.Tooltip("n_records:Q", title="条目数"),
                     alt.Tooltip("n_species:Q", title="物种数")],
        )
        .properties(height=max(120, 24 * len(df)))
    )


def compound_dotplot(records: pd.DataFrame, mode: str = "light") -> alt.Chart:
    """One dot per DrugAge record: reported avg lifespan change by species."""
    d = with_sig_label(records.dropna(subset=["avg_lifespan_change_pct"]))
    p = _p(mode)
    dots = (
        alt.Chart(d)
        .mark_point(filled=True, size=90, opacity=0.9, stroke=p["surface"], strokeWidth=2)
        .encode(
            x=alt.X("avg_lifespan_change_pct:Q", title="平均寿命变化 (%)",
                    scale=alt.Scale(zero=True, nice=True, padding=12),
                    axis=alt.Axis(tickCount=8)),
            y=alt.Y("species:N", title=None, axis=_CAT_AXIS),
            yOffset=alt.YOffset("jitter:Q"),
            color=_sig_color(mode),
            shape=alt.Shape("significance_label:N", title="平均寿命变化显著性",
                            scale=alt.Scale(domain=[SIG_LABEL[s] for s in SIG_ORDER],
                                            range=["circle", "square", "triangle-up"])),
            tooltip=[alt.Tooltip("record_id:Q", title="记录号"),
                     alt.Tooltip("compound_name:N", title="化合物"),
                     alt.Tooltip("species:N", title="物种"),
                     alt.Tooltip("strain:N", title="品系"),
                     alt.Tooltip("gender:N", title="性别"),
                     alt.Tooltip("dosage:N", title="剂量"),
                     alt.Tooltip("avg_lifespan_change_pct:Q", title="平均寿命变化 %"),
                     alt.Tooltip("significance_label:N", title="显著性"),
                     alt.Tooltip("pubmed_id:Q", title="PubMed ID", format="d")],
        )
        .transform_calculate(jitter="random()")
    )
    zero = alt.Chart(pd.DataFrame({"x": [0]})).mark_rule(
        color=p["rule"], strokeDash=[4, 3]).encode(x="x:Q")
    n_species = max(1, d["species"].nunique())
    return (zero + dots).properties(height=max(140, 60 * n_species))


def target_bar(df: pd.DataFrame, mode: str = "light") -> alt.Chart:
    """Compounds per target, split into 'has >= 1 significant lifespan increase' vs not."""
    p = _p(mode)
    d = df.assign(n_other=df["n_compounds"] - df["n_compounds_sig_increase"])
    long = d.melt(id_vars=["target_name", "n_compounds"],
                  value_vars=["n_compounds_sig_increase", "n_other"],
                  var_name="group", value_name="n")
    labels = {"n_compounds_sig_increase": "有显著延长记录", "n_other": "无显著延长记录"}
    long["group_label"] = long["group"].map(labels)
    long["group_order"] = long["group"].map({"n_compounds_sig_increase": 0, "n_other": 1})
    return (
        alt.Chart(long)
        .mark_bar(stroke=p["surface"], strokeWidth=2, size=14)
        .encode(
            x=alt.X("n:Q", title="DrugAge 化合物数", stack="zero",
                    axis=alt.Axis(format="d", tickMinStep=1)),
            y=alt.Y("target_name:N", title=None, axis=_CAT_AXIS,
                    sort=alt.EncodingSortField("n_compounds", order="descending")),
            color=alt.Color("group_label:N", title=None,
                            scale=alt.Scale(domain=list(labels.values()),
                                            range=p["series"][:2]),
                            legend=alt.Legend(orient="top", symbolSize=110)),
            order=alt.Order("group_order:Q"),
            tooltip=[alt.Tooltip("target_name:N", title="靶点"),
                     alt.Tooltip("group_label:N", title="分组"),
                     alt.Tooltip("n:Q", title="化合物数"),
                     alt.Tooltip("n_compounds:Q", title="合计")],
        )
        .properties(height=max(120, 26 * df["target_name"].nunique()))
    )


def survival_curves(km: pd.DataFrame, mode: str = "light", labels: list[str] | None = None,
                    show_ci: bool = True) -> alt.Chart:
    """Kaplan-Meier step curves. ``km`` = survival.kaplan_meier rows plus a ``label`` column
    (control first). Colour by fixed slot order (control = slot 1); each line is also named
    where it crosses S = 0.5, and the workbench shows the numbers as a table (light-mode
    orange is < 3:1 against white)."""
    p = _p(mode)
    labels = labels or list(dict.fromkeys(km["label"]))
    color = alt.Color("label:N", title=None, sort=labels,
                      scale=alt.Scale(domain=labels, range=p["series"][:len(labels)]),
                      legend=alt.Legend(orient="top", symbolSize=110, symbolType="stroke"))
    x = alt.X("time:Q", title="年龄（天）", scale=alt.Scale(nice=True, zero=True))
    base = alt.Chart(km)
    layers = []
    if show_ci:
        layers.append(base.mark_area(interpolate="step-after", opacity=0.14).encode(
            x=x, y=alt.Y("ci_lower:Q"), y2="ci_upper:Q",
            color=alt.Color("label:N", sort=labels, legend=None,
                            scale=alt.Scale(domain=labels,
                                            range=p["series"][:len(labels)]))))
    half = alt.Chart(pd.DataFrame({"y": [0.5]})).mark_rule(
        color=p["rule"], strokeWidth=1, opacity=0.6).encode(y="y:Q")
    hover = alt.selection_point(on="pointerover", nearest=True, fields=["time"], empty=False,
                                clear="pointerout")
    line = base.mark_line(interpolate="step-after", strokeWidth=2).encode(
        x=x, y=alt.Y("survival:Q", title="存活比例 S(t)",
                      scale=alt.Scale(domain=[0, 1]), axis=alt.Axis(format="%")),
        color=color)
    tips = [alt.Tooltip("label:N", title="组"), alt.Tooltip("time:Q", title="年龄（天）"),
            alt.Tooltip("survival:Q", title="存活比例", format=".1%"),
            alt.Tooltip("ci_lower:Q", title="95% CI 下限", format=".1%"),
            alt.Tooltip("ci_upper:Q", title="95% CI 上限", format=".1%"),
            alt.Tooltip("n_at_risk:Q", title="仍在观察的小鼠"),
            alt.Tooltip("n_events:Q", title="当天死亡"),
            alt.Tooltip("n_censored:Q", title="当天退出")]
    points = base.mark_point(size=90, filled=True, stroke=p["surface"], strokeWidth=2).encode(
        x=x, y="survival:Q", color=color,
        opacity=alt.condition(hover, alt.value(1), alt.value(0)), tooltip=tips
    ).add_params(hover)
    rule = base.mark_rule(color=p["rule"], strokeWidth=1).encode(x=x).transform_filter(hover)
    # direct labels where each curve crosses S = 0.5 (the KM median), alternating above/below
    med = km[km["survival"] <= 0.5].sort_values("time").groupby("label", sort=False).head(1)
    med = med.assign(text=med["label"] + " · 中位 " + med["time"].round().astype(int).astype(str)
                     + " 天", y=0.5)
    layers += [half, line, rule, points]
    for i, (_, r) in enumerate(med.set_index("label").reindex(labels).dropna(
            subset=["time"]).reset_index().iterrows()):
        layers.append(alt.Chart(pd.DataFrame([r])).mark_text(
            align="left", dx=6, dy=-10 if i % 2 == 0 else 14, fontSize=12,
            color=p["text"]).encode(x=x, y="y:Q", text="text:N"))
    return alt.layer(*layers).properties(height=380)


def chemical_space_scatter(space: pd.DataFrame, highlight: list[str] | None = None,
                           mode: str = "light") -> alt.Chart:
    """PCA of RDKit descriptors. One series; the picked compound and its nearest neighbours
    (if any) are a second, labelled group. A map of structures, not of activity."""
    p = _p(mode)
    d = space.copy()
    hl = set(highlight or [])
    d["group"] = ["所选化合物及其近邻" if n in hl else "其他化合物" for n in d["compound_name"]]
    domain = ["其他化合物", "所选化合物及其近邻"]
    base = alt.Chart(d).encode(
        x=alt.X("pc1:Q", title="主成分 1（主要反映分子大小）"),
        y=alt.Y("pc2:Q", title="主成分 2"),
        tooltip=[alt.Tooltip("compound_name:N", title="化合物"),
                 alt.Tooltip("mol_wt:Q", title="分子量", format=".1f"),
                 alt.Tooltip("clogp:Q", title="cLogP（估算）", format=".2f"),
                 alt.Tooltip("tpsa:Q", title="TPSA（Å²）", format=".1f")])
    pts = base.mark_circle(size=64, opacity=0.8, stroke=p["surface"], strokeWidth=2).encode(
        color=alt.Color("group:N", title=None, scale=alt.Scale(domain=domain,
                        range=[p["series"][0], p["series"][1]]),
                        legend=alt.Legend(orient="top") if hl else None),
        order=alt.Order("group:N", sort="ascending"))
    layers = [pts]
    if hl:
        layers.append(base.transform_filter(alt.datum.group == domain[1])
                      .mark_text(align="left", dx=7, dy=-7, fontSize=11, color=p["text"])
                      .encode(text="compound_name:N"))
    return alt.layer(*layers).properties(height=420)
