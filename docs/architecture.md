# 架构

## 数据流

```
genomics.senescence.info/drugs/dataset.zip         eutils.ncbi.nlm.nih.gov (ESummary)
            │ fetch-drugage                                   │ fetch-pubmed
            ▼                                                 ▼
data/raw/drugage/<snapshot>/                      data/raw/pubmed/<snapshot>/
  dataset.zip  drugage.csv  release.html            esummary_000.json ...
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

## 数据库表

| 表 | 内容 |
|---|---|
| `drugage_raw` | CSV 原文，全部 VARCHAR，加 `record_id` |
| `drugage` | 清洗后记录（字段见 [data_sources.md](data_sources.md)） |
| `pubmed_articles` | `pubmed_id, found, error, title, journal, pub_date, pub_year, authors, first_author, doi` |
| `dataset_snapshots` | `source, snapshot_id, manifest_json` |
| `validation_results` | `check_id, severity, passed, message, affected_rows, example_record_ids` |
| `build_info` | 构建时间、工具版本、DuckDB 版本、是否 `--force` |

## 扩展点
- 新数据源：`sources/<name>.py`（fetch + manifest）→ `build.py` 中加载 → `validate.py` 加规则 → 测试。
- 新页面：在 `app/streamlit_app.py` 加标签页，查询放在 `queries.py`。
