# report

One report of the run in `reports/`:

- `report.html`: one self-contained page (figures embedded)
- `report.docx`: Word, with a table of contents
- `report_notion.docx`: plain Word that pastes cleanly into Notion (headings
  1-3, short plain tables, PNG figures, captions as plain text)
- `report.md`: the Markdown they are made from

Built with `snake_core.report` (pandoc via `pypandoc_binary`; no Quarto).
Copied from rat-snake's report module, with tiger-snake's sections.

## Sections

Each section is there when its module is in `modules`: summary; samples and
their status; preprocessing (cells before and after filtering); integration
UMAPs; annotation (cell-type levels, sample metadata, TCR cells and
clonotypes, UMAPs); TCR repertoire (clone sizes, clonal overlap, Trex UMAPs,
epitopes per edit distance); per analysis the UMAPs, the number of DE genes
per comparison and cell type, the top fgsea pathways and the propeller
composition table; settings. Figure folders are shown up to
`max_figures` figures; full tables and every figure stay in `results/`.

## Rule reports

`rule_reports` writes one methods-style report per rule that ran R jobs, in
`reports/rules/<module>/<rule>/<rule>.{html,docx,_notion.docx}`, and
`reports/rules/index.html`. Each has: Methods (the rule's docstring and its
script's header), Settings shared by all jobs, Software (R and package
versions), and Results: per job its inputs, the settings that differ between
jobs, its figures ("Figure N.") and tables ("Table N.") with legends. Legends
come from the `caption` of `plot_pdf_and_png()` / `write_table()` in the
scripts, or from the file name. Built from `records/` (see snake-core's
README). Limits are in `export:` (`report_max_rows`, `report_max_figures`,
`report_max_tables`); `export.reports: false` turns it off.

## Options (`report`)

| Option | Default | Meaning |
|---|---|---|
| `formats` | `[html, docx, notion]` | Formats to write |
| `title` | project name and version | Report title |
| `max_table_rows` | 40 | Rows shown per table |
| `max_figures` | 12 | Figures shown per figure folder |
| `de_padj`, `de_log2fc` | 0.05, 0.25 | Thresholds of the DE gene counts |
| `top_pathways` | 10 | fgsea pathways shown per job |

## Rules

<!-- RULES:START -->
| Rule | Kind | What it does |
|---|---|---|
| `build_report` | rule | Write the run's report as Markdown and the formats in report.formats (HTML, DOCX, Notion DOCX). |
| `rule_reports` | rule | Write one methods-style report per rule (HTML, Word, Notion Word) from the R jobs' records, after every other output. |
<!-- RULES:END -->
