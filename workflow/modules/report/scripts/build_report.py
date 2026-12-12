"""build_report: the run's report of figures and tables.

Snakemake script (rule ``build_report``). Reads the tables and figures that
report.smk's plan lists and writes report.md plus the formats in
``report.formats`` (report.html, report.docx, report_notion.docx) with
snake_core.report.

Sections (each only when its module ran):
  1 Summary          samples, cells, analyses
  2 Samples          status of every sample in the sample tables
  3 Preprocessing    cells before and after filtering per sample
  4 Integration      Harmony UMAPs
  5 Annotation       cell-type levels, sample metadata, UMAPs, TCR clonotypes
  6 TCR repertoire   clone sizes, clonal overlap, Trex, epitopes per edit distance
  7 Analyses         per analysis: UMAPs, DE gene counts, top pathways,
                     composition (propeller)
  8 Settings         the main analysis options
Params:  project, options (``report``), plan (see report.smk), settings
"""

import glob
import os

import pandas as pd
import yaml
from snake_core.logging import log_message, redirect_to_log
from snake_core.report import Report

redirect_to_log(snakemake.log[0])
inp = snakemake.input
par = snakemake.params
opts = dict(par.options or {})
max_rows = opts.get("max_table_rows", 40)
max_figs = opts.get("max_figures", 12)
project = par.project
plan = par.plan


def read(path, **kw):
    """Read a TSV, or an empty table when it is missing or empty."""
    if not path:
        return pd.DataFrame()
    try:
        return pd.read_csv(path, sep="\t", **kw)
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return pd.DataFrame()


def pngs(folder):
    """PNG files of a figure folder, sorted."""
    return sorted(glob.glob(os.path.join(folder, "**", "*.png"), recursive=True)) if folder else []


def caption(path, prefix=""):
    """Caption from a figure file name: drop the project prefix and underscores."""
    name = os.path.splitext(os.path.basename(path))[0]
    name = name.replace(f"{project['name']}_{project.get('version', '')}", "").strip("_")
    return (prefix + name.replace("__", ": ").replace("_", " ")).strip()


def figures(folder, prefix="", limit=None):
    """Add a folder's PNGs (at most `limit`) and say how many were left out."""
    files = pngs(folder)
    limit = limit or max_figs
    for f in files[:limit]:
        r.figure(f, caption=caption(f, prefix))
    if len(files) > limit:
        r.text(f"_{len(files) - limit} more figures in `{os.path.relpath(folder, os.path.dirname(snakemake.output.md))}`._")


def de_counts(path, padj, lfc):
    """Up and down genes per comparison and cell type of a combined DE table."""
    df = read(path)
    if df.empty:
        return df
    p = "p_val_adj" if "p_val_adj" in df.columns else ("FDR" if "FDR" in df.columns else "padj")
    fc = "avg_log2FC" if "avg_log2FC" in df.columns else "logFC" if "logFC" in df.columns else "log2FoldChange"
    if p not in df.columns or fc not in df.columns:
        return pd.DataFrame()
    keys = [c for c in ("comparison", "group_by_value", "cell_type") if c in df.columns]
    sig = df[(df[p] < padj) & (df[fc].abs() > lfc)]
    out = df.groupby(keys).size().rename("tested").to_frame()
    out["up"] = sig[sig[fc] > 0].groupby(keys).size()
    out["down"] = sig[sig[fc] < 0].groupby(keys).size()
    return out.fillna(0).astype(int).reset_index()


status = read(inp.status)
qc = read(inp.preprocess_summary) if inp.preprocess_summary else pd.DataFrame()
ann = plan.get("annotate") or {}
rep = plan.get("repertoire") or {}

r = Report(
    opts.get("title") or f"{project['name']} {project.get('version', '')}".strip(),
    subtitle="tiger-snake: T-cell immune gene expression and repertoire",
)

# 1 Summary -------------------------------------------------------------------
r.heading("Summary")
counts = status["status"].value_counts() if "status" in status.columns else pd.Series(dtype=int)
ds = status["Dataset"].nunique() if "Dataset" in status.columns else 0
lines = [f"{len(status)} samples in {ds} dataset(s): " + ", ".join(f"{n} {k}" for k, n in counts.items()) + "."]
if "After_filtering" in qc.columns:
    lines.append(f"{int(qc['After_filtering'].sum()):,} cells after filtering.")
tcr = read(ann.get("tcr_summary"))
if not tcr.empty:
    lines.append(f"{len(tcr)} samples with TCR contigs, {int(tcr['cells'].sum()):,} cells with a clonotype.")
if plan.get("analyses"):
    lines.append("Analyses: " + ", ".join(a["id"] for a in plan["analyses"]) + ".")
r.bullets(lines)

# 2 Samples -------------------------------------------------------------------
r.heading("Samples")
r.text("Status of every sample in the sample tables (excluded samples and why).")
r.table(status.drop(columns=[c for c in status.columns if c.endswith("_path")], errors="ignore"),
        caption="Samples", max_rows=max_rows)

# 3 Preprocessing -------------------------------------------------------------
if not qc.empty:
    r.heading("Preprocessing")
    r.text("Per-sample Seurat objects from the Cell Ranger filtered matrices, filtered on counts, features "
           "and mitochondrial percentage (QC plots: `results/preprocess/filter_and_process/`).")
    r.table(qc, caption="Cells before and after filtering", max_rows=max_rows)

# 4 Integration ---------------------------------------------------------------
if plan.get("integrate_umaps"):
    r.heading("Integration")
    r.text("Samples are merged and integrated with Harmony.")
    for f in plan["integrate_umaps"]:
        r.figure(f, caption=caption(f))

# 5 Annotation ----------------------------------------------------------------
if ann:
    r.heading("Annotation")
    r.text("SingleR labels, coarser cell-type levels, metadata from the sample tables and, with TCR data, "
           "clonotypes (scRepertoire).")
    lv = read(ann.get("celltype_levels"))
    if not lv.empty:
        r.table(lv, caption="Cell-type levels", max_rows=max_rows)
    sm = read(ann.get("sample_metadata"))
    if not sm.empty:
        r.table(sm, caption="Sample metadata", max_rows=max_rows, max_cols=10)
    if not tcr.empty:
        r.table(tcr, caption="TCR cells and clonotypes per sample", max_rows=max_rows)
    figures(ann.get("figures"))

# 6 TCR repertoire ------------------------------------------------------------
if rep:
    r.heading("TCR repertoire")
    r.heading("Clone sizes", 2)
    figures(rep["clone_size_figures"])
    r.heading("Clonal overlap", 2)
    idx = read(rep["overlap_index"])
    r.text(f"clonalOverlap between the samples of each condition: {len(idx)} tables "
           "(`results/repertoire/clonotype_overlap/`).")
    figures(rep["overlap_figures"], limit=min(max_figs, 6))
    if rep.get("trex_figures"):
        r.heading("Trex embedding", 2)
        figures(rep["trex_figures"])
    for e in rep["epitope"]:
        r.heading(f"Epitopes, edit distance {e['edit_dist']}", 2)
        r.table(read(e["table"]), caption=f"Cells per epitope species and condition (edit distance {e['edit_dist']})",
                max_rows=max_rows)
        figures(e["figures"])

# 7 Analyses ------------------------------------------------------------------
if plan.get("analyses"):
    r.heading("Analyses")
    padj, lfc = opts.get("de_padj", 0.05), opts.get("de_log2fc", 0.25)
    for a in plan["analyses"]:
        r.heading(a["id"], 2)
        if a.get("umaps"):
            figures(a["umaps"], limit=4)
        for d in a["de"]:
            r.table(de_counts(d["table"], padj, lfc),
                    caption=f"{d['kind']} DE {d['unit']}: genes with padj < {padj} and |log2FC| > {lfc}",
                    max_rows=max_rows)
        for f in a["fgsea"]:
            df = read(f["table"])
            if not df.empty and "padj" in df.columns:
                cols = [c for c in ("comparison", "cell_type", "pathway", "NES", "padj") if c in df.columns]
                df = df.sort_values("padj").head(opts.get("top_pathways", 10))[cols]
            r.table(df, caption=f"fgsea {f['unit']}: top pathways", max_rows=max_rows)
        for p in a["propeller"]:
            r.table(read(p["table"]), caption=f"Composition {p['unit']} (propeller)", max_rows=max_rows)

# 8 Settings ------------------------------------------------------------------
r.heading("Settings")
r.text("Main analysis options (the full config is in `config/` of the output folder).")
settings = {k: v for k, v in dict(par.settings).items() if v is not None}
r.text("```\n" + yaml.safe_dump(settings, sort_keys=False, default_flow_style=None).strip() + "\n```")

prefix = snakemake.output.md[: -len(".md")]
formats = list(opts.get("formats", ["html", "docx", "notion"]))
written = r.render(prefix, formats=formats)
log_message(f"Report written: {', '.join(written.values())}", level="DONE")
