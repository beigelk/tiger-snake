"""Checks on a finished run of the synthetic project (tests/run_synthetic.sh).

The run folder defaults to tests/data/output/synthetic_v0; set TIGER_OUTPUT to
check another one. Tests of modules that did not run are skipped.
"""

import glob
import os

import pandas as pd
import pytest

OUT = os.environ.get("TIGER_OUTPUT", os.path.join(os.path.dirname(__file__), "data", "output", "synthetic_v0"))
RES = os.path.join(OUT, "results")

pytestmark = pytest.mark.skipif(not os.path.isdir(RES), reason=f"no synthetic run at {OUT}")
RUN = ["C101", "C102", "C203", "C204", "C305", "C306B"]


def path(*parts):
    p = os.path.join(RES, *parts)
    if not os.path.exists(p):
        pytest.skip(f"missing {os.path.relpath(p, OUT)}")
    return p


def tsv(*parts):
    return pd.read_csv(path(*parts), sep="\t")


def test_sample_status():
    st = tsv("setup", "samplesheet", "sample_status.tsv").set_index("Sample_ID")
    assert sorted(st.index[st["status"] == "run"]) == RUN
    assert st.loc["C407", "status"] == "excluded"  # Include = n in the clinical sheet


def test_preprocessing_keeps_most_cells():
    qc = tsv("preprocess", "preprocess_summary.tsv")
    assert list(qc["sample"]) == RUN
    assert (qc["Kept_pct"] > 80).all()


def test_annotation_labels_and_clones():
    meta = tsv("annotate", "annotate_object", "tables", "cell_metadata.tsv")
    assert meta["Synth_labels"].nunique() == 5
    assert set(meta["Psychosis"].dropna()) == {"No", "Yes"}
    tcr = tsv("annotate", "tcr_clones", "tables", "tcr_summary.tsv")
    assert (tcr["clonotypes"] < tcr["cells"]).all()  # expanded clones


def test_clone_size_proportions():
    cs = tsv("repertoire", "clone_size_plots", "tables", "clone_size_counts.tsv")
    sums = cs.groupby(["by", "group"])["proportion"].sum()
    assert ((sums - 1).abs() < 1e-6).all()
    # The psychosis samples carry a hyperexpanded-sized clone
    large = cs[(cs["by"] == "condition") & cs["clone_size"].str.startswith("Large")].set_index("group")["proportion"]
    assert large["SCZ"] > large["Control"]


def test_epitopes_found_and_edit_distance_adds_cells():
    n = {}
    for ed in (0, 1):
        t = tsv("repertoire", "epitope_annotate", f"editdist{ed}", "tables", "cells_per_species__condition.tsv")
        assert {"CMV", "EBV", "InfluenzaA", "SARS-CoV-2"} <= set(t["Epitope.species"])
        n[ed] = t.drop(columns="Epitope.species").to_numpy().sum()
    assert n[1] > n[0]  # the one-residue variants match only at distance 1


def test_overlap_uses_each_method():
    idx = tsv("repertoire", "clonotype_overlap", "overlap_index.tsv")
    assert set(idx["condition"]) == {"Control", "CH22", "SCZ"}
    t = {m: tsv("repertoire", "clonotype_overlap", "tables", f) for m, f in
         idx[(idx["condition"] == "Control") & (idx["clone_call"] == "aa")][["method", "table"]].values}
    # raw counts shared clones (same CDR3 aa; nt differs, so strict finds none); the overlap coefficient is a fraction (the old scripts drew raw for both)
    assert t["raw"].drop(columns="sample").max().max() >= 1
    assert t["overlap"].drop(columns="sample").max().max() <= 1


def test_trex_embedding():
    cl = tsv("repertoire", "trex_embedding", "tables", "trex_clusters.tsv")
    assert len(cl) > 50 and cl["trex_cluster"].nunique() > 1


def test_de_finds_the_disease_genes_in_t_cells():
    de = tsv("analysis", "de_sc", "MAIN_ALL", "Group__Synth_celltype_level_1", "tables", "de_results_combined.tsv")
    hit = de[(de["gene"] == "IFNG") & (de["cell_type"] == "T cells") & (de["comparison"] == "SCZ_vs_Control")]
    assert len(hit) == 1 and hit["avg_log2FC"].iloc[0] > 1 and hit["p_val_adj"].iloc[0] < 0.01
    assert set(de["comparison"]) == {"CH22_vs_Control", "SCZ_vs_Control", "SCZ_vs_CH22"}


def test_pseudobulk_and_clone_size_de():
    pb = tsv("analysis", "de_pseudobulk", "MAIN_ALL", "Group__Synth_celltype_level_1", "tables", "de_results_combined.tsv")
    assert len(pb) > 100
    files = glob.glob(os.path.join(RES, "analysis", "de_clone_size", "MAIN_TCR", "*", "tables", "de_results_combined.tsv"))
    assert files and len(pd.read_csv(files[0], sep="\t")) > 0


def test_de_on_the_epitope_object():
    de = tsv("analysis", "de_sc", "EPI_ALL", "TRB_Epitope.species__Synth_celltype_level_1", "tables",
             "de_results_combined.tsv")
    assert set(de["comparison"]) == {"InfluenzaA_vs_CMV"}


def test_fgsea_finds_the_disease_set():
    fg = tsv("analysis", "fgsea", "MAIN_ALL", "sc__Group__Synth_celltype_level_1__synthetic", "tables",
             "fgsea_results_combined.tsv")
    hit = fg[(fg["pathway"] == "SYNTH_DISEASE_UP") & (fg["cell_type"] == "T cells")]
    assert (hit["padj"] < 0.05).any() and (hit["NES"] > 0).all()


def test_composition_propeller():
    pr = tsv("analysis", "composition_propeller", "MAIN_ALL", "Group__Synth_labels", "tables", "propeller_results.tsv")
    assert len(pr) == 5


SL = ("slingshot", "{rule}", "MAIN_ALL", "{unit}")


def sl(rule, unit, *parts):
    return path(*[p.format(rule=rule, unit=unit) for p in SL], *parts)


def test_slingshot_finds_lineages_from_the_naive_cells():
    # CD8 T cells re-clustered (one cell type), start = highest naive-marker score
    scores = pd.read_csv(sl("slingshot_embed", "CD8_T__SCZ_vs_Control", "tables", "start_cluster_naive_scores.tsv"), sep="\t")
    assert len(scores) >= 2 and scores["naive_score"].iloc[0] > scores["naive_score"].iloc[-1]
    lin = pd.read_csv(sl("slingshot_fit", "CD8_T__SCZ_vs_Control", "tables", "lineages.tsv"), sep="\t")
    assert (lin["start"] == scores["cluster"].iloc[0]).all()
    assert len(lin) >= 1


def test_slingshot_disease_cells_sit_further_along():
    # CD8 T cells: one naive -> effector lineage, disease cells further along
    for unit in ("CD8_T__SCZ_vs_Control", "CD8_T__CH22_vs_Control"):
        ps = pd.read_csv(sl("slingshot_sample_tests", unit, "tables", "per_sample_summary.tsv"), sep="\t")
        by = ps[ps["Lineage"] == "Lineage1"].groupby("condition")["mean_pseudotime"].mean()
        disease = unit.split("__")[1].split("_vs_")[0]
        assert by[disease] > by["Control"], unit
        tests = pd.read_csv(sl("slingshot_sample_tests", unit, "tables", "sample_level_tests.tsv"), sep="\t")
        assert tests["p_value"].notna().all()  # min_samples_per_condition: 2


def test_slingshot_b_cells_branch():
    # naive B cells -> memory or plasma cells: two lineages, lineage usage and fate selection tested
    lin = pd.read_csv(sl("slingshot_fit", "B_cells__SCZ_vs_Control", "tables", "lineages.tsv"), sep="\t")
    assert len(lin) >= 2 and lin["start"].nunique() == 1
    tests = pd.read_csv(sl("slingshot_sample_tests", "B_cells__SCZ_vs_Control", "tables", "sample_level_tests.tsv"), sep="\t")
    assert "lineage usage" in set(tests["measure"])
    ct = pd.read_csv(sl("slingshot_condiments", "B_cells__SCZ_vs_Control", "tables", "condiments_tests.tsv"), sep="\t")
    assert "fate_selection" in set(ct["test"])


def test_slingshot_condiments_and_tradeseq():
    ct = pd.read_csv(sl("slingshot_condiments", "CD8_T__SCZ_vs_Control", "tables", "condiments_tests.tsv"), sep="\t")
    assert {"topology", "progression"} <= set(ct["test"])
    cond = pd.read_csv(sl("tradeseq_tests", "CD8_T__SCZ_vs_Control", "tables", "tradeseq_conditionTest.tsv"), sep="\t")
    # effector genes rise more steeply in disease
    assert set(cond.head(10)["gene"]) & {"GZMB", "GZMH", "CX3CR1", "KLRG1"}
    assert "fdr" in cond.columns
    assert glob.glob(os.path.join(sl("tradeseq_plots", "CD8_T__SCZ_vs_Control", "figures"), "*.png"))


def test_slingshot_null_knots_stops_at_evaluatek():
    aic = pd.read_csv(sl("tradeseq_evaluatek", "CD8_T__SCZ_vs_CH22__knots", "tables", "evaluateK_aic.tsv"), sep="\t")
    assert list(aic["knots"]) == [3, 4, 5]
    assert not os.path.exists(os.path.join(RES, "slingshot", "tradeseq_fit", "MAIN_ALL", "CD8_T__SCZ_vs_CH22__knots"))


def test_figures_drawn():
    for folder in [("visualization", "umaps", "MAIN_ALL", "figures"),
                   ("visualization", "volcano_plots", "MAIN_ALL", "sc__Group__Synth_celltype_level_1", "figures"),
                   ("repertoire", "epitope_figures", "editdist1", "figures")]:
        assert glob.glob(os.path.join(path(*folder), "**", "*.png"), recursive=True), folder


def test_custom_script_ran():
    done = tsv("custom", "metadata_umaps", "done.tsv")
    assert done["files"].iloc[0] >= 2


def test_report():
    html = os.path.join(OUT, "reports", "report.html")
    if not os.path.exists(html):
        pytest.skip("no report")
    text = open(html, encoding="utf-8").read()
    for heading in ("Samples", "TCR repertoire", "Analyses"):
        assert heading in text
    assert os.path.getsize(html) > 100_000  # figures are embedded


def test_reproduce_scripts():
    jobs = glob.glob(os.path.join(OUT, "reproduce", "*", "*.R"))
    if not jobs:
        pytest.skip("export.r_scripts off")
    text = open(os.path.join(OUT, "reproduce", "annotate", "relevel_celltypes.R"), encoding="utf-8").read()
    assert 'OUT <- "' in text and "snakemake <- new(\"Snakemake\"" in text
    assert 'file.path(RERUN, "results/annotate/relevel_celltypes' in text
    assert os.path.exists(os.path.join(OUT, "reproduce", "core", "R", "snake_init.R"))
    listed = pd.read_csv(os.path.join(OUT, "reproduce", "jobs.tsv"), sep="\t")
    assert len(listed) >= len(jobs)


def test_rule_reports():
    index = os.path.join(OUT, "reports", "rules", "index.html")
    if not os.path.exists(index):
        pytest.skip("no rule reports")
    rep = os.path.join(OUT, "reports", "rules", "annotate", "annotate_object", "annotate_object")
    for ext in (".html", ".docx", "_notion.docx"):
        assert os.path.exists(rep + ext)
    text = open(rep + ".html", encoding="utf-8").read()
    assert "Methods" in text and "Figure 1. UMAP of the integrated object" in text
    sling = os.path.join(OUT, "reports", "rules", "slingshot", "slingshot_fit", "slingshot_fit.html")
    if os.path.exists(sling):
        text = open(sling, encoding="utf-8").read()
        assert "Slingshot" in text and "principal curves" in text
