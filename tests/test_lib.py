"""Unit tests for workflow/lib/tiger_snake (no R, no Snakemake run)."""

import os
import subprocess
import sys

import pandas as pd
import pytest
import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "workflow", "lib"))
sys.path.insert(0, os.path.join(ROOT, "core", "python"))

from tiger_snake import samples  # noqa: E402


@pytest.fixture(scope="module")
def synthetic(tmp_path_factory):
    """The synthetic project written by tests/make_synthetic.py."""
    out = tmp_path_factory.mktemp("data")
    subprocess.run([sys.executable, os.path.join(ROOT, "tests", "make_synthetic.py"), "--out", str(out), "--cells", "40"],
                   check=True, capture_output=True)
    with open(out / "config_synthetic.yaml") as fh:
        return yaml.safe_load(fh)


def test_discover_h5_names_and_ids(synthetic):
    ds = synthetic["datasets"]["d1"]
    h5 = samples.discover_h5(ds)
    assert "C_306B" in set(h5["sample.name"])
    assert set(h5["sample.id"]) >= {"C101", "C306B", "C777"}
    assert all(os.path.isabs(p) for p in h5["h5_path"])


def test_sample_table_matches_22q_rules(synthetic):
    df = samples.sample_table("d1", synthetic["datasets"]["d1"]).set_index("Sample_ID")
    run = df[df["status"] == "run"]
    assert sorted(run.index) == ["C101", "C102", "C203", "C204", "C305", "C306B"]
    # clinical "3-06" -> C306 -> renamed C306B, joined to the h5 file and the group table
    assert df.loc["C306B", "VCFS.ID"] == "3-06"
    assert df.loc["C306B", "Group"] == "SCZ"
    assert df.loc["C407", "reason"].startswith("Include")
    assert df.loc["C777", "reason"] == "h5 file not in the metadata"
    assert df.loc["C999", "reason"] == "no h5 file"
    # newlines inside cells are removed (they broke the TSV)
    assert "\n" not in df.loc["C101", "Problem.List"]
    assert run["tcr_path"].notna().all()
    assert (run["Full_ID"] == run.index).all()


def test_without_metadata_every_h5_is_a_sample(synthetic):
    ds = dict(synthetic["datasets"]["d1"], metadata=None)
    df = samples.sample_table("d1", ds)
    assert (df["status"] == "run").all()
    assert len(df) == 8


def test_duplicate_sample_ids_fail(synthetic):
    cfg = dict(synthetic)
    cfg["datasets"] = {"a": synthetic["datasets"]["d1"], "b": synthetic["datasets"]["d1"]}
    with pytest.raises(ValueError, match="more than one"):
        samples.all_samples(cfg)


def test_plain_supplementary_table(tmp_path):
    f = tmp_path / "supp.tsv"
    pd.DataFrame({"Subject": ["C1", "C2"], "Batch": ["a", "b"]}).to_csv(f, sep="\t", index=False)
    df = samples.read_supplementary({"file": str(f), "id_column": "Subject"})
    assert list(df.columns) == ["ID", "Batch"]


class _Paths:
    """Stand-in for snake_core ProjectPaths: results under /out."""

    def result(self, *parts):
        return os.path.join("/out", *parts)


def test_analyses_units_and_ids(synthetic):
    from tiger_snake.analyses import Analyses

    an = Analyses(synthetic, _Paths())
    assert an.ids() == ["MAIN_ALL", "MAIN_TCR", "EPI_ALL"]
    assert an.source_object("EPI_ALL", "x").endswith("epitope_annotate/editdist1/objects/epitope_seurat.qs2")
    assert an.objects["MAIN_TCR"]["source"] == "MAIN_ALL"
    assert an.objects["MAIN_ALL"]["subset_info"] == []  # {col: null} is no rule
    sc = an.unit("sc", "MAIN_TCR", "Clone_size__Synth_labels__by_Group")
    assert sc["condition_levels"] == ["Single", "Large"] and sc["group_by"] == "Group"
    fg = [u["id"] for _, u in an.each("fgsea")]
    assert "pseudobulk__Group__Synth_celltype_level_1__synthetic" in fg
    assert any(i.startswith("clone_size__") for i in fg)
    assert an.de_combined("sc", "MAIN_ALL", "x").endswith("de_sc/MAIN_ALL/x/tables/de_results_combined.tsv")


def test_analyses_need_all():
    from tiger_snake.analyses import Analyses

    with pytest.raises(ValueError, match="no ALL entry"):
        Analyses({"analyses": {"A": {"TCR": {}}}}, _Paths())


def test_analyses_can_start_from_epitope_object():
    from tiger_snake.analyses import Analyses

    cfg = {"modules": ["repertoire"], "analyses": {"EPI": {"ALL": {"seurat_obj": "epitope_editdist2"}, "TCR": {}}}}
    an = Analyses(cfg, _Paths())
    assert an.source_object("EPI_ALL", "annotated.qs2").endswith("epitope_annotate/editdist2/objects/epitope_seurat.qs2")
    assert an.source_object("EPI_TCR", "annotated.qs2") == an.object_path("EPI_ALL")
    with pytest.raises(ValueError, match="needs the repertoire module"):
        Analyses({"modules": [], "analyses": {"EPI": {"ALL": {"seurat_obj": "epitope_editdist2"}}}}, _Paths())
    with pytest.raises(ValueError, match="is not"):
        Analyses(cfg | {"analyses": {"EPI": {"ALL": {"seurat_obj": "seurat_main"}}}}, _Paths())


def test_slingshot_units_comparisons_and_settings():
    from tiger_snake.analyses import Analyses

    block = {"threads": 4, "n_pcs": 20, "tradeseq_nknots": 6, "integration": "none",
             "lineage_groups": {"B": {"celltypes": ["B naive", "Plasma"], "n_pcs": 10},
                                "T": {"celltypes": "CD8 T", "start_cluster": "CD8 naive"}}}
    entries = [
        {"condition_col": "Group", "control_level": "Control", "disease_level": ["CH22", "SCZ"]},
        {"condition_col": "Group", "levels": ["Control", "CH22", "SCZ"], "all_pairs": True, "groups": ["T"],
         "tradeseq_nknots": None, "integration": "harmony", "name": "pairs"},
        {"condition_col": "Sex", "comparisons": [["F", "M"]], "groups": "B", "start_cluster": "c3"},
    ]
    an = Analyses({"slingshot": block, "analyses": {"A": {"ALL": {"slingshot_info": entries}}}}, _Paths())
    units = {u["id"]: u for _, u in an.each("slingshot")}
    assert list(units) == ["B__CH22_vs_Control", "B__SCZ_vs_Control", "T__CH22_vs_Control", "T__SCZ_vs_Control",
                           "T__CH22_vs_Control__pairs", "T__SCZ_vs_Control__pairs", "T__SCZ_vs_CH22__pairs",
                           "B__M_vs_F"]
    # shared < lineage group < entry
    assert units["B__CH22_vs_Control"]["settings"]["n_pcs"] == 10
    assert units["T__CH22_vs_Control"]["settings"]["n_pcs"] == 20
    assert units["T__CH22_vs_Control"]["settings"]["celltypes"] == ["CD8 T"]
    assert units["T__SCZ_vs_CH22__pairs"]["settings"]["tradeseq_nknots"] is None
    assert units["T__SCZ_vs_CH22__pairs"]["settings"]["integration"] == "harmony"
    assert units["T__SCZ_vs_CH22__pairs"]["control_level"] == "CH22"
    assert units["B__M_vs_F"]["settings"]["start_cluster"] == "c3"
    assert "lineage_groups" not in units["B__M_vs_F"]["settings"]


def test_slingshot_units_reject_bad_entries():
    from tiger_snake.analyses import Analyses

    block = {"n_pcs": 20, "lineage_groups": {"B": {"celltypes": ["B"]}}}
    bad = [
        ({"condition_col": "Group"}, "no comparison"),
        ({"condition_col": "Group", "disease_level": "SCZ"}, "needs a control_level"),
        ({"condition_col": "Group", "control_level": "A", "disease_level": "A"}, "compared with itself"),
        ({"condition_col": "Group", "control_level": "A", "disease_level": "B", "groups": ["X"]}, "not in slingshot.lineage_groups"),
        ({"condition_col": "Group", "control_level": "A", "disease_level": "B", "n_pc": 5}, "unknown key"),
        ({"control_level": "A", "disease_level": "B"}, "condition_col is required"),
    ]
    for entry, msg in bad:
        with pytest.raises(ValueError, match=msg):
            Analyses({"slingshot": block, "analyses": {"A": {"ALL": {"slingshot_info": [entry]}}}}, _Paths())
