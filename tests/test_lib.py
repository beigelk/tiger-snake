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
