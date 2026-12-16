"""Write a small synthetic tiger-snake project: h5 files, TCR contigs, metadata and configs.

Seven 10x h5 files with the 22q layout of names and sheets, so every part of
the sample matching runs:

- six samples in three conditions (Control, CH22, CH22 + Psychosis), two each
- C_777 has an h5 file but no metadata row (excluded)
- 4-07 is in the clinical sheet with Include = n (excluded)
- 9-99 is in the clinical sheet but has no h5 file (excluded)
- the clinical IDs are messy ("1-01", "2_03", "3 05") and C306 is renamed
  to C306B by the rename table, as in the real project

Cells come from five types (CD4 T, CD8 T, B, NK, monocytes) with marker
genes, some cytokines that differ by condition, and mitochondrial genes. T
cells get TRA and TRB contigs; a few clones are expanded, more so in the
CH22 + Psychosis samples. CD8 T cells run from naive to effector and B
cells from naive to memory or plasma cells, further along in CH22 and
CH22 + Psychosis (for the slingshot module). A SingleR reference (one mean
profile per type, genes x labels CSV) goes with them.

Usage:
    python tests/make_synthetic.py --out tests/data
"""

import argparse
import csv
import os

import h5py
import numpy as np
import pandas as pd
import yaml

TYPES = ["CD4 T cells", "CD8 T cells", "B cells", "NK cells", "Monocytes"]
MARKERS = {
    "CD4 T cells": ["CD3E", "CD3D", "CD4", "IL7R", "CCR7"],
    "CD8 T cells": ["CD3E", "CD3D", "CD8A", "CD8B", "GZMK"],
    "B cells": ["MS4A1", "CD79A", "CD79B", "CD19", "IGHM"],
    "NK cells": ["NKG7", "GNLY", "KLRD1", "NCAM1", "PRF1"],
    "Monocytes": ["CD14", "LYZ", "S100A8", "S100A9", "FCGR3A"],
}
CYTOKINES = ["IFNG", "IL2", "TNF", "IL17A", "IL4", "IL10", "IL6", "CXCL8", "IL1B", "CCL5"]
MT = [f"MT-{g}" for g in ["CO1", "CO2", "CO3", "ND1", "ND2", "ND4", "ATP6", "CYB"]]
N_FILLER = 600
# Up in CD4 T cells of CH22 (more in CH22 + Psychosis); a gene set in gene_sets.gmt
DISEASE_UP = ["IFNG", "TNF", "IL17A"] + [f"GENE{i}" for i in range(1, 16)]
# Trajectories (slingshot module): genes that fall or rise with each cell's
# position t in [0, 1]; B cells branch to memory or plasma cells
TRAJ = {
    "naive_t": ["SELL", "TCF7", "LEF1", "LRRN3"],
    "effector_t": ["GZMB", "GZMH", "CX3CR1", "KLRG1"],
    "naive_b": ["TCL1A", "IGHD", "FCER2", "BACH2"],
    "memory_b": ["CD27", "AIM2", "TNFRSF13B", "FCRL4"],
    "plasma_b": ["MZB1", "JCHAIN", "XBP1", "PRDM1"],
}

# (clinical VCFS.ID, h5 sample part, condition, genotype, sex, include)
SAMPLES = [
    ("1-01", "C_101", "Control", "Control", "F", "y"),
    ("1-02", "C_102", "Control", "Control", "M", "y"),
    ("2_03", "C_203", "CH22", "22q11.2DS", "F", "y"),
    ("2 04", "C_204", "CH22", "22q11.2DS", "M", "y"),
    ("3-05", "C_305", "CH22 + Psychosis", "22q11.2DS", "F", "y"),
    ("3-06", "C_306B", "CH22 + Psychosis", "22q11.2DS", "M", "y"),
    ("4-07", "C_407", "CH22", "22q11.2DS", "F", "n"),
    ("9-99", None, "Control", "Control", "M", "y"),
]
EXTRA_H5 = "C_777"


def gene_names():
    """Marker, cytokine, filler and mitochondrial gene names (no duplicates)."""
    genes = []
    for t in TYPES:
        for g in MARKERS[t]:
            if g not in genes:
                genes.append(g)
    traj = [g for gs in TRAJ.values() for g in gs if g not in genes]
    return genes + CYTOKINES + traj + [f"GENE{i}" for i in range(1, N_FILLER + 1)] + MT


def type_profiles(genes, rng):
    """Mean counts per gene for each cell type (genes x types)."""
    base = rng.gamma(0.6, 1.2, size=len(genes))
    prof = np.tile(base[:, None], (1, len(TYPES)))
    for j, t in enumerate(TYPES):
        for g in MARKERS[t]:
            prof[genes.index(g), j] += 12
    for g in MT:
        prof[genes.index(g), :] += 6
    return prof


def simulate_sample(rng, genes, prof, condition, n_cells):
    """Counts (genes x cells) and the cell type of each cell."""
    weights = np.array([0.3, 0.2, 0.2, 0.1, 0.2])
    types = rng.choice(len(TYPES), size=n_cells, p=weights)
    size = rng.lognormal(0, 0.35, size=n_cells)
    mu = prof[:, types] * size[None, :]
    if condition != "Control":
        tcell = types == 0  # CD4 T cells only, so CD8 T cells of both conditions mix (slingshot)
        for g in DISEASE_UP:
            mu[genes.index(g), tcell] += 4 if condition == "CH22 + Psychosis" else 2
    # trajectories: disease cells sit further along (t), and more B cells
    # become plasma cells
    a, b = (1.3, 2.0) if condition == "Control" else (2.2, 1.3)
    t = rng.beta(a, b, size=n_cells)
    idx = lambda gs: [genes.index(g) for g in gs]
    cd8, bc = types == 1, types == 2
    mu[np.ix_(idx(TRAJ["naive_t"]), np.where(cd8)[0])] += 10 * (1 - t[cd8])
    # effector genes also rise more steeply in disease (tradeSeq conditionTest)
    mu[np.ix_(idx(TRAJ["effector_t"]), np.where(cd8)[0])] += (10 if condition == "Control" else 16) * t[cd8]
    mu[np.ix_(idx(TRAJ["naive_b"]), np.where(bc)[0])] += 10 * (1 - t[bc])
    plasma = rng.random(n_cells) < (0.35 if condition == "Control" else 0.65)
    for fate, sel in (("memory_b", bc & ~plasma), ("plasma_b", bc & plasma)):
        mu[np.ix_(idx(TRAJ[fate]), np.where(sel)[0])] += 10 * t[sel]
    counts = rng.poisson(mu)
    # a few low-quality cells: tiny libraries and high mitochondrial share
    bad = rng.choice(n_cells, size=max(1, n_cells // 25), replace=False)
    counts[:, bad] = rng.poisson(0.05, size=(len(genes), len(bad)))
    for g in MT:
        counts[genes.index(g), bad] += rng.poisson(20, size=len(bad))
    return counts, types


def write_h5(path, counts, genes, barcodes):
    """10x Cell Ranger v3 filtered_feature_bc_matrix.h5 (CSC, genes x barcodes)."""
    from scipy.sparse import csc_matrix

    m = csc_matrix(counts)
    with h5py.File(path, "w") as f:
        g = f.create_group("matrix")
        g.create_dataset("barcodes", data=np.array(barcodes, dtype="S"))
        g.create_dataset("data", data=m.data.astype("int32"))
        g.create_dataset("indices", data=m.indices.astype("int64"))
        g.create_dataset("indptr", data=m.indptr.astype("int64"))
        g.create_dataset("shape", data=np.array(m.shape, dtype="int32"))
        ft = g.create_group("features")
        ft.create_dataset("id", data=np.array([f"ENSG{i:011d}" for i in range(len(genes))], dtype="S"))
        ft.create_dataset("name", data=np.array(genes, dtype="S"))
        ft.create_dataset("feature_type", data=np.array(["Gene Expression"] * len(genes), dtype="S"))
        ft.create_dataset("genome", data=np.array(["GRCh38"] * len(genes), dtype="S"))
        ft.create_dataset("_all_tag_keys", data=np.array(["genome"], dtype="S"))


# Public TRB CDR3s with one epitope species in Trex.database (McPAS/VDJdb), so
# the epitope rules find matches: CMV, EBV, influenza A, SARS-CoV-2 (3 each)
EPITOPE_TRB = ["CASSWTGTDYGYTF", "CASSEGNVAPGELF", "CASSSTGLPYGYTF", "CASSEKARGNEQFF",
               "CASSSGDQNQPQHF", "CASSRTGSTYEQYF", "CASSMSAMGTEAFF", "CASSAELNTYEQYF",
               "CASSQGEGVAEQFF", "CASSQDLFTGGYTF", "CASSTTGSTDTQYF", "CASSIPTSSYEQYF"]
CONDITIONS = ["Control", "CH22", "CH22 + Psychosis"]


def write_contigs(path, rng, barcodes, types, condition, shared):
    """filtered_contig_annotations.csv: TRA and TRB chains for most T cells.

    Clones 3-8 of each sample get a public TRB CDR3 from EPITOPE_TRB (which
    ones depends on the condition); clone 9 gets a one-residue variant of
    one, which only matches at edit distance 1 or more.
    """
    aa = list("ACDEFGHIKLMNPQRSTVWY")
    cols = ["barcode", "is_cell", "contig_id", "high_confidence", "length", "chain", "v_gene", "d_gene",
            "j_gene", "c_gene", "full_length", "productive", "cdr3", "cdr3_nt", "reads", "umis",
            "raw_clonotype_id", "raw_consensus_id"]
    tcells = [b for b, t in zip(barcodes, types) if t in (0, 1) and rng.random() < 0.9]
    # expanded clones: 1 large (+ 1 hyperexpanded-sized in psychosis), a few small, the rest single
    sizes = [25, 6, 4, 3] + ([45] if condition == "CH22 + Psychosis" else [])
    clones, i = [], 0
    for s in sizes:
        clones.append(tcells[i:i + s])
        i += s
    clones += [[b] for b in tcells[i:]]
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for k, cells in enumerate(clones):
            if k < len(shared):
                cdr3a, cdr3b = shared[k]
            else:
                cdr3a = "CA" + "".join(rng.choice(aa, 9)) + "F"
                cdr3b = "CAS" + "".join(rng.choice(aa, 9)) + "F"
            if 2 <= k < 8:
                cdr3b = EPITOPE_TRB[(k + 3 * CONDITIONS.index(condition)) % len(EPITOPE_TRB)]
            elif k == 8:
                cdr3b = EPITOPE_TRB[CONDITIONS.index(condition)][:-2] + "SF"
            nts = ["".join(rng.choice(list("ACGT"), len(c) * 3)) for c in (cdr3a, cdr3b)]
            for b in cells:
                for chain, cdr3, nt, v, j, c in (("TRA", cdr3a, nts[0], f"TRAV{k % 20 + 1}", "TRAJ1", "TRAC"),
                                                 ("TRB", cdr3b, nts[1], f"TRBV{k % 25 + 1}", "TRBJ1-1", "TRBC1")):
                    w.writerow([b, "true", f"{b}_contig_{chain}", "true", 500, chain, v, "", j, c, "true", "true",
                                cdr3, nt, 1000, 10, f"clonotype{k + 1}", f"clonotype{k + 1}_consensus_1"])


def write_metadata(meta_dir):
    """Clinical sheet (xlsx), rename table and the transposed group table, in the 22q layout."""
    os.makedirs(meta_dir, exist_ok=True)
    rows = []
    for vcfs, part, cond, geno, sex, inc in SAMPLES:
        rows.append({"VCFS.ID": vcfs, "Full_Condition": cond, "Condition": cond, "Genotype": geno, "Sex": sex,
                     "Age": str(20 + len(rows)), "Problem.List": "none\nlisted" if vcfs == "1-01" else "none",
                     "Include": inc})
    pd.DataFrame(rows).to_excel(os.path.join(meta_dir, "sample_metadata.xlsx"), index=False)
    pd.DataFrame({"previous": ["C306"], "new": ["C306B"]}).to_csv(os.path.join(meta_dir, "rename_samples.csv"), index=False)
    groups = {"Control": "Control", "CH22": "CH22", "CH22 + Psychosis": "SCZ"}
    ids = []
    for vcfs, part, cond, *_ in SAMPLES:
        sid = "C" + "".join(ch for ch in vcfs if ch.isdigit())
        sid = "C306B" if sid == "C306" else sid
        ids.append(f"{sid}_{groups[cond]}")
    with open(os.path.join(meta_dir, "metadata_group.csv"), "w") as fh:
        fh.write(",".join(ids) + "\n")
    with open(os.path.join(meta_dir, "cytokines_of_interest.txt"), "w") as fh:
        fh.write("\n".join(CYTOKINES) + "\n")


def write_reference(path, genes, prof):
    """SingleR reference: genes x labels CSV of log mean expression (one column per cell type)."""
    df = pd.DataFrame(np.log1p(prof), index=genes, columns=TYPES)
    df.to_csv(path)


def write_gmt(path, genes, rng):
    """Gene sets for fgsea: one per cell type's markers, the cytokines, and random filler sets."""
    sets = {f"SYNTH_{t.upper().replace(' ', '_')}": MARKERS[t] for t in TYPES}
    sets["SYNTH_CYTOKINES"] = CYTOKINES
    sets["SYNTH_DISEASE_UP"] = DISEASE_UP
    filler = [g for g in genes if g.startswith("GENE") and g not in DISEASE_UP]
    for i in range(1, 41):
        sets[f"SYNTH_RANDOM_{i}"] = list(rng.choice(filler, 40, replace=False))
    with open(path, "w") as fh:
        for name, gs in sets.items():
            fh.write("\t".join([name, "synthetic"] + list(gs)) + "\n")


def config(out):
    """The synthetic config: 22q-style matching, low QC thresholds, small analyses."""
    data = os.path.abspath(out)
    meta = os.path.join(data, "metadata")
    return {
        "project": {"name": "synthetic", "version": "v0", "output_root": os.path.join(data, "output")},
        "seed": 42,
        "software": {"mode": "none"},
        "datasets": {
            "d1": {
                "gex_dir": os.path.join(data, "gex"),
                "sample_regex": "^(.*?)_Ch22",
                "sample_id_remove": "_",
                "tcr_dir": os.path.join(data, "tcr"),
                "tcr_suffix": "_TCR",
                "metadata": {
                    "main": {"file": os.path.join(meta, "sample_metadata.xlsx"), "id_column": "VCFS.ID",
                             "id_remove": "[-_ ]", "id_digit_prefix": "C"},
                    "rename": {"file": os.path.join(meta, "rename_samples.csv")},
                    "supplementary": {"file": os.path.join(meta, "metadata_group.csv"), "transposed": True},
                    "filter": {"Include": "y"},
                },
            }
        },
        "preprocess": {"filter": {"nCount_RNA_min": 100, "nFeature_RNA_min": 50, "nFeature_RNA_max": 2000,
                                  "percent_mt_max": 40}},
        "integrate": {"dims": 10, "umap_groups": ["orig.ident", "Group"]},
        "annotate": {
            "singler": {"reference": os.path.join(meta, "singler_reference.csv"), "label_prefix": "Synth"},
            "celltype_levels": {
                "celltype": {"original_column": "labels",
                             "levels": ["CD4 T cells", "CD8 T cells", "NK cells", "B cells", "Monocytes"]},
                "celltype_level_1": {
                    "source_column": "celltype",
                    "rules": {"CD4 T cells": "T cells", "CD8 T cells": "T cells", "NK cells": "NK cells",
                              "B cells": "B cells", "Monocytes": "Myeloid"},
                    "levels": ["T cells", "NK cells", "B cells", "Myeloid"]},
            },
            "metadata_to_add": {
                "Psychosis": {"source_column": "Full_Condition",
                              "rules": {"Control": "No", "CH22": "No", "CH22 + Psychosis": "Yes"},
                              "levels": ["No", "Yes"]},
            },
            "umap_columns": ["Synth_labels", "Synth_celltype_level_1", "Psychosis", "Clone_size"],
        },
        "modules": ["setup", "preprocess", "integrate", "annotate", "repertoire", "analysis", "slingshot",
                    "visualization", "custom", "report"],
        "slingshot": {
            "celltype_col": "Synth_labels", "sample_col": "Sample_ID",
            "lineage_groups": {
                "CD8_T": {"celltypes": ["CD8 T cells"], "naive_markers": TRAJ["naive_t"]},
                "B_cells": {"celltypes": ["B cells"], "naive_markers": TRAJ["naive_b"], "n_pcs": 8,
                            "recluster_resolution": 1.5},
            },
            "min_cells": 100, "min_cluster_cells": 10, "n_hvg": 300, "n_pcs": 10, "recluster_resolution": 0.8,
            "topology_reps": 10, "min_cells_per_sample": 10, "min_samples_per_condition": 2,
            "tradeseq_n_genes": 150, "tradeseq_nknots": 4, "tradeseq_k_range": [3, 4, 5], "tradeseq_k_genes": 40,
            "n_top_genes_plot": 10, "n_top_genes_umap": 3, "threads": 2,
        },
        "custom": {"scripts": [{"name": "metadata_umaps",
                                "script": "workflow/modules/custom/examples/metadata_umaps.R",
                                "params": {"columns": ["Sex"], "celltype_col": "Synth_labels"}}]},
        "repertoire": {
            "condition_col": "Group", "condition_levels": ["Control", "CH22", "SCZ"], "sample_col": "Sample_ID",
            "cell_filter": [{"col": "Synth_celltype_level_1", "criteria": ["T cells"]}],
            "trex": {"enabled": True, "downsample": 150},
            "epitope": {"edit_dist": [0, 1], "species_of_interest": ["CMV", "EBV", "InfluenzaA", "SARS-CoV-2"]},
            "overlap": {"clone_calls": ["strict", "aa"], "methods": ["overlap", "raw"]},
        },
        "analysis": {
            "de": {"write_xlsx": False},
            "fgsea": {"collections": {"synthetic": {"gmt": os.path.join(meta, "gene_sets.gmt")}}, "min_size": 5},
        },
        "visualization": {
            "umaps": [{"group_by": "Synth_labels", "split_by": "Group", "split_levels": ["Control", "SCZ"]},
                      {"group_by": "Clone_size"}],
        },
        "analyses": {
            "MAIN": {
                "ALL": {
                    "subset_info": [{"col": None}],
                    "diff_exp_info": [{"meta_col": ["Group"], "celltype_col": ["Synth_celltype_level_1"],
                                       "condition_levels": ["Control", "CH22", "SCZ"],
                                       "examine_genes": [{"name": "cytokines",
                                                          "gene_list": os.path.join(meta, "cytokines_of_interest.txt")}]}],
                    "pseudobulk_info": [{"sample_col": ["Sample_ID"], "group_by": ["Group"],
                                         "condition_levels": ["Control", "CH22", "SCZ"],
                                         "celltype_col": ["Synth_celltype_level_1"], "min_samples": 2, "min_cells": 5}],
                    "fgsea_info": [{"collections": ["synthetic"], "on": ["sc", "pseudobulk"]}],
                    "composition_info": [{"group_by": "Group", "celltype_col": ["Synth_labels"],
                                          "method": ["propeller", "sccomp"], "remove_outliers": False,
                                          "group_levels": ["Control", "CH22", "SCZ"]}],
                    "slingshot_info": [
                        {"condition_col": "Group", "control_level": "Control", "disease_level": ["CH22", "SCZ"]},
                        # evaluateK path and per-entry settings: CH22 vs SCZ, CD8 T only
                        {"condition_col": "Group", "comparisons": [["CH22", "SCZ"]], "groups": ["CD8_T"],
                         "tradeseq_nknots": None, "integration": "harmony", "name": "knots"},
                    ],
                },
                "TCR": {
                    "subset_info": [{"col": "Clone_size", "criteria": "NA", "invert": True,
                                     "leveling": ["Single", "Small", "Medium", "Large"]}],
                    "diff_exp_info": [{"meta_col": "Clone_size", "meta_comparison": ["Single", "Large"],
                                       "group_by": ["Group"], "celltype_col": ["Synth_labels"]}],
                    "clone_size_info": [{"clone_col": "Clone_size", "clone_levels": ["Single", "Large"],
                                         "condition_col": "Group", "celltype_col": ["Synth_labels"],
                                         "min_donors": 2, "min_cells": 3}],
                    "fgsea_info": [{"collections": ["synthetic"], "on": ["clone_size"]}],
                },
            },
            "EPI": {
                "ALL": {
                    "seurat_obj": "epitope_editdist1",
                    "diff_exp_info": [{"meta_col": "TRB_Epitope.species", "meta_comparison": ["CMV", "InfluenzaA"],
                                       "celltype_col": ["Synth_celltype_level_1"]}],
                },
            },
        },
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default="tests/data")
    ap.add_argument("--cells", type=int, default=220, help="cells per sample")
    a = ap.parse_args()
    rng = np.random.default_rng(1)
    genes = gene_names()
    prof = type_profiles(genes, rng)
    gex = os.path.join(a.out, "gex")
    os.makedirs(gex, exist_ok=True)
    aa = list("ACDEFGHIKLMNPQRSTVWY")
    shared = [("CA" + "".join(rng.choice(aa, 9)) + "F", "CAS" + "".join(rng.choice(aa, 9)) + "F") for _ in range(2)]
    parts = [(p, cond, vcfs) for vcfs, p, cond, *_ in SAMPLES if p] + [(EXTRA_H5, "Control", None)]
    for part, cond, vcfs in parts:
        counts, types = simulate_sample(rng, genes, prof, cond, a.cells)
        barcodes = [f"{''.join(rng.choice(list('ACGT'), 16))}-1" for _ in range(a.cells)]
        write_h5(os.path.join(gex, f"{part}_Ch22_5p_filtered_feature_bc_matrix.h5"), counts, genes, barcodes)
        sid = part.replace("_", "")
        write_contigs(os.path.join(a.out, "tcr", f"{sid}_TCR", "filtered_contig_annotations.csv"),
                      rng, barcodes, types, cond, shared)
    write_metadata(os.path.join(a.out, "metadata"))
    write_reference(os.path.join(a.out, "metadata", "singler_reference.csv"), genes, prof)
    write_gmt(os.path.join(a.out, "metadata", "gene_sets.gmt"), genes, rng)
    with open(os.path.join(a.out, "config_synthetic.yaml"), "w") as fh:
        yaml.safe_dump(config(a.out), fh, sort_keys=False)
    print(f"Wrote synthetic project to {a.out}")


if __name__ == "__main__":
    main()
