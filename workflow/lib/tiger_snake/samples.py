"""Find each dataset's samples and build the sample metadata table.

Replaces ``snakemake/workflow/setup/prepare_metadata.R``, which ran through
``shell()`` while the Snakefile was being parsed. The steps are the same, but
every 22q-specific choice is now an option under ``datasets.<dataset>``:

1. List the Cell Ranger h5 files in ``gex_dir`` (``h5_suffix``), cut the
   sample name out of each file name (``sample_regex``) and remove
   ``sample_id_remove`` from it to get the ID used to match the metadata.
   For ``Sample_1_Ch22_x_filtered_feature_bc_matrix.h5`` the defaults of the
   22q config give name ``Sample_1`` and ID ``Sample1``.
2. Read the main (clinical) sheet, clean its ID column (``id_remove``,
   ``id_digit_prefix``), then apply the rename table.
3. Read the supplementary table (a transposed one-row CSV of ``<ID>_<Group>``
   values in the 22q project, or a normal table).
4. Join them, keep the rows that pass ``metadata.filter`` and set
   ``Sample_ID``.

Samples that cannot run (no h5 file, filtered out, not in the metadata) are
kept in the table with status ``excluded`` and a reason, so they show up in
``results/setup/sample_status.tsv`` instead of failing the run.
"""

import glob
import os
import re

import pandas as pd

H5_SUFFIX = "_filtered_feature_bc_matrix.h5"
CONTIG_FILE = "filtered_contig_annotations.csv"


def _read_text_table(path, header="infer"):
    """Read a CSV or TSV, guessing the separator, with every value as text."""
    return pd.read_csv(path, sep=None, engine="python", dtype=str, keep_default_na=False, header=header)


def read_any_table(path, sheet=0):
    """Read an Excel sheet or a CSV/TSV with every value as text.

    Args:
        path: File path (``.xlsx``/``.xls`` read with pandas' Excel reader).
        sheet: Sheet index (0 = first) or name, for Excel files.

    Returns:
        A ``pandas.DataFrame`` of strings ('' for empty cells).
    """
    if str(path).lower().endswith((".xlsx", ".xls")):
        return pd.read_excel(path, sheet_name=sheet, dtype=str, keep_default_na=False)
    return _read_text_table(path)


def discover_h5(ds):
    """List a dataset's h5 files and the sample name and ID of each.

    Args:
        ds: The ``datasets.<dataset>`` config block. Reads ``gex_dir``,
            ``h5_suffix``, ``sample_regex`` and ``sample_id_remove``.

    Returns:
        A DataFrame with columns ``h5.file``, ``h5.name``, ``sample.name``,
        ``sample.id`` and ``h5_path``, one row per h5 file, sorted by file.
    """
    gex_dir = ds["gex_dir"]
    suffix = ds.get("h5_suffix") or H5_SUFFIX
    regex = re.compile(ds.get("sample_regex") or r"^(.*)$")
    remove = ds.get("sample_id_remove") or ""
    rows = []
    for path in sorted(glob.glob(os.path.join(gex_dir, f"*{suffix}"))):
        fname = os.path.basename(path)
        h5_name = fname[: -len(suffix)] if suffix else fname
        m = regex.search(h5_name)
        name = m.group(1) if m and m.groups() else h5_name
        sid = re.sub(remove, "", name) if remove else name
        rows.append({"h5.file": fname, "h5.name": h5_name, "sample.name": name, "sample.id": sid,
                     "h5_path": os.path.abspath(path)})
    return pd.DataFrame(rows, columns=["h5.file", "h5.name", "sample.name", "sample.id", "h5_path"])


def _clean_text(df):
    """Remove newlines and tabs inside text cells (they break TSV output)."""
    return df.apply(lambda col: col.str.replace(r"[\n\r\t]", "", regex=True) if col.dtype == object else col)


def read_main_metadata(meta):
    """Read the main (clinical) sheet and give each row its ``updated.ID``.

    Args:
        meta: The ``datasets.<dataset>.metadata`` block. Reads ``main``
            (``file``, ``sheet``, ``id_column``, ``id_remove``,
            ``id_digit_prefix``) and the optional ``rename`` (``file``,
            ``from``, ``to``).

    Returns:
        The sheet with ``clin.ID``, ``previous.ID`` and ``updated.ID`` added.
    """
    main = meta["main"]
    df = _clean_text(read_any_table(main["file"], main.get("sheet", 0)))
    idcol = main["id_column"]
    if idcol not in df.columns:
        raise ValueError(f"metadata.main.id_column '{idcol}' is not a column of {main['file']}")
    remove = main.get("id_remove") or ""
    df["clin.ID"] = df[idcol].str.replace(remove, "", regex=True) if remove else df[idcol]
    prefix = main.get("id_digit_prefix") or ""
    df["previous.ID"] = [f"{prefix}{x}" if prefix and re.match(r"^\d", x) else x for x in df["clin.ID"]]
    df["updated.ID"] = df["previous.ID"]
    ren = meta.get("rename")
    if ren and ren.get("file"):
        rt = _read_text_table(ren["file"])
        frm, to = ren.get("from", "previous"), ren.get("to", "new")
        mapping = dict(zip(rt[frm], rt[to]))
        df["updated.ID"] = [mapping.get(x, x) or x for x in df["previous.ID"]]
    return df


def read_supplementary(sup):
    """Read the supplementary table.

    Two layouts:

    - ``transposed: true`` (the 22q ``metadata_group.csv``): one row of
      values such as ``Sample1_Control``; each is split on ``split_sep`` into
      the columns ``into`` (default ``[ID, Group]``).
    - otherwise a normal table with a header and an ``id_column``.

    Args:
        sup: The ``metadata.supplementary`` block.

    Returns:
        A DataFrame whose ``ID`` column holds the sample IDs.
    """
    if sup.get("transposed"):
        raw = _read_text_table(sup["file"], header=None)
        values = [v for v in raw.values.flatten().tolist() if v != ""]
        into = sup.get("into") or ["ID", "Group"]
        sep = sup.get("split_sep", "_")
        rows = []
        for v in values:
            parts = v.split(sep)
            rows.append({k: (parts[i] if i < len(parts) else "") for i, k in enumerate(into)})
        return pd.DataFrame(rows, columns=into).rename(columns={into[0]: "ID"})
    df = _read_text_table(sup["file"])
    return df.rename(columns={sup.get("id_column", "ID"): "ID"})


def sample_table(ds_name, ds):
    """Build one dataset's sample table (every h5 file and metadata row).

    Args:
        ds_name: Dataset name (``Dataset`` column).
        ds: The ``datasets.<dataset>`` config block.

    Returns:
        A DataFrame with one row per sample, the metadata columns, and
        ``Dataset``, ``Sample_ID``, ``Full_ID``, ``h5_path``, ``tcr_path``,
        ``status`` (``run`` or ``excluded``) and ``reason``.
    """
    if not os.path.isdir(ds["gex_dir"]):
        raise ValueError(f"datasets.{ds_name}.gex_dir is not a folder: {ds['gex_dir']}")
    meta = ds.get("metadata") or {}
    for key in ("main", "rename", "supplementary"):
        f = (meta.get(key) or {}).get("file")
        if f and not os.path.exists(f):
            raise ValueError(f"datasets.{ds_name}.metadata.{key}.file not found: {f}")
    h5 = discover_h5(ds)
    if meta.get("main"):
        clin = read_main_metadata(meta)
        df = clin.merge(h5, how="outer", left_on="updated.ID", right_on="sample.id", indicator="_h5")
        sup = meta.get("supplementary")
        if sup and sup.get("file"):
            s = read_supplementary(sup)
            s = s[s["ID"].isin(clin["updated.ID"])].drop_duplicates("ID")
            df = df.merge(s, how="left", left_on="updated.ID", right_on="ID")
            df = df.drop(columns=["ID"])
        df["Sample_ID"] = df["updated.ID"].where(df["updated.ID"].notna(), df["sample.id"])
        df["status"], df["reason"] = "run", ""
        df.loc[df["_h5"] == "left_only", ["status", "reason"]] = ["excluded", "no h5 file"]
        df.loc[df["_h5"] == "right_only", ["status", "reason"]] = ["excluded", "h5 file not in the metadata"]
        for col, keep in (meta.get("filter") or {}).items():
            keep = [str(k) for k in (keep if isinstance(keep, list) else [keep])]
            if col not in df.columns:
                raise ValueError(f"metadata.filter column '{col}' is not in the metadata of dataset {ds_name}")
            out = (df["status"] == "run") & ~df[col].isin(keep)
            df.loc[out, ["status", "reason"]] = ["excluded", f"{col} not in {keep}"]
        df = df.drop(columns=["_h5"])
    else:
        df = h5.copy()
        df["Sample_ID"] = df["sample.id"]
        df["status"], df["reason"] = "run", ""
    df = df.replace("", pd.NA)
    df.insert(0, "Dataset", ds_name)
    df["Full_ID"] = df["Sample_ID"]
    df["tcr_path"] = pd.NA
    tcr_dir = ds.get("tcr_dir")
    if tcr_dir:
        suffix = ds.get("tcr_suffix") or ""
        for i, sid in df["Sample_ID"].items():
            f = os.path.join(tcr_dir, f"{sid}{suffix}", CONTIG_FILE)
            if os.path.exists(f):
                df.loc[i, "tcr_path"] = os.path.abspath(f)
    df["status"] = df["status"].fillna("run")
    df["reason"] = df["reason"].fillna("")
    return df.reset_index(drop=True)


def all_samples(config):
    """Sample tables of every dataset, stacked.

    Raises:
        ValueError: when a sample ID that runs appears in two datasets (cell
            names are prefixed with the sample ID, so they would clash).
    """
    tables = [sample_table(d, ds) for d, ds in config["datasets"].items()]
    df = pd.concat(tables, ignore_index=True) if tables else pd.DataFrame()
    run = df[df["status"] == "run"]
    dup = run["Sample_ID"][run["Sample_ID"].duplicated()].tolist()
    if dup:
        raise ValueError(f"Sample IDs used by more than one h5 file or dataset: {sorted(set(dup))}")
    return df


def build_samples(config):
    """Samples by dataset, as the Snakefile uses them.

    Returns:
        ``{dataset: {Sample_ID: {"h5": path, "tcr": path or None,
        "status": ..., "reason": ...}}}``. Excluded samples with no Sample_ID
        are left out of this dict (they are still in ``all_samples``).
    """
    df = all_samples(config)
    out = {d: {} for d in config["datasets"]}
    for _, r in df.iterrows():
        if pd.isna(r["Sample_ID"]):
            continue
        out[r["Dataset"]][r["Sample_ID"]] = {
            "h5": None if pd.isna(r.get("h5_path")) else r["h5_path"],
            "tcr": None if pd.isna(r.get("tcr_path")) else r["tcr_path"],
            "status": r["status"],
            "reason": r["reason"],
        }
    return out


def usable(samples):
    """``(dataset, sample)`` pairs that run, in a stable order."""
    return [(d, s) for d in samples for s in sorted(samples[d]) if samples[d][s]["status"] == "run"]
