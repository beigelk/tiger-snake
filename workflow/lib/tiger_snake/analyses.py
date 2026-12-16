"""The ``analyses`` config block as a list of jobs (units) for the analysis and visualization rules.

The block keeps the format of the ANALYSES block of the earlier config, with
lower-case keys::

    analyses:
      MAIN_ANALYSIS:            # analysis name
        ALL:                    # object type: ALL starts from the annotated object,
          subset_info: [...]    #   any other type (TCR, ...) from this analysis' ALL object
          diff_exp_info: [...]
          pseudobulk_info: [...]
          clone_size_info: [...]      # new, optional
          fgsea_info: [...]           # new, optional
          enrichment_info: [...]      # new, optional
          composition_info: [...]     # new, optional
          coupling_info: [...]        # new, optional
          trajectory_info: [...]      # new, optional
          slingshot_info: [...]       # new, optional (slingshot module)
        TCR: {...}

Each ``{analysis}`` wildcard is ``<name>_<type>`` (``MAIN_ANALYSIS_ALL``).
Each unit has an ``id`` that is the ``{unit}`` wildcard of its rule, made from
its columns (``Condition__Monaco_celltype_level_1``) so paths are readable.
"""

import os
import re

DE_KINDS = ("sc", "pseudobulk", "clone_size")


def _as_list(x):
    """``None`` -> [], a scalar -> [scalar], a list stays a list."""
    if x is None:
        return []
    return list(x) if isinstance(x, (list, tuple)) else [x]


def _safe(x):
    """Make a value usable in a file name (spaces and slashes to underscores)."""
    return re.sub(r"[^A-Za-z0-9._+-]+", "_", str(x)).strip("_")


def _unique(units):
    """Give repeated ids a numeric suffix so every unit of a kind has its own folder."""
    seen = {}
    for u in units:
        base = u["id"]
        n = seen.get(base, 0)
        seen[base] = n + 1
        if n:
            u["id"] = f"{base}__{n + 1}"
    return units


def _start_object(name, otype, value, config):
    """Edit distance of an ALL entry's ``seurat_obj: epitope_editdist<N>``, or None (annotated object)."""
    if value in (None, "", "annotated") or otype != "ALL":
        return None
    m = re.fullmatch(r"epitope_editdist(\d+)", str(value))
    if not m:
        raise ValueError(f"analyses.{name}.ALL.seurat_obj: '{value}' is not 'annotated' or 'epitope_editdist<N>'")
    if "repertoire" not in (config.get("modules") or []):
        raise ValueError(f"analyses.{name}.ALL.seurat_obj: {value} needs the repertoire module in `modules`")
    return int(m.group(1))


# -- slingshot ------------------------------------------------------------------
# Keys of a slingshot_info entry that say what to compare; every other key
# overrides a setting of the slingshot block (or of the lineage group).
SLINGSHOT_UNIT_KEYS = ("groups", "condition_col", "control_level", "disease_level", "disease_levels",
                       "comparisons", "levels", "all_pairs", "name")
LINEAGE_GROUP_KEYS = ("celltypes", "cluster_col", "start_cluster", "end_clusters", "naive_markers")


_SCHEMA = os.path.join(os.path.dirname(__file__), "..", "..", "..", "config", "config.schema.yaml")


def slingshot_setting_names():
    """Settings of the slingshot block in the config schema (what an entry or group may override)."""
    try:
        import yaml

        with open(_SCHEMA) as fh:
            props = yaml.safe_load(fh)["properties"]["slingshot"]["properties"]
        return set(props) - {"lineage_groups"}
    except (OSError, KeyError, ImportError):
        return set()


def slingshot_comparisons(e, where):
    """``[(control, disease), ...]`` of one slingshot_info entry.

    Any of (combined, duplicates dropped, order kept):

    - ``control_level`` with ``disease_level`` (one value or a list) or ``disease_levels``
    - ``comparisons``: ``[[control, disease], ...]``
    - ``levels`` with ``all_pairs: true``: every pair, the earlier level as control
    """
    pairs = []
    ctrl = e.get("control_level")
    dis = _as_list(e.get("disease_level")) + _as_list(e.get("disease_levels"))
    if dis and ctrl is None:
        raise ValueError(f"{where}: disease_level needs a control_level")
    pairs += [(ctrl, d) for d in dis]
    for c in _as_list(e.get("comparisons")):
        c = _as_list(c)
        if len(c) != 2:
            raise ValueError(f"{where}: each of comparisons must be [control, disease], not {c}")
        pairs.append((c[0], c[1]))
    if e.get("all_pairs"):
        lv = _as_list(e.get("levels"))
        if len(lv) < 2:
            raise ValueError(f"{where}: all_pairs needs at least two levels")
        pairs += [(lv[i], lv[j]) for i in range(len(lv)) for j in range(i + 1, len(lv))]
    pairs = [(str(a), str(b)) for a, b in pairs]
    if not pairs:
        raise ValueError(f"{where}: no comparison (give control_level + disease_level, comparisons, "
                         "or levels + all_pairs: true)")
    bad = [p for p in pairs if p[0] == p[1]]
    if bad:
        raise ValueError(f"{where}: a level is compared with itself: {bad}")
    return list(dict.fromkeys(pairs))


def slingshot_units(aid, entries, block):
    """One unit per lineage group and comparison of an analysis' slingshot_info.

    A unit's ``settings`` are the slingshot block's settings, then the lineage
    group's, then the entry's own keys (later wins), so any setting can be
    changed for one group or one comparison. ``id`` is
    ``<group>__<disease>_vs_<control>`` (the ``{unit}`` wildcard).
    """
    shared = {k: v for k, v in block.items() if k != "lineage_groups"}
    known = slingshot_setting_names() | set(shared) | set(LINEAGE_GROUP_KEYS)
    groups_cfg = block.get("lineage_groups") or {}
    units = []
    for i, e in enumerate(_as_list(entries)):
        where = f"analyses.{aid}.slingshot_info[{i}]"
        if not isinstance(e, dict):
            raise ValueError(f"{where} must be a mapping")
        unknown = [k for k in e if k not in SLINGSHOT_UNIT_KEYS and k not in known]
        if unknown:
            raise ValueError(f"{where}: unknown key(s) {unknown}; use the comparison keys {list(SLINGSHOT_UNIT_KEYS)} "
                             f"or a setting of the slingshot block")
        if not e.get("condition_col"):
            raise ValueError(f"{where}: condition_col is required")
        groups = _as_list(e.get("groups")) or list(groups_cfg)
        missing = [g for g in groups if g not in groups_cfg]
        if missing:
            raise ValueError(f"{where}: lineage group(s) {missing} are not in slingshot.lineage_groups "
                             f"({list(groups_cfg)})")
        if not groups:
            raise ValueError(f"{where}: slingshot.lineage_groups is empty")
        overrides = {k: v for k, v in e.items() if k not in SLINGSHOT_UNIT_KEYS}
        for g in groups:
            gspec = groups_cfg[g] or {}
            bad = [k for k in gspec if k not in known]
            if bad:
                raise ValueError(f"slingshot.lineage_groups.{g}: unknown key(s) {bad}")
            if not _as_list(gspec.get("celltypes")):
                raise ValueError(f"slingshot.lineage_groups.{g}: celltypes is required")
            for ctrl, dis in slingshot_comparisons(e, where):
                settings = dict(shared)
                settings.update({k: gspec.get(k) for k in LINEAGE_GROUP_KEYS})
                settings.update({k: v for k, v in gspec.items() if k not in LINEAGE_GROUP_KEYS})
                settings.update(overrides)
                settings["celltypes"] = _as_list(settings.get("celltypes"))
                settings["naive_markers"] = _as_list(settings.get("naive_markers"))
                settings["end_clusters"] = _as_list(settings.get("end_clusters")) or None
                uid = f"{g}__{dis}_vs_{ctrl}" + (f"__{e['name']}" if e.get("name") else "")
                units.append({
                    "id": _safe(uid), "group": g, "condition_col": e["condition_col"],
                    "control_level": ctrl, "disease_level": dis, "settings": settings,
                })
    return units


class Analyses:
    """Every analysis object and the jobs to run on it.

    Args:
        config: Snakemake config dict.
        paths: ``snake_core.paths.ProjectPaths``.
    """

    def __init__(self, config, paths):
        self.config = config
        self.P = paths
        self.objects = {}  # analysis id -> {name, type, source, subset_info}
        self.units = {}  # (kind, analysis id) -> [unit dicts]
        for name, types in (config.get("analyses") or {}).items():
            if "ALL" not in types and types:
                raise ValueError(f"analyses.{name} has no ALL entry (other object types start from it)")
            for otype, spec in types.items():
                aid = f"{name}_{otype}"
                spec = spec or {}
                self.objects[aid] = {
                    "name": name,
                    "type": otype,
                    "source": None if otype == "ALL" else f"{name}_ALL",
                    "start": _start_object(name, otype, spec.get("seurat_obj"), config),
                    "subset_info": [s for s in _as_list(spec.get("subset_info")) if s and s.get("col")],
                }
                self._build_units(aid, spec)

    # -- unit builders -------------------------------------------------------
    def _build_units(self, aid, spec):
        add = lambda kind, units: self.units.__setitem__((kind, aid), _unique(units))

        sc = []
        for e in _as_list(spec.get("diff_exp_info")):
            for meta in _as_list(e.get("meta_col")):
                for ct in _as_list(e.get("celltype_col")):
                    for grp in _as_list(e.get("group_by")) or [None]:
                        uid = f"{meta}__{ct}" + (f"__by_{grp}" if grp else "")
                        sc.append({
                            "id": _safe(uid), "condition_col": meta, "celltype_col": ct, "group_by": grp,
                            "condition_levels": _as_list(e.get("meta_comparison"))
                            or _as_list(e.get("condition_levels")) or None,
                            "test_use": e.get("test_use", "wilcox"), "min_cells": e.get("min_cells", 3),
                            "latent_vars": _as_list(e.get("latent_vars")) or None,
                            "examine_genes": _as_list(e.get("examine_genes")),
                        })
        add("sc", sc)

        pb = []
        for e in _as_list(spec.get("pseudobulk_info")):
            sample_cols = _as_list(e.get("sample_col")) or ["Sample_ID"]
            for cond in _as_list(e.get("group_by")):
                for ct in _as_list(e.get("celltype_col")):
                    pb.append({
                        "id": _safe(f"{cond}__{ct}"), "condition_col": cond, "celltype_col": ct,
                        "sample_col": sample_cols[0], "covariates": _as_list(e.get("meta_col")) or None,
                        "condition_levels": _as_list(e.get("condition_levels")) or None,
                        "method": e.get("method", "edgeR"), "min_cells": e.get("min_cells", 10),
                        "min_samples": e.get("min_samples", 3),
                    })
        add("pseudobulk", pb)

        cs = []
        for e in _as_list(spec.get("clone_size_info")):
            for ct in _as_list(e.get("celltype_col")):
                levels = _as_list(e.get("clone_levels"))
                cs.append({
                    "id": _safe(f"{e.get('clone_col', 'Clone_size')}__{'_vs_'.join(levels[::-1])}__{ct}"),
                    "clone_col": e.get("clone_col", "Clone_size"), "clone_levels": levels,
                    "condition_col": e["condition_col"], "conditions": _as_list(e.get("conditions")) or None,
                    "celltype_col": ct, "sample_col": e.get("sample_col", "Sample_ID"),
                    "method": e.get("method", "edgeR"), "min_cells": e.get("min_cells", 10),
                    "min_donors": e.get("min_donors", 3),
                })
        add("clone_size", cs)

        de_all = [(k, u["id"]) for k in DE_KINDS for u in self.units[(k, aid)]]
        fg = []
        for e in _as_list(spec.get("fgsea_info")):
            kinds = _as_list(e.get("on")) or list(DE_KINDS)
            for kind, did in de_all:
                if kind in kinds:
                    for coll in _as_list(e.get("collections")) or ["hallmark"]:
                        fg.append({"id": f"{kind}__{did}__{_safe(coll)}", "de_kind": kind, "de_id": did,
                                   "collection": coll})
        add("fgsea", fg)

        en = []
        for e in _as_list(spec.get("enrichment_info")):
            kinds = _as_list(e.get("on")) or list(DE_KINDS)
            for kind, did in de_all:
                if kind in kinds:
                    en.append({"id": f"{kind}__{did}__GO{e.get('ont', 'BP')}", "de_kind": kind, "de_id": did,
                               "ont": e.get("ont", "BP"), "methods": _as_list(e.get("methods")) or ["ora", "gsea"]})
        add("enrichment", en)

        comp = []
        for e in _as_list(spec.get("composition_info")):
            for ct in _as_list(e.get("celltype_col")):
                comp.append({
                    "id": _safe(f"{e['group_by']}__{ct}"), "group_col": e["group_by"], "celltype_col": ct,
                    "sample_col": e.get("sample_col", "Sample_ID"),
                    "methods": _as_list(e.get("method")) or ["sccomp", "propeller"],
                    "remove_outliers": e.get("remove_outliers", True),
                    "group_relevel": e.get("group_relevel"), "group_col_orig": e.get("group_col_orig"),
                    "colors": _as_list(e.get("colors")) or None,
                    "group_levels": _as_list(e.get("group_levels")) or None,
                })
        add("composition", comp)

        add("coupling", [dict(e, id=_safe(e["name"])) for e in _as_list(spec.get("coupling_info"))])
        add("trajectory", [dict(e, id=_safe(e.get("name", e.get("celltype_col", "trajectory"))))
                           for e in _as_list(spec.get("trajectory_info"))])
        add("slingshot", slingshot_units(aid, spec.get("slingshot_info"), self.config.get("slingshot") or {}))

    # -- lookups used by the rules ---------------------------------------------
    def ids(self):
        """Every analysis id (``MAIN_ANALYSIS_ALL``, ...)."""
        return list(self.objects)

    def object_path(self, aid):
        """The subset object of one analysis."""
        return self.P.result("analysis", "subset_object", aid, "objects", f"{aid}__Seurat.qs2")

    def source_object(self, aid, annotated):
        """What ``subset_object`` starts from.

        ALL: the annotated object, or with ``seurat_obj: epitope_editdist<N>``
        the repertoire module's epitope object at that edit distance (TCR
        cells with <chain>_Epitope.* columns). Other types: the analysis' ALL
        object.
        """
        o = self.objects[aid]
        if o["source"] is not None:
            return self.object_path(o["source"])
        if o["start"] is None:
            return annotated
        return self.P.result("repertoire", "epitope_annotate", f"editdist{o['start']}", "objects", "epitope_seurat.qs2")

    def unit(self, kind, aid, uid):
        """One unit by kind, analysis id and unit id."""
        for u in self.units.get((kind, aid), []):
            if u["id"] == uid:
                return u
        raise KeyError(f"No {kind} unit {uid} in analysis {aid}")

    def each(self, kind):
        """``(analysis id, unit)`` for every unit of a kind."""
        return [(aid, u) for (k, aid), us in self.units.items() if k == kind for u in us]

    def de_dir(self, kind, aid, uid):
        """The results folder of one DE unit (comparison/cell-type layout inside)."""
        return self.P.result("analysis", f"de_{kind}", aid, uid, "results")

    def de_combined(self, kind, aid, uid):
        """The combined table of one DE unit (every comparison and cell type)."""
        return self.P.result("analysis", f"de_{kind}", aid, uid, "tables", "de_results_combined.tsv")

    # -- visualization ------------------------------------------------------------
    def de_views(self):
        """``(analysis id, '<kind>__<unit id>')`` for every DE unit (volcano, heatmap)."""
        return [(aid, f"{kind}__{u['id']}") for kind in DE_KINDS for aid, u in self.each(kind)]

    def de_view(self, aid, view):
        """``(kind, unit)`` of a ``<kind>__<unit id>`` view."""
        kind, uid = view.split("__", 1)
        return kind, self.unit(kind, aid, uid)

    def chord_views(self):
        """DE views drawn as chord diagrams: clone-size DE, and single-cell DE split by a group_by column."""
        return [(aid, v) for aid, v in self.de_views()
                if v.startswith("clone_size__") or (v.startswith("sc__") and self.de_view(aid, v)[1]["group_by"])]

    def genelist_views(self):
        """``(analysis id, sc unit id)`` of single-cell DE units with examine_genes."""
        return [(aid, u["id"]) for aid, u in self.each("sc") if u["examine_genes"]]
