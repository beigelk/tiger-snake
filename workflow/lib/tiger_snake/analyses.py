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
        TCR: {...}

Each ``{analysis}`` wildcard is ``<name>_<type>`` (``MAIN_ANALYSIS_ALL``).
Each unit has an ``id`` that is the ``{unit}`` wildcard of its rule, made from
its columns (``Condition__Monaco_celltype_level_1``) so paths are readable.
"""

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
