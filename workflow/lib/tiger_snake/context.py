"""One object holding a run's samples and analyses, shared by the Snakefile and every targets.py.

Reading the metadata sheets happens once per config; ``context()`` hands back
the same object to every caller.
"""

from tiger_snake.samples import build_samples, usable

_CACHE = {}


class RunContext:
    """Samples, analyses and the shared paths of one run.

    Args:
        config: Snakemake config dict (already validated).
        paths: ``snake_core.paths.ProjectPaths`` for the run.
    """

    def __init__(self, config, paths):
        self.config = config
        self.P = paths
        self.samples = build_samples(config)
        self.usable = usable(self.samples)
        self.tcr = any(info["tcr"] for d in self.samples for info in self.samples[d].values()
                       if info["status"] == "run")
        self.sample_table = paths.result("setup", "samplesheet", "sample_metadata.tsv")
        self.merged_object = paths.result("integrate", "merge_seurat", "objects", "merged_seurat.qs2")
        self.integrated_object = paths.result("integrate", "harmonize_seurat", "objects", "harmonized_seurat.qs2")
        self.annotated_object = paths.result("annotate", "annotate_object", "objects", "annotated_seurat.qs2")
        self._analyses = None

    @property
    def analyses(self):
        """The ``Analyses`` built from ``config['analyses']`` (made on first use)."""
        if self._analyses is None:
            from tiger_snake.analyses import Analyses

            self._analyses = Analyses(self.config, self.P)
        return self._analyses

    def h5(self, dataset, sample):
        """The h5 file make_seurat reads: the staged copy or link (setup.stage) or the original."""
        if self.config.get("setup", {}).get("stage", "symlink") == "none":
            return self.samples[dataset][sample]["h5"]
        return self.P.result("setup", "stage_inputs", dataset, f"{sample}_filtered_feature_bc_matrix.h5")

    def tcr_samples(self):
        """``(dataset, sample)`` pairs that run and have a TCR contig file."""
        return [(d, s) for d, s in self.usable if self.samples[d][s]["tcr"]]


def context(config, paths):
    """Return the ``RunContext`` for this config, building it on first use."""
    key = id(config)
    if key not in _CACHE:
        _CACHE[key] = RunContext(config, paths)
    return _CACHE[key]
