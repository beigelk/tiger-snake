"""Python helpers for tiger-snake's Snakefile and modules.

``samples``   finds each dataset's h5 files and TCR contigs and builds the
              sample metadata table (was setup/prepare_metadata.R).
``analyses``  turns the ``analyses`` config block into subsets, comparisons
              and the targets of the analysis and visualization modules.
``context``   one object with both, shared by the Snakefile and targets.py.
"""
