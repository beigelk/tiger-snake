metadata_main = ''
metadata_supp = ''
metadata_rename = ''
project_metadata_file = ''

args = commandArgs(trailingOnly = TRUE)

nargs = 4
if (length(args) == nargs) {
    metadata_main = args[1]
    metadata_supp = args[2]
    metadata_rename = args[3]
    project_metadata_file = args[4]
} else if (length(args) != nargs) {
    stop(paste(nargs, ' REQUIRED,', length(args), 'SUPPLIED'), call. = FALSE)
}

# Utility
library(tidyverse)
library(mgsub)
library(xlsx)

# ------------------------------------

clin_meta = read.xlsx2(file = metadata_main, sheetIndex = 1)

rename_tbl = read.table(
  file = metadata_rename,
  sep = ',',
  header = TRUE
)

# Manually fixing some of the metadata and subject IDs
clin_meta_edit = clin_meta %>%
  mutate(
    clin.ID = mgsub(pattern = c('-', '_', ' '), replacement = c('', '', ''), VCFS.ID)
  ) %>%
  mutate(
    previous.ID = case_when(
      grepl("^[[:digit:]]+", clin.ID) ~ paste0('C', clin.ID), 
      .default = clin.ID
    )
  ) %>%
  left_join(
    rename_tbl,
    by = join_by("previous.ID" == "previous")
  ) %>%
  mutate(
    updated.ID = ifelse(is.na(new), previous.ID, new)
  ) %>%
  mutate(Problem.List = gsub("\\\n", "", Problem.List)) %>%
  mutate(Problem.List = gsub("\\\t", "", Problem.List)) %>%
  dplyr::select(-c('new'))
# -----------------------------------------------------------------------------

# Set up metadata table
# -----------------------------------------------------------------------------
metadata = read.table(metadata_supp, sep = ',') %>%
  t() %>%
  as.data.frame() %>%
  dplyr::rename(id = V1) %>%
  separate(col = 'id', into = c('ID', 'Group'), sep = '_')

metadata_filt = metadata %>%
  filter(ID %in% clin_meta_edit$updated.ID) %>%
  remove_rownames()
# -----------------------------------------------------------------------------

# Names of the actual h5 files
h5.files = list.files('../data/gex/')

# just the actual file ID
h5.names = unlist(lapply(h5.files, function(i) gsub('_filtered_feature_bc_matrix.h5', '', i, perl = TRUE)))

# Removing unnecessary metadata from the file ID
sample.names = unlist(lapply(h5.names, function(i) gsub('_Ch22.*', '', i, perl = TRUE)))

# Remove underscores to match other metadata conventions
sample.ids = unlist(lapply(sample.names, function(i) gsub('_', '', i, perl = TRUE)))

all_ids = data.frame(
  h5.file = h5.files,
  h5.name = h5.names,
  sample.name = sample.names,
  sample.id = sample.ids
)

# Harmonizing and cleaning up metadata IDs
project_metadata = clin_meta_edit %>%
  left_join(all_ids, by = join_by(updated.ID == sample.id)) %>%
  left_join(metadata_filt, by = join_by(updated.ID == ID)) %>%
  # Filter to keep only samples that should be included ()
  filter(Include == 'y') %>%
  tibble() %>%
  mutate_all(na_if, "")

# Write out metadata table
write.table(
  project_metadata,
  file = project_metadata_file,
  sep = '\t',
  quote = FALSE,
  row.names = FALSE)
