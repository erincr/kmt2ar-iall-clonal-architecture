# Copy this file to config.R and fill in the locations on your machine.
# Every script sources config.R; run scripts from the repository root (paper_code/).

# Folder with the AALL15P1 (infant) Adaptive exports and clinical files.
# Must contain "AALL15P1 Sorted/" (Clone ID - Dx, EOI, Relapse); data_prep/cache_infant_data.r
# writes the cache to <DIR_15P1>/cache/.
DIR_15P1 <- "/path/to/COG AALL15P1 infant ALL Adaptive data - to share"

# Folder with the AALL0232/AALL0331 (non-infant) cache and metadata.
DIR_0232 <- "/path/to/AALL0232 and AALL0331 Adaptive data to share"

# AALL15P1 clonality report listing trackable sequences (persistence plots).
PATH_TRACKABLE <- "/path/to/AALL15P1_clonality.csv"

# Python executable with the `tabpfn` package installed (Fig. 2C, Fig. S6).
TABPFN_PYTHON <- "/path/to/python"

# Optional font file for the persistence plots; NULL uses the default font.
FONT_FILE <- NULL
