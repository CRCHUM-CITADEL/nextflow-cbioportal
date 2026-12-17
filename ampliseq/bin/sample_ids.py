"""Sample name matching shared by bin scripts (fusion-metrics, screening file, phased VCFs)."""

import re


def strip_folder_prefix(folder):
    """Folder name without its leading `<digits>_` (`1000_23BM004967-1-A01-1` -> `23BM004967-1-A01-1`)."""
    return re.sub(r"^\d+_", "", folder)


def sample_keys(sample_id, folder):
    """Uppercased names a sample may be listed under: sample_id, folder, folder without its digits_ prefix."""
    keys = [sample_id]
    if folder:
        keys += [folder, strip_folder_prefix(folder)]
    return {k.strip().upper() for k in keys if k and k.strip()}
