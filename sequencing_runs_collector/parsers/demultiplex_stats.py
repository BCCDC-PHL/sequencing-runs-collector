"""
Parser for BCL Convert's `Demultiplex_Stats.csv`. Not currently used by the collector.
"""

import csv
import os

from typing import Any, Union

from sequencing_runs_collector.util import to_float, to_int

FIELD_TRANSLATION = {
    'SampleID': 'library_id',
    'Index': 'index',
    '# Reads': 'num_reads',
    '# Perfect Index Reads': 'num_perfect_index_reads',
    '# One Mismatch Index Reads': 'num_one_mismatch_index_reads',
    '# of >= Q30 Bases (PF)': 'num_bases_above_q30',
    'Mean Quality Score (PF)': 'mean_quality_score',
}
INT_FIELDS = [
    'num_reads',
    'num_perfect_index_reads',
    'num_one_mismatch_index_reads',
    'num_bases_above_q30',
]
FLOAT_FIELDS = [
    'mean_quality_score',
]


def parse_demultiplex_stats(demultiplex_stats_path: Union[str, os.PathLike]) -> list[dict[str, Any]]:
    """
    Parse `Demultiplex_Stats.csv`.

    :param demultiplex_stats_path: Path to the file
    :type demultiplex_stats_path: Union[str, os.PathLike]
    :return: One record per row. Values that aren't numbers, where one is expected, are None.
    :rtype: list[dict[str, Any]]
    """
    demultiplex_stats = []
    with open(demultiplex_stats_path, 'r', newline='') as f:
        for row in csv.DictReader(f):
            record: dict[str, Any] = {v: row[k] for k, v in FIELD_TRANSLATION.items()}
            for field in INT_FIELDS:
                record[field] = to_int(record[field])
            for field in FLOAT_FIELDS:
                record[field] = to_float(record[field])
            demultiplex_stats.append(record)

    return demultiplex_stats
