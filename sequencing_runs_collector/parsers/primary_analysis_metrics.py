"""
Parser for the NextSeq 2000's `PrimaryAnalysisMetrics.csv`. Not currently used by the collector.
"""

import csv
import os

from typing import Optional, Union

from sequencing_runs_collector.util import to_float

FIELD_TRANSLATION = {
    'Average %Q30': 'average_percent_q30',
    'Total Yield': 'total_yield_gigabases',
    'Total Reads PF': 'total_reads_passed_filter',
    '% Loading Concentration': 'percent_loading_concentration',
}


def parse_primary_analysis_metrics_nextseq_v1(primary_analysis_metrics_path: Union[str, os.PathLike]) -> dict[str, Optional[float]]:
    """
    Parse `PrimaryAnalysisMetrics.csv`.

    :param primary_analysis_metrics_path: Path to the file
    :type primary_analysis_metrics_path: Union[str, os.PathLike]
    :return: The metrics that were found. A value that isn't a number is None.
    :rtype: dict[str, Optional[float]]
    """
    metrics = {}
    with open(primary_analysis_metrics_path, 'r', newline='') as f:
        for row in csv.DictReader(f):
            for field, translated_field in FIELD_TRANSLATION.items():
                # The metric's name may be followed by its units.
                if row['Metric'].startswith(field):
                    # The space is in the file's header.
                    metrics[translated_field] = to_float(row[' Value'])

    return metrics
