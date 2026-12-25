"""
Parser for the MiSeq's `GenerateFASTQRunStatistics.xml`. Not currently used by the collector.
"""

import os

from typing import Any, Union

import xmltodict

from sequencing_runs_collector.util import as_list, to_int


def parse_generate_fastq_run_statistics(generate_fastq_run_statistics_path: Union[str, os.PathLike]) -> dict[str, Any]:
    """
    Parse `GenerateFASTQRunStatistics.xml`.

    :param generate_fastq_run_statistics_path: Path to the file
    :type generate_fastq_run_statistics_path: Union[str, os.PathLike]
    :return: Dictionary with `run_stats` (cluster counts for the run) and `sample_stats`
             (a list of cluster counts for each sample). Missing values are None.
    :rtype: dict[str, Any]
    """
    with open(generate_fastq_run_statistics_path) as f:
        doc = xmltodict.parse(f.read(), process_namespaces=True)

    statistics = doc.get('StatisticsGenerateFASTQ') or {}
    run_stats = statistics.get('RunStats') or {}
    overall_samples = statistics.get('OverallSamples') or {}

    return {
        'run_stats': {
            'num_clusters_raw': to_int(run_stats.get('NumberOfClustersRaw')),
            'num_clusters_passed_filter': to_int(run_stats.get('NumberOfClustersPF')),
            'num_unindexed_clusters': to_int(run_stats.get('NumberOfUnindexedClusters')),
            'num_unindexed_clusters_passed_filter': to_int(run_stats.get('NumberOfUnindexedClustersPF')),
        },
        'sample_stats': [
            {
                'sample_name': sample.get('SampleName'),
                'sample_id': sample.get('SampleID'),
                'num_clusters_raw': to_int(sample.get('NumberOfClustersRaw')),
                'num_clusters_passed_filter': to_int(sample.get('NumberOfClustersPF')),
            }
            for sample in as_list(overall_samples.get('SummarizedSampleStatistics'))
        ],
    }
