"""
Parser for Illumina's `RunParameters.xml`. Not currently used by the collector.
"""

import os

from typing import Any, Union

import xmltodict

from sequencing_runs_collector.util import as_list, to_int

IS_INDEXED_READ = {'Y': True, 'N': False}


def parse_run_parameters(run_parameters_path: Union[str, os.PathLike]) -> dict[str, Any]:
    """
    Parse `RunParameters.xml` from a MiSeq (which lists the reads) or a NextSeq (which
    has the number of completed cycles for each read).

    :param run_parameters_path: Path to the file
    :type run_parameters_path: Union[str, os.PathLike]
    :return: Dictionary with `experiment_name`, and either `reads` or `completed_cycles`. Missing values are None.
    :rtype: dict[str, Any]
    """
    with open(run_parameters_path) as f:
        doc = xmltodict.parse(f.read(), process_namespaces=True)

    run_parameters = doc.get('RunParameters') or {}
    selected_run_parameters: dict[str, Any] = {
        'experiment_name': run_parameters.get('ExperimentName'),
    }
    if 'Reads' in run_parameters:
        selected_run_parameters['reads'] = [
            {
                'number': to_int(read.get('@Number')),
                'num_cycles': to_int(read.get('@NumCycles')),
                'is_indexed_read': IS_INDEXED_READ.get(read.get('@IsIndexedRead')),
            }
            for read in as_list((run_parameters['Reads'] or {}).get('RunInfoRead'))
        ]
    elif 'CompletedCycles' in run_parameters:
        completed_cycles = run_parameters['CompletedCycles'] or {}
        selected_run_parameters['completed_cycles'] = {
            'read_1': to_int(completed_cycles.get('Read1')),
            'index_1': to_int(completed_cycles.get('Index1')),
            'index_2': to_int(completed_cycles.get('Index2')),
            'read_2': to_int(completed_cycles.get('Read2')),
        }

    return selected_run_parameters
