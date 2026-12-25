"""
Parsers for Illumina's `RunInfo.xml`.
"""

import logging
import os

from typing import Any, Union

import xmltodict

from sequencing_runs_collector.util import as_list, to_int


def _parse_runinfo(runinfo_path: Union[str, os.PathLike]) -> dict[str, Any]:
    """
    Parse a `RunInfo.xml` file. Its structure is the same for all of the instruments we support.
    Invalid values are logged, and left out.
    """
    try:
        with open(runinfo_path) as f:
            doc = xmltodict.parse(f.read(), process_namespaces=True)
        runinfo_reads = as_list(doc["RunInfo"]["Run"]["Reads"]["Read"])
    except Exception as e:
        logging.error({'event_type': 'invalid_runinfo', 'runinfo_path': str(runinfo_path), 'error': repr(e)})
        return {}

    reads = []
    for runinfo_read in runinfo_reads:
        read: dict[str, Any] = {}
        for field, attribute in (('number', '@Number'), ('num_cycles', '@NumCycles')):
            value = to_int(runinfo_read.get(attribute))
            if value is None:
                logging.error({'event_type': 'invalid_runinfo', 'runinfo_path': str(runinfo_path), 'read': runinfo_read})
            else:
                read[field] = value

        if runinfo_read.get('@IsIndexedRead') == 'Y':
            read['is_indexed_read'] = True
        elif runinfo_read.get('@IsIndexedRead') == 'N':
            read['is_indexed_read'] = False

        reads.append(read)

    return {'reads': reads}


def parse_runinfo_miseq_v1(runinfo_path: Union[str, os.PathLike]) -> dict[str, Any]:
    """
    Parse the RunInfo.xml file for a MiSeq run.

    :param runinfo_path: Path to the RunInfo.xml file
    :type runinfo_path: Union[str, os.PathLike]
    :return: Run information, with a list of `reads`. Empty if the file can't be parsed.
    :rtype: dict[str, Any]
    """
    return _parse_runinfo(runinfo_path)


def parse_runinfo_nextseq_v1(runinfo_path: Union[str, os.PathLike]) -> dict[str, Any]:
    """
    Parse the RunInfo.xml file for a NextSeq or i100 run.

    :param runinfo_path: Path to the RunInfo.xml file
    :type runinfo_path: Union[str, os.PathLike]
    :return: Run information, with a list of `reads`. Empty if the file can't be parsed.
    :rtype: dict[str, Any]
    """
    return _parse_runinfo(runinfo_path)
