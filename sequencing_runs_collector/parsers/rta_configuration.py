"""
Parser for the MiSeq's `RTAConfiguration.xml`. Not currently used by the collector.
"""

import os

from typing import Optional, Union

import xmltodict


def parse_rta_configuration(rta_config_path: Union[str, os.PathLike]) -> dict[str, Optional[str]]:
    """
    Parse `RTAConfiguration.xml`.

    :param rta_config_path: Path to the file
    :type rta_config_path: Union[str, os.PathLike]
    :return: Dictionary with `samplesheet_filename`, which is None if it's not in the file.
    :rtype: dict[str, Optional[str]]
    """
    with open(rta_config_path) as f:
        doc = xmltodict.parse(f.read(), process_namespaces=True)

    return {'samplesheet_filename': (doc.get('RTAConfiguration') or {}).get('SampleSheetFileName')}
