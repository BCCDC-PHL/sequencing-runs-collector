"""
Run metrics from Illumina InterOp files, read with the `interop` library.
"""

from typing import Any, Collection

import interop

from sequencing_runs_collector.util import to_float, to_int

summary_field_translation = {
    'ReadNumber': 'read_number',
    'IsIndex': 'is_index',
    'Cluster Count': 'cluster_count',
    'Cluster Count Pf': 'cluster_count_passed_filter',
    'Density': 'cluster_density',
    'Density Pf': 'cluster_density_passed_filter',
    'Error Rate': 'error_rate',
    'First Cycle Intensity': 'first_cycle_intensity',
    '% Aligned': 'percent_aligned',
    '% >= Q30': 'q30_percent',
    '% Occupied': 'percent_occupied',
    'Projected Yield G': 'projected_yield_gigabases',
    'Reads': 'num_reads',
    'Reads Pf': 'num_reads_passed_filter',
    'Yield G': 'yield_gigabases',
}

summary_int_fields = set([
    'cluster_count',
    'cluster_count_passed_filter',
    'num_reads',
    'num_reads_passed_filter',
])

summary_float_fields = set([
    'error_rate',
    'first_cycle_intensity',
    'percent_aligned',
    'q30_percent',
    'percent_occupied',
    'projected_yield_gigabases',
    'yield_gigabases',
])

index_summary_field_translation = {
    'Lane': 'lane',
    'Tile': 'tile',
    'Barcode': 'barcode',
    'Cluster Count': 'cluster_count',
    'Fraction Mapped': 'fraction_mapped',
    'Id': 'barcode_id',
    'Index1': 'index_1',
    'Index2': 'index_2',
    'Project Name': 'project_name',
    'Sample Id': 'sample_id',
    'SampleID': 'sample_id',
    '% Demux': 'percent_demux',
}

index_summary_int_fields = set([
    'cluster_count',
    'barcode_id',
    'lane',
    'tile',
])


# InterOp gives the 'IsIndex' field as a character code: 89 is 'Y', 78 is 'N'.
IS_INDEX = {89: True, 78: False}


def _translate_rows(
    table: Any,
    field_translation: dict[str, str],
    int_fields: Collection[str],
    float_fields: Collection[str] = (),
) -> list[dict[str, Any]]:
    """
    Convert a table from the `interop` library to a list of dictionaries, keeping only
    the fields in `field_translation`. Floats are rounded to 4 decimal places.
    """
    rows = []
    for values in table.tolist():
        row: dict[str, Any] = {}
        for original_field, value in zip(table.dtype.names, values):
            field = field_translation.get(original_field)
            if field is None:
                continue
            if field in int_fields:
                value = to_int(value)
            elif field in float_fields:
                value = to_float(value)
                value = round(value, 4) if value is not None else None
            row[field] = value
        rows.append(row)

    return rows


def summary_nonindex(run_dir_path: str) -> dict[str, Any]:
    """
    Collect summary data for non-index reads.

    :param run_dir_path: Path to the top-level run directory
    :type run_dir_path: str
    :return: Summary over all non-index reads, or an empty dictionary if there's no data.
    :rtype: dict[str, Any]
    """
    rows = _translate_rows(interop.summary(run_dir_path, 'NonIndex'), summary_field_translation, summary_int_fields, summary_float_fields)
    return rows[-1] if rows else {}


def summary_lane(run_dir_path: str) -> list[dict[str, Any]]:
    """
    Collect summary lane data from the run directory.

    :param run_dir_path: Path to the top-level run directory
    :type run_dir_path: str
    :return: One record per read and lane. Cluster densities are in thousands per square mm.
    :rtype: list[dict[str, Any]]
    """
    rows = _translate_rows(interop.summary(run_dir_path, 'Lane'), summary_field_translation, summary_int_fields)
    for row in rows:
        row['is_index'] = IS_INDEX.get(row['is_index'], row['is_index'])
        for field in ('cluster_density', 'cluster_density_passed_filter'):
            row[field] = row[field] / 1000

    return rows


def summary_read(run_dir_path: str) -> list[dict[str, Any]]:
    """
    Collect summary read data from the run directory.
    Note: not currently called by any other function.

    :param run_dir_path: Path to the top-level run directory
    :type run_dir_path: str
    :return: One record per read
    :rtype: list[dict[str, Any]]
    """
    rows = _translate_rows(interop.summary(run_dir_path, 'Read'), summary_field_translation, summary_int_fields)
    for row in rows:
        row['is_index'] = IS_INDEX.get(row['is_index'], row['is_index'])

    return rows


def index_summary_barcode(run_dir_path: str) -> list[dict[str, Any]]:
    """
    Collect index summary barcode data from the run directory.
    Note: not currently called by any other function.

    :param run_dir_path: Path to the top-level run directory
    :type run_dir_path: str
    :return: One record per barcode
    :rtype: list[dict[str, Any]]
    """
    return _translate_rows(interop.index_summary(run_dir_path, 'Barcode'), index_summary_field_translation, index_summary_int_fields)


def indexing(run_dir_path: str) -> list[dict[str, Any]]:
    """
    Collect indexing data from the run directory.
    Note: not currently called by any other function.

    :param run_dir_path: Path to the top-level run directory
    :type run_dir_path: str
    :return: Indexing data, with one record per tile and barcode
    :rtype: list[dict[str, Any]]
    """
    return _translate_rows(interop.indexing(run_dir_path), index_summary_field_translation, index_summary_int_fields)
