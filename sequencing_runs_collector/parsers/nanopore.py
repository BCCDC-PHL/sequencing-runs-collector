"""
Parsers for the files that MinKNOW writes to an Oxford Nanopore run directory.
"""

import datetime
import os
import re

from typing import Any, Optional, Union

from sequencing_runs_collector.util import to_float, to_int


def _parse_minknow_timestamp(timestamp: Optional[str]) -> Optional[datetime.datetime]:
    """
    Parse a MinKNOW timestamp like `2024-01-02T03:04:05.123456789Z`.

    MinKNOW reports nanosecond precision, which `datetime.fromisoformat` can't handle,
    so fractional seconds are truncated to microseconds.

    :param timestamp: Timestamp string
    :type timestamp: Optional[str]
    :return: Timezone-aware datetime, or None if it can't be parsed.
    :rtype: Optional[datetime.datetime]
    """
    if not timestamp:
        return None
    ts = timestamp.strip()
    if ts.endswith('Z'):
        ts = ts[:-1] + '+00:00'
    match = re.match(r'^(.*?\d{2}:\d{2}:\d{2})(?:\.(\d+))?(.*)$', ts)
    if match:
        base, fraction, tz = match.groups()
        ts = base + ('.' + fraction[:6].ljust(6, '0') if fraction else '') + tz
    try:
        return datetime.datetime.fromisoformat(ts)
    except ValueError:
        return None


def parse_final_summary(final_summary_path: Union[str, os.PathLike]) -> dict[str, Any]:
    """
    Parse `final_summary_*.txt`, which has one `key=value` pair per line. Some keys are
    renamed to match the names used elsewhere.

    :param final_summary_path: Path to the final summary
    :type final_summary_path: Union[str, os.PathLike]
    :return: Final summary. Expected values that are missing or invalid are None.
    :rtype: dict[str, Any]
    """
    int_fields = [
        'fast5_files_in_final_dest',
        'fast5_files_in_fallback',
        'fastq_files_in_final_dest',
        'fastq_files_in_fallback',
    ]
    bool_fields = [
        'basecalling_enabled',
    ]
    datetime_fields = [
        'started',
        'acquisition_stopped',
        'processing_stopped',
    ]
    final_summary: dict[str, Any] = {}
    with open(final_summary_path, 'r') as f:
        for line in f:
            if '=' not in line:
                continue
            k, v = line.strip().split('=', 1)
            final_summary[k] = v
        for field in int_fields:
            try:
                final_summary[field] = int(final_summary[field])
            except (KeyError, ValueError):
                final_summary[field] = None

        for field in bool_fields:
            try:
                # bool("False") is True, so compare the string explicitly.
                final_summary[field] = final_summary[field].strip().lower() in ('true', '1', 'yes')
            except (KeyError, ValueError):
                final_summary[field] = None

        for field in datetime_fields:
            try:
                final_summary[field] = str(datetime.datetime.fromisoformat(final_summary[field]))
            except (KeyError, ValueError):
                final_summary[field] = None

        # Adjust a few field names to better match our db schema
        field_translation = {
            'instrument': 'instrument_id',
            'started': 'timestamp_acquisition_started',
            'acquisition_stopped': 'timestamp_acquisition_stopped',
            'processing_stopped': 'timestamp_processing_stopped',
            'protocol': 'protocol_id',
            'flow_cell_id': 'flowcell_id',
            'position': 'instrument_position',
            'protocol_group_id': 'experiment_name',
        }

        for original_field, translated_field in field_translation.items():
            final_summary[translated_field] = final_summary.pop(original_field, None)

    return final_summary


def _timestamp_str(timestamp: Optional[str]) -> Optional[str]:
    """
    :return: The timestamp in ISO 8601 format, with a space instead of the `T`, or None if it can't be parsed.
    """
    parsed = _parse_minknow_timestamp(timestamp)
    return str(parsed) if parsed is not None else None


def _percent(numerator: Optional[int], denominator: Optional[int]) -> Optional[float]:
    """
    :return: Percentage, or None if either value is missing or the denominator is 0.
    """
    if numerator is None or not denominator:
        return None
    return numerator / denominator * 100


# Counts in an acquisition's `yield_summary`. The report is protobuf-generated JSON,
# which omits fields whose value is zero (an acquisition that produced no reads has
# `"yield_summary": {}`), so a missing count is read as 0.
_YIELD_COUNT_FIELDS = [
    'read_count',
    'basecalled_pass_read_count',
    'basecalled_fail_read_count',
    'basecalled_skipped_read_count',
    'basecalled_pass_bases',
    'basecalled_fail_bases',
]


def _yield_counts(acquisition: dict) -> Optional[dict]:
    """
    :return: The yield counts for an acquisition, or None if it has no yield summary at all.
    """
    yield_summary = acquisition.get('acquisition_run_info', {}).get('yield_summary')
    if not isinstance(yield_summary, dict):
        return None
    return {field: to_int(yield_summary.get(field, 0)) for field in _YIELD_COUNT_FIELDS}


def collect_run_info_from_run_report(run_report: dict) -> dict[str, Any]:
    """
    Collect run-level info from a MinKNOW run report.

    :param run_report: Parsed `report_*.json`
    :type run_report: dict
    :return: Run info. Missing values are None.
    :rtype: dict[str, Any]
    """
    protocol_run_info = run_report.get('protocol_run_info', {}) or {}
    flow_cell = protocol_run_info.get('flow_cell', {}) or {}
    device = protocol_run_info.get('device', {}) or {}
    user_info = protocol_run_info.get('user_info', {}) or {}
    software_versions = protocol_run_info.get('software_versions', {}) or {}

    return {
        'flowcell_id': flow_cell.get('flow_cell_id') or flow_cell.get('user_specified_flow_cell_id') or None,
        'flowcell_product_code': flow_cell.get('product_code') or flow_cell.get('user_specified_product_code') or None,
        'flowcell_channel_count': to_int(flow_cell.get('channel_count')),
        'device_type': device.get('device_type'),
        'protocol_id': protocol_run_info.get('protocol_id'),
        'protocol_run_id': protocol_run_info.get('run_id'),
        'sequencing_kit': (user_info.get('kit_info', {}) or {}).get('sequencing_kit'),
        'minknow_version': (software_versions.get('minknow', {}) or {}).get('full'),
        'timestamp_protocol_started': _timestamp_str(protocol_run_info.get('start_time')),
        'timestamp_protocol_ended': _timestamp_str(protocol_run_info.get('end_time')),
    }


def collect_run_yield_from_run_report(parsed_report: dict) -> dict[str, Any]:
    """
    Total the yield over all acquisitions in a run report.

    :param parsed_report: Parsed `report_*.json`
    :type parsed_report: dict
    :return: Run yield. Values are None if no acquisition had a yield summary.
    :rtype: dict[str, Any]
    """
    run_yield: dict[str, Any] = {
        'num_reads_total': None,
        'num_reads_passed_filter': None,
        'yield_bases': None,
        'yield_gigabases': None,
    }
    for acquisition in parsed_report.get('acquisitions', []) or []:
        counts = _yield_counts(acquisition)
        if counts is None:
            continue
        for run_field, count_field in (('num_reads_total', 'read_count'),
                                       ('num_reads_passed_filter', 'basecalled_pass_read_count'),
                                       ('yield_bases', 'basecalled_pass_bases')):
            if counts[count_field] is not None:
                run_yield[run_field] = (run_yield[run_field] or 0) + counts[count_field]

    if run_yield['yield_bases'] is not None:
        run_yield['yield_gigabases'] = run_yield['yield_bases'] / 1000000000
    return run_yield


def collect_acquisition_runs_from_run_report(run_report: dict) -> list[dict[str, Any]]:
    """
    Collect one record per acquisition in a run report. A run usually has a short
    platform-QC acquisition followed by the sequencing acquisition(s); `purpose`
    tells them apart.

    :param run_report: Parsed `report_*.json`
    :type run_report: dict
    :return: Acquisition records. Missing values are None.
    :rtype: list[dict[str, Any]]
    """
    acquisitions = []
    for acquisition in run_report.get('acquisitions', []) or []:
        info = acquisition.get('acquisition_run_info', {}) or {}
        config_summary = info.get('config_summary', {}) or {}
        counts = _yield_counts(acquisition) or {}

        num_bases_passed = counts.get('basecalled_pass_bases')
        num_bases_failed = counts.get('basecalled_fail_bases')
        num_bases_total = None
        if num_bases_passed is not None and num_bases_failed is not None:
            num_bases_total = num_bases_passed + num_bases_failed

        acquisitions.append({
            'acquisition_run_id': info.get('run_id'),
            'purpose': config_summary.get('purpose'),
            'state': info.get('state'),
            'stop_reason': info.get('stop_reason'),
            'timestamp_acquisition_started': _timestamp_str(info.get('start_time')),
            'timestamp_acquisition_ended': _timestamp_str(info.get('end_time')),
            'num_reads_total': counts.get('read_count'),
            'num_reads_passed_filter': counts.get('basecalled_pass_read_count'),
            'num_reads_failed_filter': counts.get('basecalled_fail_read_count'),
            'num_reads_skipped': counts.get('basecalled_skipped_read_count'),
            'percent_reads_passed_filter': _percent(counts.get('basecalled_pass_read_count'), counts.get('read_count')),
            'num_bases_total': num_bases_total,
            'num_bases_passed_filter': num_bases_passed,
            'num_bases_failed_filter': num_bases_failed,
            'percent_bases_passed_filter': _percent(num_bases_passed, num_bases_total),
            'basecalling_enabled': config_summary.get('basecalling_enabled'),
            'basecalling_model_version': config_summary.get('basecalling_model_version'),
            'channel_count': to_int(config_summary.get('channel_count')),
            'sample_rate': to_int(config_summary.get('sample_rate')),
            'events_to_base_ratio': to_float(config_summary.get('events_to_base_ratio')),
        })

    return acquisitions
