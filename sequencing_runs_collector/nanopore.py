"""
Reading data from Oxford Nanopore run directories: GridION and PromethION (P2 Solo).
"""

import glob
import json
import logging
import os
import re

from pathlib import Path
from typing import Any, Optional, Union

# e.g. 20261204_0956_X4_FBG77531_ca158779
GRIDION_RUN_ID_REGEX = "\\d{8}_\\d{4}_X[1-5]_[A-Z0-9]+_[a-z0-9]{8}"
# e.g. 20260828_1544_P2S_00020-A_PAU96455_44eda675 (P2 Solo; position is P2S_<serial>-<A|B>)
PROMETHION_RUN_ID_REGEX = "\\d{8}_\\d{4}_P2S_\\d{5}-[A-Z0-9]+_[A-Z0-9]+_[a-z0-9]{8}"

# Samplesheets split into parts (sample_sheet_..._part_01.csv) aren't canonical.
# Backups are named *.csv.bak, so they don't match the glob in the first place.
_SAMPLESHEET_PART_REGEX = re.compile(r'_part_\d+\.csv$')


def _find_single_file(run_dir: Union[str, os.PathLike], pattern: str, exclude: Optional[re.Pattern] = None) -> Optional[Path]:
    """
    Find the one file in the top level of a run directory matching a glob pattern.

    :param run_dir: Run directory
    :param pattern: Glob pattern, relative to the run directory
    :param exclude: Optional regex; matching filenames are ignored
    :return: Path to the file, or None if there isn't exactly one match.
    :rtype: Optional[Path]
    """
    paths = sorted(glob.glob(os.path.join(glob.escape(str(run_dir)), pattern)))
    if exclude is not None:
        paths = [p for p in paths if not exclude.search(os.path.basename(p))]
    if len(paths) == 1:
        return Path(paths[0])
    if len(paths) > 1:
        logging.error({
            'event_type': 'multiple_files_found',
            'run_dir': str(run_dir),
            'pattern': pattern,
            'files': [os.path.basename(p) for p in paths],
        })
    return None


def find_fastq_output_dir(run_dir: Path) -> Optional[Path]:
    """
    Find the directory of basecalled, passed-filter FASTQ files.

    :param run_dir: Run directory
    :type run_dir: Path
    :return: Path to `fastq_pass`, or None if not found.
    :rtype: Optional[Path]
    """
    fastq_pass_dir = Path(os.path.join(run_dir, 'fastq_pass'))
    if os.path.isdir(fastq_pass_dir):
        return fastq_pass_dir
    return None


def find_samplesheet(run_dir: Path, instrument_type: Optional[str] = None) -> Optional[Path]:
    """
    Find the canonical samplesheet for a run: the single `sample_sheet*.csv` file
    that isn't a `_part_NN.csv` split.

    :param run_dir: Run directory
    :type run_dir: Path
    :param instrument_type: Not used
    :type instrument_type: Optional[str]
    :return: Path to the samplesheet, or None if there isn't exactly one.
    :rtype: Optional[Path]
    """
    return _find_single_file(run_dir, 'sample_sheet*.csv', exclude=_SAMPLESHEET_PART_REGEX)


def find_report_json(run_dir: Path, instrument_type: Optional[str] = None) -> Optional[Path]:
    """
    Find the MinKNOW run report (`report_*.json`).

    :param run_dir: Run directory
    :type run_dir: Path
    :param instrument_type: Not used
    :type instrument_type: Optional[str]
    :return: Path to the report, or None if there isn't exactly one.
    :rtype: Optional[Path]
    """
    return _find_single_file(run_dir, 'report_*.json')


def find_final_summary(run_dir: Path) -> Optional[Path]:
    """
    Find the MinKNOW final summary (`final_summary_*.txt`).

    :param run_dir: Run directory
    :type run_dir: Path
    :return: Path to the final summary, or None if there isn't exactly one.
    :rtype: Optional[Path]
    """
    return _find_single_file(run_dir, 'final_summary_*.txt')


def parse_report_json(report_json_path: Path) -> Optional[dict[str, Any]]:
    """
    Load the MinKNOW run report.

    :param report_json_path: Path to `report_*.json`
    :type report_json_path: Path
    :return: The report, or None if it can't be read.
    :rtype: Optional[dict[str, Any]]
    """
    try:
        with open(report_json_path, 'r') as f:
            return json.load(f)
    except (OSError, ValueError) as e:
        logging.error({
            'event_type': 'invalid_report_json',
            'report_json_path': str(report_json_path),
            'error': str(e),
        })
        return None


def find_library_fastq_dir(fastq_dir: Path, alias: Optional[str], barcode: Optional[str]) -> Optional[Path]:
    """
    Find the per-library FASTQ subdirectory. MinKNOW names it after the samplesheet
    alias when one is given, otherwise after the barcode.

    :param fastq_dir: The `fastq_pass` (or `fastq_fail`) directory
    :type fastq_dir: Path
    :param alias: Samplesheet alias
    :param barcode: Samplesheet barcode, e.g. `barcode01`
    :return: Path to the subdirectory, or None if neither exists.
    :rtype: Optional[Path]
    """
    for name in (alias, barcode):
        if name:
            candidate = Path(os.path.join(fastq_dir, name))
            if os.path.isdir(candidate):
                return candidate
    return None


def find_sequencing_summary(run_dir: Path, final_summary: Optional[dict[str, Any]] = None) -> Optional[Path]:
    """
    Find the MinKNOW per-read sequencing summary. Uses the filename recorded in the
    final summary if there is one, otherwise `sequencing_summary_*.txt`.

    :param run_dir: Run directory
    :type run_dir: Path
    :param final_summary: Parsed final summary
    :type final_summary: Optional[dict[str, Any]]
    :return: Path to the sequencing summary, or None if not found.
    :rtype: Optional[Path]
    """
    filename = (final_summary or {}).get('sequencing_summary_file')
    if filename:
        path = Path(os.path.join(run_dir, os.path.basename(filename)))
        if os.path.isfile(path):
            return path
    return _find_single_file(run_dir, 'sequencing_summary_*.txt')


def _n50(length_counts: dict[int, int]) -> Optional[int]:
    """
    :param length_counts: Read length -> number of reads with that length
    :return: The length L such that reads of length >= L hold at least half the bases.
    """
    total_bases = sum(length * count for length, count in length_counts.items())
    if total_bases == 0:
        return None
    running = 0
    for length in sorted(length_counts, reverse=True):
        running += length * length_counts[length]
        if running * 2 >= total_bases:
            return length
    return None


def summarize_reads_by_barcode(sequencing_summary_path: Path, barcodes: Optional[set[str]] = None) -> Optional[dict[str, dict[str, Any]]]:
    """
    Summarize reads per barcode from a MinKNOW sequencing summary, in one streaming pass.
    The file has one row per read and can be many GB, so only running totals and a
    read-length histogram (for N50) are kept.

    :param sequencing_summary_path: Path to `sequencing_summary_*.txt`
    :type sequencing_summary_path: Path
    :param barcodes: If given, only these barcodes (e.g. `barcode01`) are summarized.
    :type barcodes: Optional[set[str]]
    :return: Barcode -> stats with keys [num_reads_passed_filter, num_reads_failed_filter,
             num_bases_passed_filter, num_bases_failed_filter, read_n50_passed_filter,
             mean_read_qscore_passed_filter], or None if the file can't be read.
    :rtype: Optional[dict[str, dict[str, Any]]]
    """
    required_columns = ['barcode_arrangement', 'passes_filtering', 'sequence_length_template', 'mean_qscore_template']
    totals: dict[str, dict[str, Any]] = {}
    num_malformed_lines = 0
    try:
        with open(sequencing_summary_path, 'r') as f:
            header = f.readline().rstrip('\n').split('\t')
            missing = [c for c in required_columns if c not in header]
            if missing:
                logging.error({
                    'event_type': 'sequencing_summary_missing_columns',
                    'sequencing_summary_path': str(sequencing_summary_path),
                    'missing_columns': missing,
                })
                return None
            barcode_idx, pass_idx, length_idx, qscore_idx = (header.index(c) for c in required_columns)
            max_idx = max(barcode_idx, pass_idx, length_idx, qscore_idx)
            for line in f:
                fields = line.rstrip('\n').split('\t')
                if len(fields) <= max_idx:
                    num_malformed_lines += 1
                    continue
                barcode = fields[barcode_idx]
                if barcodes is not None and barcode not in barcodes:
                    continue
                try:
                    length = int(fields[length_idx])
                    passed = fields[pass_idx].upper() == 'TRUE'
                    qscore = float(fields[qscore_idx]) if passed else 0.0
                except ValueError:
                    num_malformed_lines += 1
                    continue
                t = totals.get(barcode)
                if t is None:
                    t = totals[barcode] = {'reads_pass': 0, 'reads_fail': 0, 'bases_pass': 0, 'bases_fail': 0,
                                           'qscore_sum_pass': 0.0, 'lengths_pass': {}}
                if passed:
                    t['reads_pass'] += 1
                    t['bases_pass'] += length
                    t['qscore_sum_pass'] += qscore
                    t['lengths_pass'][length] = t['lengths_pass'].get(length, 0) + 1
                else:
                    t['reads_fail'] += 1
                    t['bases_fail'] += length
    except OSError as e:
        logging.error({
            'event_type': 'sequencing_summary_unreadable',
            'sequencing_summary_path': str(sequencing_summary_path),
            'error': str(e),
        })
        return None

    if num_malformed_lines:
        logging.warning({
            'event_type': 'sequencing_summary_malformed_lines',
            'sequencing_summary_path': str(sequencing_summary_path),
            'num_malformed_lines': num_malformed_lines,
        })

    summary = {}
    for barcode, t in totals.items():
        summary[barcode] = {
            'num_reads_passed_filter': t['reads_pass'],
            'num_reads_failed_filter': t['reads_fail'],
            'num_bases_passed_filter': t['bases_pass'],
            'num_bases_failed_filter': t['bases_fail'],
            'read_n50_passed_filter': _n50(t['lengths_pass']),
            'mean_read_qscore_passed_filter': t['qscore_sum_pass'] / t['reads_pass'] if t['reads_pass'] else None,
        }
    return summary
