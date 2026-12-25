"""
Reading data from Illumina run directories: MiSeq, NextSeq 2000 and MiSeq i100.
"""

import concurrent.futures
import csv
import datetime
import glob
import gzip
import hashlib
import logging
import multiprocessing
import os
import re
import signal

import pyfastx

from typing import Any, Optional, Union

import sequencing_runs_collector.parsers.interop as interop
import sequencing_runs_collector.parsers.runinfo as runinfo
import sequencing_runs_collector.parsers.samplesheet as samplesheet_parser


MISEQ_RUN_ID_REGEX = "\\d{6}_M\\d{5}_\\d+_\\d{9}-[A-Z0-9]{5}"
NEXTSEQ_RUN_ID_REGEX = "\\d{6}_VH\\d{5}_\\d+_[A-Z0-9]{9}"
# e.g. 20261208_SH01373_0012_ASC2249259-SC3
MISEQ_I100_RUN_ID_REGEX = "\\d{8}_SH\\d{5}_\\d+_[A-Z0-9]+-[A-Z0-9]+"

def get_illumina_interop_summary(run_dir: str) -> dict[str, Any]:
    """
    Get the interop summary for an Illumina run.

    :param run_dir: Run directory
    :type run_dir: str
    :return: Interop summary
    :rtype: dict[str, Any]
    """
    interop_summary = interop.summary_nonindex(os.path.join(run_dir))
    if interop_summary.get('num_reads', None) and interop_summary.get('num_reads_passed_filter', None):
        interop_summary['percent_reads_passed_filter'] = interop_summary['num_reads_passed_filter'] / interop_summary['num_reads'] * 100
    if interop_summary.get('cluster_count', None) and interop_summary.get('cluster_count_passed_filter', None):
        interop_summary['percent_clusters_passed_filter'] = interop_summary['cluster_count_passed_filter'] / interop_summary['cluster_count'] * 100

    summary_lane = interop.summary_lane(os.path.join(run_dir))
    interop_summary['cluster_density'] = None
    interop_summary['cluster_density_passed_filter'] = None
    if len(summary_lane) > 0:
        interop_summary['cluster_density'] = summary_lane[0].get('cluster_density', None)
        interop_summary['cluster_density_passed_filter'] = summary_lane[0].get('cluster_density_passed_filter', None)

    return interop_summary


def find_demultiplexing_output_dirs(run_dir: str, instrument_model: str) -> list[str]:
    """
    Find the output directory of each demultiplexing of a run, oldest first. A run may have been
    demultiplexed more than once.

    :param run_dir: Run directory
    :type run_dir: str
    :param instrument_model: Instrument model ("MISEQ", "NEXTSEQ" or "MISEQ_I100")
    :type instrument_model: str
    :return: Paths to the demultiplexing output directories
    :rtype: list[str]
    """
    demultiplexing_output_dirs: list[str] = []
    if instrument_model in ('NEXTSEQ', 'MISEQ_I100'):
        analysis_dirs = glob.glob(os.path.join(glob.escape(run_dir), 'Analysis', '*'))
        demultiplexing_output_dirs = [d for d in analysis_dirs if os.path.isdir(d)]
    elif instrument_model == 'MISEQ':
        alignment_dirs = glob.glob(os.path.join(glob.escape(run_dir), 'Alignment_*'))
        # The 'new' MiSeq output directory structure outputs
        # to 'Alignment_1', 'Alignment_2', etc.
        if len(alignment_dirs) > 0:
            for alignment_dir in alignment_dirs:
                timestamp_dirs = glob.glob(os.path.join(glob.escape(alignment_dir), '*'))
                for timestamp_dir in timestamp_dirs:
                    if re.match("\\d+_\\d", os.path.basename(timestamp_dir)):
                        demultiplexing_output_dirs.append(timestamp_dir)
        else:
            # The 'old' MiSeq output directory is always 'Data/Intensities/BaseCalls'
            basecalls_dir = os.path.join(run_dir, 'Data', 'Intensities', 'BaseCalls')
            demultiplexing_output_dirs.append(basecalls_dir)

    def sort_key(path: str) -> list[Union[int, str]]:
        """Split a path into text and numbers."""
        # Compare numbers as numbers, so that 10 comes after 9.
        relative_path = os.path.relpath(path, run_dir)
        return [int(part) if part.isdigit() else part for part in re.split(r'(\d+)', relative_path)]

    return sorted(demultiplexing_output_dirs, key=sort_key)


def get_demultiplexing_num(run_id: str, demultiplexing_output_dir: str, instrument_model: str) -> Optional[int]:
    """
    Get the number of a demultiplexing. The first is 1.

    :param run_id: Run ID
    :type run_id: str
    :param demultiplexing_output_dir: Demultiplexing output directory
    :type demultiplexing_output_dir: str
    :param instrument_model: Instrument model ("MISEQ", "NEXTSEQ" or "MISEQ_I100")
    :type instrument_model: str
    :return: Demultiplexing number, or None if it can't be determined.
    :rtype: Optional[int]
    """
    demultiplexing_num = None
    if instrument_model in ('NEXTSEQ', 'MISEQ_I100'):
        demultiplexing_output_dir_basename = os.path.basename(demultiplexing_output_dir)
        try:
            demultiplexing_num = int(demultiplexing_output_dir_basename)
        except ValueError:
            pass
    elif instrument_model == 'MISEQ':
        demultiplexing_output_dir_basename = os.path.basename(demultiplexing_output_dir)
        if demultiplexing_output_dir_basename == 'BaseCalls':
            demultiplexing_num = 1
        else:
            demultiplexing_parent_dir_basename = os.path.basename(os.path.abspath(os.path.join(demultiplexing_output_dir, os.pardir)))
            demultiplexing_parent_dir_basename_split = demultiplexing_parent_dir_basename.split('_')
            if len(demultiplexing_parent_dir_basename_split) > 1:
                demultiplexing_num_str = demultiplexing_parent_dir_basename_split[-1]
                try:
                    demultiplexing_num = int(demultiplexing_num_str)
                except ValueError:
                    pass

    return demultiplexing_num


def _get_first_dragen_start(dragen_events_path: Union[str, os.PathLike]) -> Optional[str]:
    """
    Get the time of the first `DRAGEN START` event from a DRAGEN events CSV (columns: time,label).

    DRAGEN may be started more than once per analysis (e.g. on the i100: once for BCL
    conversion, then again for FASTQC), so the first one marks the start of demultiplexing.

    :param dragen_events_path: Path to the DRAGEN events CSV
    :type dragen_events_path: str
    :return: Timestamp as written in the file (e.g. `2026-12-05 04:14:30`), or None if not found.
    :rtype: Optional[str]
    """
    if not os.path.exists(dragen_events_path):
        return None
    try:
        with open(dragen_events_path, 'r') as f:
            for row in csv.DictReader(f):
                if (row.get('label') or '').strip() == 'DRAGEN START':
                    return (row.get('time') or '').strip() or None
    except (OSError, csv.Error) as e:
        logging.warning({'event_type': 'dragen_events_unreadable', 'path': str(dragen_events_path), 'error': str(e)})
    return None


def get_demultiplexing_start_timestamp(run_id: str, demultiplexing_output_dir: Union[str, os.PathLike], instrument_model: str) -> Optional[str]:
    """
    Get a timestamp for when the demultiplexing was started. Not available for the MiSeq.

    :param run_id: Run ID
    :type run_id: str
    :param demultiplexing_output_dir: Demultiplexing output directory
    :type demultiplexing_output_dir: str
    :param instrument_model: Instrument model ("MISEQ", "NEXTSEQ" or "MISEQ_I100")
    :type instrument_model: str
    :return: Demultiplexing start timestamp
    :rtype: Optional[str]
    """
    demultiplexing_start_timestamp = None
    if instrument_model == 'NEXTSEQ':
        dragen_events_path = os.path.join(demultiplexing_output_dir, 'Data', 'dmx_dragen_events.csv')
        demultiplexing_start_timestamp = _get_first_dragen_start(dragen_events_path)
    elif instrument_model == 'MISEQ_I100':
        dragen_events_path = os.path.join(demultiplexing_output_dir, 'Data', 'logs', 'dragen_events.csv')
        demultiplexing_start_timestamp = _get_first_dragen_start(dragen_events_path)
    elif instrument_model == 'MISEQ':
        pass

    return demultiplexing_start_timestamp


def find_samplesheet(demultiplexing_output_dir: str, instrument_model: str) -> Optional[str]:
    """
    Find the SampleSheet for a demultiplexing output directory.

    :param demultiplexing_output_dir: Demultiplexing output directory
    :type demultiplexing_output_dir: str
    :param instrument_model: Instrument model ("MISEQ", "NEXTSEQ" or "MISEQ_I100")
    :type instrument_model: str
    :return: Path to the SampleSheet, or None if not found.
    :rtype: Optional[str]
    """
    samplesheet_path = None
    if instrument_model == 'MISEQ_I100':
        # i100: Analysis/<n>/inputs/SampleSheet.csv
        # (there's also a copy at the top level of the run dir, but the one under
        # Analysis/<n> is the one used for that demultiplexing)
        expected_samplesheet_path = os.path.join(demultiplexing_output_dir, 'inputs', 'SampleSheet.csv')
        if os.path.exists(expected_samplesheet_path):
            samplesheet_path = expected_samplesheet_path
    elif instrument_model == 'NEXTSEQ':
        samplesheets = sorted(glob.glob(os.path.join(glob.escape(demultiplexing_output_dir), 'Data', 'SampleSheet*.csv')))
        if len(samplesheets) == 0:
            # SampleSheets for research runs aren't always named
            # 'SampleSheet*.csv'. The only other CSVs here are DRAGEN's.
            other_csvs = glob.glob(os.path.join(glob.escape(demultiplexing_output_dir), 'Data', '*.csv'))
            samplesheets = sorted(p for p in other_csvs if 'dragen' not in os.path.basename(p).lower())
        if len(samplesheets) > 0:
            # There should be only one SampleSheet here.
            # We arbitrarily take the first if there are multiple.
            samplesheet_path = samplesheets[0]
    elif instrument_model == 'MISEQ':
        if os.path.exists(os.path.join(demultiplexing_output_dir, 'Alignment')):
            expected_samplesheet_path = os.path.join(demultiplexing_output_dir, 'Alignment', 'SampleSheetUsed.csv')
            if os.path.exists(expected_samplesheet_path):
                samplesheet_path = expected_samplesheet_path
        else:
            expected_samplesheet_path = os.path.join(demultiplexing_output_dir, 'SampleSheetUsed.csv')
            if os.path.exists(expected_samplesheet_path):
                samplesheet_path = expected_samplesheet_path

    return samplesheet_path


def _fastq_is_empty(fastq_path: Union[str, os.PathLike]) -> bool:
    """
    Check whether a (possibly gzipped) FASTQ file contains no data.

    :param fastq_path: Path to FASTQ file
    :type fastq_path: str
    :return: True if the file decompresses to nothing (or only whitespace).
    :rtype: bool
    """
    try:
        opener = gzip.open if str(fastq_path).endswith('.gz') else open
        with opener(fastq_path, 'rb') as f:
            return f.read(1024).strip() == b''
    except Exception:
        # Corrupt/truncated gzip (zlib.error, EOFError, OSError, ...)
        return False


def _ignore_sigint() -> None:
    """
    Set up a FASTQ stats worker process. Ctrl-C is sent to the workers as well as
    the collector, which finishes the current run before it stops, so it still
    needs them.
    """
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def get_fastq_stats(fastq_path: str, library_id: str, read_type: str = "R1") -> dict[str, Any]:
    """
    Get statistics for a FASTQ file.

    :param fastq_path: Path to FASTQ file
    :type fastq_path: str
    :param library_id: Library ID
    :type library_id: str
    :param read_type: "R1" or "R2"
    :type read_type: str
    :return: Dictionary with `library_id`, `read_type` and `fastq_stats`, whose keys end in `_r1` or `_r2`.
             If the file can't be read, all of the stats are None and there's an `error` message.
    :rtype: dict[str, Any]
    """
    suffix = read_type.lower()
    num_reads = 0
    num_bases = 0
    num_bases_over_q30 = 0
    num_bases_last_25 = 0
    num_bases_over_q30_last_25 = 0
    try:
        fq = pyfastx.Fastq(fastq_path, build_index=False)
        for name, seq, qual in fq:
            for q in qual:
                if ord(q) - 33 >= 30:
                    num_bases_over_q30 += 1
            last_25 = qual[-25:]
            num_bases_last_25 += len(last_25)
            for q in last_25:
                if ord(q) - 33 >= 30:
                    num_bases_over_q30_last_25 += 1
            num_reads += 1
            num_bases += len(seq)
        read_error: Optional[Exception] = None
    except Exception as e:
        read_error = e

    if read_error is not None and _fastq_is_empty(fastq_path):
        # pyfastx refuses files with no records, but an empty FASTQ is valid
        # (e.g. a clean negative control): report it as 0 reads.
        read_error = None
        num_reads = num_bases = num_bases_over_q30 = num_bases_last_25 = num_bases_over_q30_last_25 = 0

    if read_error is not None:
        # Truncated/corrupt gzip or malformed records. Don't let one bad file
        # take down the whole run (or the worker pool). This may be running in a
        # worker process, where logging isn't set up, so the caller logs the error.
        return {
            'library_id': library_id,
            'read_type': read_type,
            'error': str(read_error),
            'fastq_stats': {
                'num_reads_' + suffix: None,
                'num_bases_' + suffix: None,
                'q30_percent_' + suffix: None,
                'q30_percent_last_25_bases_' + suffix: None,
                'fastq_md5_' + suffix: None,
                'fastq_file_size_mb_' + suffix: None,
            },
        }

    file_size_bytes = os.path.getsize(fastq_path)
    try:
        file_size_mb = round(file_size_bytes / 1024 / 1024, 4)
    except (ZeroDivisionError, ValueError):
        file_size_mb = None

    file_hash = hashlib.md5()
    with open(fastq_path, "rb") as f:
        while chunk := f.read(8192):
            file_hash.update(chunk)

    try:
        q30_percent = round(num_bases_over_q30 / num_bases * 100, 4)
    except (ZeroDivisionError, ValueError):
        q30_percent = None
    try:
        q30_percent_last_25_bases = round(num_bases_over_q30_last_25 / num_bases_last_25 * 100, 4)
    except (ZeroDivisionError, ValueError):
        q30_percent_last_25_bases = None

    fastq_stats = {
        'num_reads_' + read_type.lower(): num_reads,
        'num_bases_' + read_type.lower(): num_bases,
        'q30_percent_' + read_type.lower(): q30_percent,
        'q30_percent_last_25_bases_' + read_type.lower(): q30_percent_last_25_bases,
        'fastq_md5_' + read_type.lower(): file_hash.hexdigest(),
        'fastq_file_size_mb_' + read_type.lower(): file_size_mb,
    }
    fastq_stats_summary = {
        'library_id': library_id,
        'read_type': read_type,
        'fastq_stats': fastq_stats,
    }

    return fastq_stats_summary


def find_fastq_for_library(fastq_dir: str, library_id: str, read_type: str) -> Optional[str]:
    """
    Find the FASTQ file for a library and read type in a bcl2fastq/BCL Convert output dir.

    Filenames look like `<library_id>_S<n>_L001_R1_001.fastq.gz` (lane is optional).
    We match the full pattern rather than a `<library_id>_*` glob so that a library
    ID that is a prefix of another (e.g. `ABC` vs `ABC_2`) can't pick up the wrong file,
    and so library IDs containing glob characters are handled correctly.

    :param fastq_dir: Directory containing FASTQ files
    :type fastq_dir: str
    :param library_id: Library ID
    :type library_id: str
    :param read_type: "R1" or "R2"
    :type read_type: str
    :return: Path to the FASTQ file, or None if not found.
    :rtype: Optional[str]
    """
    pattern = re.compile(re.escape(library_id) + r'_S\d+_(L\d{3}_)?' + re.escape(read_type) + r'_001\.fastq\.gz$')
    try:
        filenames = sorted(os.listdir(fastq_dir))
    except OSError:
        return None
    for filename in filenames:
        if pattern.match(filename):
            return os.path.join(fastq_dir, filename)

    return None


def find_fastq_output_dir(demultiplexing_output_dir: str, instrument_model: str) -> Optional[str]:
    """
    Find the FASTQ output directory for a demultiplexing output directory.
    :param demultiplexing_output_dir: Demultiplexing output directory
    :type demultiplexing_output_dir: str
    :param instrument_model: Instrument model ("MISEQ", "NEXTSEQ" or "MISEQ_I100")
    :type instrument_model: str
    :return: Path to the FASTQ output directory, or None if not found.
    :rtype: Optional[str]
    """
    
    fastq_dir = None
    if instrument_model == "NEXTSEQ":
        fastq_dir = os.path.join(demultiplexing_output_dir, 'Data', 'fastq')
    elif instrument_model == "MISEQ_I100":
        fastq_dir = os.path.join(demultiplexing_output_dir, 'Data', 'BCLConvert', 'fastq')
    elif instrument_model == "MISEQ":
        if os.path.basename(demultiplexing_output_dir) == "BaseCalls":
            fastq_dir = demultiplexing_output_dir
        else:
            fastq_dir = os.path.join(demultiplexing_output_dir, "Fastq")

    return fastq_dir


def get_sequenced_libraries_from_samplesheet(
    samplesheet: dict[str, Any],
    instrument_model: str,
    demultiplexing_output_dir: str,
    project_id_translation: dict[str, str],
    collect_fastq_stats: bool = False,
    num_fastq_stats_processes: int = 1,
) -> list[dict[str, Any]]:
    """
    Get the sequenced libraries from a samplesheet.
    TODO: Separate out the FASTQ statistics collection more cleanly.

    :param samplesheet: Samplesheet
    :type samplesheet: dict[str, Any]
    :param instrument_model: Instrument model ("MISEQ", "NEXTSEQ" or "MISEQ_I100")
    :type instrument_model: str
    :param demultiplexing_output_dir: Demultiplexing output directory
    :type demultiplexing_output_dir: str
    :param project_id_translation: Project ID translation
    :type project_id_translation: dict[str, str]
    :param collect_fastq_stats: Collect FASTQ statistics
    :type collect_fastq_stats: bool
    :param num_fastq_stats_processes: Number of FASTQ statistics processes
    :type num_fastq_stats_processes: int
    :return: Sequenced libraries. Each library is a dictionary with keys: ['library_id', 'project_id_samplesheet', 'project_id_translated',
                                                                           'index', 'index2', 'fastq_filename_r1', 'fastq_filename_r2', ...]
    :rtype: list[dict[str, Any]]
    """
    sequenced_libraries = samplesheet_parser.samplesheet_to_sequenced_libraries(samplesheet, instrument_model)

    fastq_dir = find_fastq_output_dir(demultiplexing_output_dir, instrument_model)

    libraries_by_library_id = {}
    for library in sequenced_libraries:
        library_id = library['library_id']
        # If we don't have a translation, just use the original project ID for the translated project ID.
        library['project_id_translated'] = project_id_translation.get(library['project_id_samplesheet'], library['project_id_samplesheet']) 
        libraries_by_library_id[library_id] = library

    if fastq_dir is not None and os.path.exists(fastq_dir):
        for library_id in libraries_by_library_id.keys():
            sample_number = None
            fastq_path_r1 = None
            fastq_filename_r1 = None
            fastq_path_r2 = None
            fastq_filename_r2 = None

            fastq_path_r1 = find_fastq_for_library(fastq_dir, library_id, "R1")
            if fastq_path_r1 is not None:
                fastq_filename_r1 = os.path.basename(fastq_path_r1)
                sample_number_match = re.search(r'_S(\d+)_', fastq_filename_r1[len(library_id):])
                if sample_number_match:
                    sample_number = int(sample_number_match.group(1))
                libraries_by_library_id[library_id]['fastq_filename_r1'] = fastq_filename_r1

            fastq_path_r2 = find_fastq_for_library(fastq_dir, library_id, "R2")
            if fastq_path_r2 is not None:
                fastq_filename_r2 = os.path.basename(fastq_path_r2)
                libraries_by_library_id[library_id]['fastq_filename_r2'] = fastq_filename_r2

            libraries_by_library_id[library_id]['sample_number'] = sample_number

    # Collect fastq stats in parallel
    # TODO: This part should be factored out into a separate function.
    if collect_fastq_stats and fastq_dir is not None and os.path.exists(fastq_dir):
        get_fastq_stats_inputs = []
        for library_id, library in libraries_by_library_id.items():
            if 'fastq_filename_r1' in library and library['fastq_filename_r1'] is not None:
                fastq_path_r1 = os.path.join(fastq_dir, library['fastq_filename_r1'])
                if os.path.exists(fastq_path_r1):
                    get_fastq_stats_input = {
                        'fastq_path': fastq_path_r1,
                        'library_id': library_id,
                        'read_type': "R1"
                    }
                    get_fastq_stats_inputs.append(get_fastq_stats_input)
            if 'fastq_filename_r2' in library and library['fastq_filename_r2'] is not None:
                fastq_path_r2 = os.path.join(fastq_dir, library['fastq_filename_r2'])
                if os.path.exists(fastq_path_r2):
                    get_fastq_stats_input = {
                        'fastq_path': fastq_path_r2,
                        'library_id': library_id,
                        'read_type': "R2"
                    }
                    get_fastq_stats_inputs.append(get_fastq_stats_input)

        timestamp_collect_fastq_stats_start = datetime.datetime.now()
        logging.info({
            'event_type': 'collect_fastq_stats_start',
            'fastq_dir': os.path.abspath(fastq_dir),
            'num_fastq_stats_inputs': len(get_fastq_stats_inputs)
        })
        # Pin the start method: Python 3.14 changed the Linux default to
        # 'forkserver', which keeps a socket in a pymp-* dir under $TMPDIR
        # whose cleanup at exit can fail (e.g. on network filesystems).
        # 'spawn' needs no temp dir and behaves the same on every platform.
        mp_context = multiprocessing.get_context('spawn')
        # If a worker is killed (eg. it runs out of memory), this raises BrokenProcessPool.
        # A multiprocessing.Pool would wait forever for its result.
        with concurrent.futures.ProcessPoolExecutor(num_fastq_stats_processes, mp_context, _ignore_sigint) as executor:
            fastq_stats = list(executor.map(
                get_fastq_stats,
                [stats_input['fastq_path'] for stats_input in get_fastq_stats_inputs],
                [stats_input['library_id'] for stats_input in get_fastq_stats_inputs],
                [stats_input['read_type'] for stats_input in get_fastq_stats_inputs],
            ))
        for stats_input, stats in zip(get_fastq_stats_inputs, fastq_stats):
            if 'error' in stats:
                logging.error({
                    'event_type': 'fastq_stats_failed',
                    'fastq_path': stats_input['fastq_path'],
                    'library_id': stats_input['library_id'],
                    'error': stats['error'],
                })
        timestamp_collect_fastq_stats_complete = datetime.datetime.now()
        logging.info({
            'event_type': 'collect_fastq_stats_complete',
            'fastq_dir': os.path.abspath(fastq_dir),
            'fastq_files_stats_collected': len(fastq_stats),
            'collect_fastq_stats_duration_seconds': (timestamp_collect_fastq_stats_complete - timestamp_collect_fastq_stats_start).total_seconds()
        })

        fastq_stats_by_library_id: dict[str, dict[str, Any]] = {}
        for fastq_stat in fastq_stats:
            library_id = fastq_stat['library_id']
            if library_id not in fastq_stats_by_library_id:
                fastq_stats_by_library_id[library_id] = {}
            fastq_stats_by_library_id[library_id].update(fastq_stat.get('fastq_stats', {}).copy())

        for library_id, library_stats in fastq_stats_by_library_id.items():
            num_reads_total = None
            num_bases_total = None
            q30_percent_total = None
            q30_percent_last_25_bases_total = None

            count_keys = ['num_reads_r1', 'num_reads_r2', 'num_bases_r1', 'num_bases_r2']
            if all(library_stats.get(key) is not None for key in count_keys):
                num_reads_total = library_stats['num_reads_r1'] + library_stats['num_reads_r2']
                num_bases_total = library_stats['num_bases_r1'] + library_stats['num_bases_r2']

                q30_keys = ['q30_percent_r1', 'q30_percent_r2', 'q30_percent_last_25_bases_r1', 'q30_percent_last_25_bases_r2']
                if num_bases_total > 0 and all(library_stats.get(key) is not None for key in q30_keys):
                    num_q30_bases_r1 = round(library_stats['num_bases_r1'] * library_stats['q30_percent_r1'] / 100)
                    num_q30_bases_r2 = round(library_stats['num_bases_r2'] * library_stats['q30_percent_r2'] / 100)
                    q30_percent_total = round((num_q30_bases_r1 + num_q30_bases_r2) / num_bases_total * 100, 4)

                    num_bases_last_25_r1 = min(library_stats['num_bases_r1'], library_stats['num_reads_r1'] * 25)
                    num_bases_last_25_r2 = min(library_stats['num_bases_r2'], library_stats['num_reads_r2'] * 25)
                    num_bases_last_25_total = num_bases_last_25_r1 + num_bases_last_25_r2
                    num_q30_bases_last_25_r1 = round(num_bases_last_25_r1 * library_stats['q30_percent_last_25_bases_r1'] / 100)
                    num_q30_bases_last_25_r2 = round(num_bases_last_25_r2 * library_stats['q30_percent_last_25_bases_r2'] / 100)
                    q30_percent_last_25_bases_total = round((num_q30_bases_last_25_r1 + num_q30_bases_last_25_r2) / num_bases_last_25_total * 100, 4)

            fastq_stats_by_library_id[library_id]['num_reads'] = num_reads_total
            fastq_stats_by_library_id[library_id]['num_bases'] = num_bases_total
            fastq_stats_by_library_id[library_id]['q30_percent'] = q30_percent_total
            fastq_stats_by_library_id[library_id]['q30_percent_last_25_bases'] = q30_percent_last_25_bases_total

        for library_id, library in libraries_by_library_id.items():
            if library_id in fastq_stats_by_library_id:
                library.update(fastq_stats_by_library_id[library_id])
                library.pop('num_reads_r1', None)
                library.pop('num_reads_r2', None)
                library.pop('num_bases_r1', None)
                library.pop('num_bases_r2', None)

    sequenced_libraries = list(libraries_by_library_id.values())
            
            
    return sequenced_libraries


def get_runinfo(run_dir: str) -> dict[str, Any]:
    """
    Get run information from the RunInfo.xml file.

    :param run_dir: Run directory
    :type run_dir: str
    :return: Run information. Keys: [num_cycles_r1, num_cycles_r2]
    :rtype: dict[str, Any]
    """
    run_info: dict[str, Any] = {
        'num_cycles_r1': None,
        'num_cycles_r2': None,
    }
    run_id = os.path.basename(run_dir.rstrip('/'))
    runinfo_path = os.path.join(run_dir, 'RunInfo.xml')
    if not os.path.exists(runinfo_path):
        logging.warning({'event_type': 'runinfo_not_found', 'runinfo_path': runinfo_path})
        return run_info

    parsed_runinfo: dict[str, Any] = {}
    if re.fullmatch(MISEQ_RUN_ID_REGEX, run_id):
        parsed_runinfo = runinfo.parse_runinfo_miseq_v1(runinfo_path)
    elif re.fullmatch(NEXTSEQ_RUN_ID_REGEX, run_id) or re.fullmatch(MISEQ_I100_RUN_ID_REGEX, run_id):
        # The i100 RunInfo.xml (Version 7) has the same Reads structure as the NextSeq's,
        # but lists the index reads *before* R1/R2.
        parsed_runinfo = runinfo.parse_runinfo_nextseq_v1(runinfo_path)

    # Read numbers include index reads, so R2 is not always read 4
    # (e.g. read 3 on single-index runs, read 2 on runs with no index reads).
    # Take the first and second non-index reads, in read-number order.
    non_index_reads = [
        read for read in parsed_runinfo.get('reads', [])
        if read.get('is_indexed_read') is False and 'number' in read
    ]
    non_index_reads.sort(key=lambda read: read['number'])
    if len(non_index_reads) > 0:
        run_info['num_cycles_r1'] = non_index_reads[0].get('num_cycles')
    if len(non_index_reads) > 1:
        run_info['num_cycles_r2'] = non_index_reads[1].get('num_cycles')

    return run_info
