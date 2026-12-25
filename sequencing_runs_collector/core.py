"""
Finding sequencing runs, and collecting and writing the data for each one.
"""

import csv
import logging
import os
import re
import shutil
import datetime

from typing import Any, Iterator, Optional
from pathlib import Path

import sequencing_runs_collector.illumina as illumina
import sequencing_runs_collector.nanopore as nanopore
import sequencing_runs_collector.parsers.nanopore as nanopore_parser
import sequencing_runs_collector.parsers.samplesheet as samplesheet


def get_instrument_info_by_sequencing_run_id(sequencing_run_id: str) -> dict[str, str]:
    """
    Get instrument info by sequencing run ID. The whole ID must match, so renamed copies
    of a run directory (eg. `<sequencing_run_id>_old`) aren't recognized.

    :param sequencing_run_id: Sequencing run ID
    :type sequencing_run_id: str
    :return: Instrument info. Keys: [instrument_type, instrument_model], and instrument_id for Illumina
             instruments. The type and model are `UNKNOWN` if the ID isn't recognized.
    :rtype: dict[str, str]
    """
    instrument = {}
    if re.fullmatch(illumina.MISEQ_RUN_ID_REGEX, sequencing_run_id):
        instrument['instrument_type'] = "ILLUMINA"
        instrument['instrument_model'] = "MISEQ"
        instrument['instrument_id'] = sequencing_run_id.split('_')[1]
    elif re.fullmatch(illumina.NEXTSEQ_RUN_ID_REGEX, sequencing_run_id):
        instrument['instrument_type'] = "ILLUMINA"
        instrument['instrument_model'] = "NEXTSEQ"
        instrument['instrument_id'] = sequencing_run_id.split('_')[1]
    elif re.fullmatch(illumina.MISEQ_I100_RUN_ID_REGEX, sequencing_run_id):
        instrument['instrument_type'] = "ILLUMINA"
        instrument['instrument_model'] = "MISEQ_I100"
        instrument['instrument_id'] = sequencing_run_id.split('_')[1]
    elif re.fullmatch(nanopore.GRIDION_RUN_ID_REGEX, sequencing_run_id):
        instrument['instrument_type'] = "NANOPORE"
        instrument['instrument_model'] = "GRIDION"
    elif re.fullmatch(nanopore.PROMETHION_RUN_ID_REGEX, sequencing_run_id):
        instrument['instrument_type'] = "NANOPORE"
        instrument['instrument_model'] = "PROMETHION"
    else:
        instrument['instrument_type'] = "UNKNOWN"
        instrument['instrument_model'] = "UNKNOWN"

    return instrument


def run_id_to_date(run_id: str) -> Optional[str]:
    """
    Generate an ISO8601-formatted date from the run ID.

    :param run_id: Sequencing run ID
    :type run_id: str
    :return: ISO8601-formatted date, or None if the ID doesn't start with a 6 or 8-digit date.
    :rtype: Optional[str]
    """
    run_date = None
    run_id_date_component = run_id.split('_')[0]
    if len(run_id_date_component) == 6:
        six_digit_date = run_id.split('_')[0]
        two_digit_year = six_digit_date[0:2]
        four_digit_year = "20" + two_digit_year
        two_digit_month = six_digit_date[2:4]
        two_digit_day = six_digit_date[4:6]
        run_date = '-'.join([four_digit_year, two_digit_month, two_digit_day])
    elif len(run_id_date_component) == 8:
        eight_digit_date = run_id.split('_')[0]
        four_digit_year = eight_digit_date[0:4]
        two_digit_month = eight_digit_date[4:6]
        two_digit_day = eight_digit_date[6:8]
        run_date = '-'.join([four_digit_year, two_digit_month, two_digit_day])

    return run_date


def find_runs(config: dict[str, Any]) -> Iterator[dict[str, Any]]:
    """
    Find all sequencing runs under all of the `run_parent_dirs` from the config.
    Runs are found by matching sub-directory names against the run ID regexes for each supported
    instrument model (see `get_instrument_info_by_sequencing_run_id`). Only directories containing
    an `upload_complete.json` file are returned. Parent directories that don't exist or can't be
    read are logged, and skipped.

    :param config: Application config.
    :type config: dict[str, Any]
    :return: Run info. Keys: [run_id, instrument_type, instrument_model, run_dir]
    :rtype: Iterator[dict[str, Any]]
    """
    for run_parent_dir in config.get('run_parent_dirs') or []:
        # It may not exist yet, eg. next year's archive directory.
        if not run_parent_dir or not os.path.exists(run_parent_dir):
            logging.info({"event_type": "run_parent_dir_not_found", "directory": run_parent_dir})
            continue
        try:
            with os.scandir(run_parent_dir) as it:
                subdirs = sorted(it, key=lambda entry: entry.name)
        except OSError as e:
            # Carry on with the others.
            logging.error({"event_type": "run_parent_dir_unreadable", "directory": run_parent_dir, "error": str(e)})
            continue

        for subdir in subdirs:
            run_id = subdir.name
            instrument = get_instrument_info_by_sequencing_run_id(run_id)
            if instrument['instrument_model'] == "UNKNOWN":
                logging.debug({'event_type': 'sequencing_run_skipped', 'directory': subdir.path})
                continue
            if subdir.is_dir() and os.path.exists(os.path.join(subdir.path, "upload_complete.json")):
                logging.debug({"event_type": "sequencing_run_found", "sequencing_run_id": run_id})
                yield {
                    "run_id": run_id,
                    "instrument_type": instrument['instrument_type'],
                    "instrument_model": instrument['instrument_model'],
                    "run_dir": subdir.path,
                }


def scan(config: dict[str, Any]) -> Iterator[dict[str, Any]]:
    """
    Find all existing runs, and log how many there are.

    :param config: Application config.
    :type config: dict[str, Any]
    :return: Run info for each run, as returned by `find_runs`
    :rtype: Iterator[dict[str, Any]]
    """
    logging.info({"event_type": "scan_start"})

    logging.debug({"event_type": "find_runs_start"})
    num_runs_found = 0
    for run in find_runs(config):
        num_runs_found += 1
        yield run

    logging.info({"event_type": "find_and_store_runs_complete", "num_runs_found": num_runs_found})


def collect_illumina_run(config: dict[str, Any], run: dict[str, Any]) -> dict[str, Any]:
    """
    Collect data for an Illumina sequencing run.

    :param config: Application config.
    :type config: dict[str, Any]
    :param run: Run directory. Keys: [run_id, run_dir]
    :type run: dict[str, Any]
    :return: Sequencing run data. Keys: [sequencing_run_id, flowcell_id, run_date, instrument_id, reads, clusters, yield, demultiplexings]
    :rtype: dict[str, Any]
    """

    run_dir = run['run_dir']
    run_id = os.path.basename(run_dir.rstrip('/'))
    flowcell_id = run_id.split('_')[-1]
    instrument = get_instrument_info_by_sequencing_run_id(run_id)
    
    sequencing_run: dict[str, Any] = {
        'sequencing_run_id': run_id,
        'flowcell_id': flowcell_id,
    }

    run_date = run_id_to_date(run_id)
    sequencing_run['run_date'] = run_date
    sequencing_run['instrument_id'] = instrument.get('instrument_id')

    
    # InterOp parsing depends on the illumina-interop library supporting the
    # instrument's InterOp format. If it can't be read, still collect the
    # rest of the run (libraries, FASTQ stats) and leave run metrics blank.
    try:
        interop_summary = illumina.get_illumina_interop_summary(run_dir)
        sequencing_run.update(interop_summary)
    except Exception as e:
        logging.error({
            'event_type': 'interop_summary_failed',
            'sequencing_run_id': run_id,
            'run_dir': run_dir,
            'error': str(e),
        })
    runinfo = illumina.get_runinfo(run_dir)
    sequencing_run.update(runinfo)

    demultiplexing_output_dirs = illumina.find_demultiplexing_output_dirs(run_dir, instrument['instrument_model'])

    sequencing_run['demultiplexings'] = []
    for demultiplexing_output_dir in demultiplexing_output_dirs:
        demultiplexing: dict[str, Any] = {
            'demultiplexing_id': None,
            'demultiplexing_num': None,
            'samplesheet_path': None,
            'fastq_dir_path': None,
            'timestamp_demultiplexing_started': None,
            'sequenced_libraries': [],
        }
        demultiplexing_num = illumina.get_demultiplexing_num(run_id, demultiplexing_output_dir, instrument['instrument_model'])
        demultiplexing['demultiplexing_num'] = demultiplexing_num
        demultiplexing_id = '-'.join([run_id, "DEMUX", str(demultiplexing_num)])
        demultiplexing['demultiplexing_id'] = demultiplexing_id
        demultiplexing_start_timestamp = illumina.get_demultiplexing_start_timestamp(run_id, Path(demultiplexing_output_dir), instrument['instrument_model'])
        demultiplexing['timestamp_demultiplexing_started'] = demultiplexing_start_timestamp
        samplesheet_path = illumina.find_samplesheet(demultiplexing_output_dir, instrument['instrument_model'])
        if samplesheet_path is not None:
            samplesheet_path_relative = os.path.relpath(samplesheet_path, run_dir)
        else:
            samplesheet_path_relative = None
        demultiplexing['samplesheet_path'] = samplesheet_path_relative
        fastq_dir = illumina.find_fastq_output_dir(demultiplexing_output_dir, instrument['instrument_model'])
        demultiplexing['fastq_dir_path'] = os.path.relpath(fastq_dir, run_dir) if fastq_dir is not None else None

        if samplesheet_path is not None:
            parsed_samplesheet = samplesheet.parse_samplesheet(samplesheet_path, instrument['instrument_type'], instrument['instrument_model'])
            if instrument['instrument_model'].upper() == "MISEQ":
                sequencing_run['experiment_name'] = parsed_samplesheet.get('header', {}).get('experiment_name', None)
            elif instrument['instrument_model'].upper() in ("NEXTSEQ", "MISEQ_I100"):
                sequencing_run['experiment_name'] = parsed_samplesheet.get('header', {}).get('run_name', None)

            collect_fastq_stats = config.get('collect_fastq_stats', False)
            num_fastq_stats_collection_processes = config.get('num_fastq_stats_collection_processes', 1)
            sequenced_libraries = illumina.get_sequenced_libraries_from_samplesheet(parsed_samplesheet, instrument['instrument_model'], demultiplexing_output_dir, config.get('project_id_translation', {}), collect_fastq_stats, num_fastq_stats_collection_processes)
            demultiplexing['sequenced_libraries'] = sequenced_libraries

        sequencing_run['demultiplexings'].append(demultiplexing)

    if not any(d['sequenced_libraries'] for d in sequencing_run['demultiplexings']):
        # The run won't be collected again, so make this visible.
        logging.warning({
            'event_type': 'no_libraries_collected',
            'sequencing_run_id': run_id,
            'num_demultiplexings': len(sequencing_run['demultiplexings']),
        })

    return sequencing_run


def collect_nanopore_run(config: dict[str, Any], run: dict[str, Any]) -> dict[str, Any]:
    """
    Collect data for an Oxford Nanopore sequencing run from the standard MinKNOW outputs
    in the run directory: `final_summary_*.txt`, `report_*.json` and the samplesheet.
    A missing or unreadable file is logged, and the fields that come from it are left blank.

    :param config: Application config.
    :type config: dict[str, Any]
    :param run: Run info. Keys: [run_id, instrument_type, instrument_model, run_dir]
    :type run: dict[str, Any]
    :return: Sequencing run data, with `acquisitions` and `sequenced_libraries` lists.
    :rtype: dict[str, Any]
    """
    sequencing_run_id = run['run_id']
    instrument_type = run['instrument_type']
    instrument_model = run['instrument_model']
    run_dir = run['run_dir']

    sequencing_run: dict[str, Any] = {
        'sequencing_run_id': sequencing_run_id,
        'run_date': run_id_to_date(sequencing_run_id),
        'acquisitions': [],
        'sequenced_libraries': [],
    }

    report_json_path = nanopore.find_report_json(run_dir)
    run_report = nanopore.parse_report_json(report_json_path) if report_json_path else None
    if run_report is None:
        logging.error({'event_type': 'failed_to_find_report_json', 'sequencing_run_id': sequencing_run_id, 'run_dir': run_dir})
    else:
        sequencing_run.update(nanopore_parser.collect_run_info_from_run_report(run_report))
        sequencing_run.update(nanopore_parser.collect_run_yield_from_run_report(run_report))
        sequencing_run['acquisitions'] = nanopore_parser.collect_acquisition_runs_from_run_report(run_report)

    # The final summary is written by MinKNOW at the end of the run; prefer its values
    # for the fields it shares with the report (it names the host instrument, e.g. the
    # GridION that a P2 Solo is attached to).
    final_summary = None
    final_summary_path = nanopore.find_final_summary(run_dir)
    if final_summary_path is None:
        logging.error({'event_type': 'failed_to_find_final_summary', 'sequencing_run_id': sequencing_run_id, 'run_dir': run_dir})
    else:
        final_summary = nanopore_parser.parse_final_summary(final_summary_path)
        for field in ('instrument_id', 'instrument_position', 'flowcell_id', 'protocol_id', 'protocol_run_id',
                      'experiment_name', 'basecalling_enabled', 'timestamp_acquisition_started',
                      'timestamp_acquisition_stopped', 'timestamp_processing_stopped'):
            if final_summary.get(field) is not None:
                sequencing_run[field] = final_summary[field]

    if not sequencing_run.get('flowcell_id'):
        # Run IDs end in `_<flowcell_id>_<protocol_run_id_prefix>`.
        sequencing_run['flowcell_id'] = sequencing_run_id.split('_')[-2]

    samplesheet_path = nanopore.find_samplesheet(run_dir)
    if samplesheet_path is None:
        logging.error({'event_type': 'failed_to_find_samplesheet', 'sequencing_run_id': sequencing_run_id, 'run_dir': run_dir})
        return sequencing_run
    sequencing_run['samplesheet_path'] = os.path.relpath(samplesheet_path, run_dir)

    parsed_samplesheet = samplesheet.parse_samplesheet(samplesheet_path, instrument_type, instrument_model)
    if not parsed_samplesheet:
        logging.error({'event_type': 'failed_to_parse_samplesheet', 'sequencing_run_id': sequencing_run_id, 'run_dir': run_dir})
        return sequencing_run

    project_id_translation = config.get('project_id_translation', {})
    fastq_dir = nanopore.find_fastq_output_dir(run_dir)
    for row in parsed_samplesheet:
        if not row.get('library_id'):
            logging.warning({
                'event_type': 'samplesheet_alias_not_split',
                'sequencing_run_id': sequencing_run_id,
                'barcode': row.get('barcode'),
            })
            continue
        library_fastq_dir = None
        if fastq_dir is not None:
            library_fastq_dir = nanopore.find_library_fastq_dir(fastq_dir, row.get('alias'), row.get('barcode'))
        project_id = row.get('project_id')
        sequencing_run['sequenced_libraries'].append({
            'library_id': row['library_id'],
            'project_id_samplesheet': project_id,
            'project_id_translated': project_id_translation.get(project_id, project_id),
            'alias': row.get('alias') or None,
            'barcode': row.get('barcode') or None,
            'fastq_dir_path': os.path.relpath(library_fastq_dir, run_dir) if library_fastq_dir is not None else None,
        })

    # Per-library read stats come from MinKNOW's per-read sequencing summary, which can
    # be many GB, so this follows the same opt-out as Illumina FASTQ stats.
    if config.get('collect_fastq_stats', False) and sequencing_run['sequenced_libraries']:
        sequencing_summary_path = nanopore.find_sequencing_summary(run_dir, final_summary)
        if sequencing_summary_path is None:
            logging.error({'event_type': 'failed_to_find_sequencing_summary', 'sequencing_run_id': sequencing_run_id, 'run_dir': run_dir})
        else:
            barcodes = {lib['barcode'] for lib in sequencing_run['sequenced_libraries'] if lib['barcode']}
            timestamp_start = datetime.datetime.now()
            logging.info({'event_type': 'summarize_sequencing_summary_start', 'sequencing_run_id': sequencing_run_id,
                                     'sequencing_summary_path': str(sequencing_summary_path)})
            read_stats = nanopore.summarize_reads_by_barcode(sequencing_summary_path, barcodes)
            logging.info({'event_type': 'summarize_sequencing_summary_complete', 'sequencing_run_id': sequencing_run_id,
                                     'duration_seconds': (datetime.datetime.now() - timestamp_start).total_seconds()})
            if read_stats is not None:
                for lib in sequencing_run['sequenced_libraries']:
                    # A barcode with no reads at all doesn't appear in the summary.
                    lib.update(read_stats.get(lib['barcode'], {
                        'num_reads_passed_filter': 0, 'num_reads_failed_filter': 0,
                        'num_bases_passed_filter': 0, 'num_bases_failed_filter': 0,
                    }))

    return sequencing_run


def write_collected_illumina_run(collected_run: dict[str, Any], run_output_path: Path) -> None:
    """
    Write a collected Illumina run as CSVs in `run_output_path`: `<run_id>_run_summary.csv`, and
    `<demultiplexing_id>_demultiplexing.csv` and `<demultiplexing_id>_sequenced_libraries.csv` in
    `demultiplexings/<demultiplexing_id>/` for each demultiplexing.

    :param collected_run: Run data, as returned by `collect_illumina_run`
    :type collected_run: dict[str, Any]
    :param run_output_path: Existing directory to write to
    :type run_output_path: Path
    :return: None
    :rtype: None
    """
    sequencing_run_id = collected_run['sequencing_run_id']

    run_summary_output_fieldnames = [
        "sequencing_run_id",
        "flowcell_id",
        "run_date",
        "instrument_id",
        "experiment_name",
        "num_cycles_r1",
        "num_cycles_r2",
        "cluster_count",
        "cluster_count_passed_filter",
        "error_rate",
        "first_cycle_intensity",
        "percent_aligned",
        "q30_percent",
        "projected_yield_gigabases",
        "yield_gigabases",
        "num_reads",
        "num_reads_passed_filter",
        "percent_clusters_passed_filter",
        "cluster_density",
        "cluster_density_passed_filter",
        "percent_occupied",
    ]

    run_summary_output_path = os.path.join(run_output_path, f"{sequencing_run_id}_run_summary.csv")
    with open(run_summary_output_path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=run_summary_output_fieldnames, quoting=csv.QUOTE_MINIMAL, extrasaction='ignore')
        writer.writeheader()
        writer.writerow(collected_run)

    run_demultiplexings_output_path = os.path.join(run_output_path, 'demultiplexings')
    os.makedirs(run_demultiplexings_output_path, exist_ok=True)

    demultiplexing_output_fieldnames = [
        "sequencing_run_id",
        "demultiplexing_id",
        "demultiplexing_num",
        "samplesheet_path",
        "fastq_dir_path",
        "timestamp_demultiplexing_started"
    ]
    sequenced_libraries_output_fieldnames = [
        "sequencing_run_id",
        "demultiplexing_id",
        "library_id",
        "project_id_samplesheet",
        "project_id_translated",
        "index",
        "index2",
        "fastq_filename_r1",
        "fastq_filename_r2",
        "sample_number",
        "q30_percent_r1",
        "q30_percent_last_25_bases_r1",
        "fastq_md5_r1",
        "fastq_file_size_mb_r1",
        "q30_percent_r2",
        "q30_percent_last_25_bases_r2",
        "fastq_md5_r2",
        "fastq_file_size_mb_r2",
        "num_reads",
        "num_bases",
        "q30_percent",
        "q30_percent_last_25_bases",
    ]
    for demultiplexing in collected_run['demultiplexings']:
        demultiplexing['sequencing_run_id'] = sequencing_run_id
        demultiplexing_id = demultiplexing['demultiplexing_id']
        demultiplexing_output_dir = os.path.join(
            run_demultiplexings_output_path,
            demultiplexing_id,
        )
        os.makedirs(demultiplexing_output_dir, exist_ok=True)
        demultiplexing_output_path = os.path.join(
            demultiplexing_output_dir,
            f"{demultiplexing_id}_demultiplexing.csv",
        )
        with open(demultiplexing_output_path, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=demultiplexing_output_fieldnames, quoting=csv.QUOTE_MINIMAL, extrasaction='ignore')
            writer.writeheader()
            writer.writerow(demultiplexing)

        sequenced_libraries_output_path = os.path.join(
            demultiplexing_output_dir,
            f"{demultiplexing_id}_sequenced_libraries.csv"
        )
        with open(sequenced_libraries_output_path, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=sequenced_libraries_output_fieldnames, quoting=csv.QUOTE_MINIMAL, extrasaction='ignore')
            writer.writeheader()
            for sequenced_library in demultiplexing['sequenced_libraries']:
                sequenced_library['sequencing_run_id'] = sequencing_run_id
                sequenced_library['demultiplexing_id'] = demultiplexing_id
                writer.writerow(sequenced_library)

    
def write_collected_nanopore_run(collected_run: dict[str, Any], run_output_path: Path) -> None:
    """
    Write a collected Nanopore run as three CSVs in `run_output_path`:
    `<run_id>_run_summary.csv`, `<run_id>_acquisitions.csv` and
    `<run_id>_sequenced_libraries.csv`.

    :param collected_run: Run data, as returned by `collect_nanopore_run`
    :type collected_run: dict[str, Any]
    :param run_output_path: Existing directory to write to
    :type run_output_path: Path
    :return: None
    :rtype: None
    """
    sequencing_run_id = collected_run['sequencing_run_id']

    run_summary_output_fieldnames = [
        'sequencing_run_id',
        'flowcell_id',
        'flowcell_product_code',
        'flowcell_channel_count',
        'run_date',
        'instrument_id',
        'instrument_position',
        'device_type',
        'experiment_name',
        'protocol_id',
        'protocol_run_id',
        'sequencing_kit',
        'minknow_version',
        'basecalling_enabled',
        'samplesheet_path',
        'timestamp_acquisition_started',
        'timestamp_acquisition_stopped',
        'timestamp_processing_stopped',
        'num_reads_total',
        'num_reads_passed_filter',
        'yield_bases',
        'yield_gigabases',
    ]
    acquisitions_output_fieldnames = [
        'sequencing_run_id',
        'acquisition_run_id',
        'purpose',
        'state',
        'stop_reason',
        'timestamp_acquisition_started',
        'timestamp_acquisition_ended',
        'num_reads_total',
        'num_reads_passed_filter',
        'num_reads_failed_filter',
        'num_reads_skipped',
        'percent_reads_passed_filter',
        'num_bases_total',
        'num_bases_passed_filter',
        'num_bases_failed_filter',
        'percent_bases_passed_filter',
        'basecalling_enabled',
        'basecalling_model_version',
        'channel_count',
        'sample_rate',
        'events_to_base_ratio',
    ]
    sequenced_libraries_output_fieldnames = [
        'sequencing_run_id',
        'library_id',
        'project_id_samplesheet',
        'project_id_translated',
        'alias',
        'barcode',
        'fastq_dir_path',
        'num_reads_passed_filter',
        'num_reads_failed_filter',
        'num_bases_passed_filter',
        'num_bases_failed_filter',
        'read_n50_passed_filter',
        'mean_read_qscore_passed_filter',
    ]

    outputs = [
        (f"{sequencing_run_id}_run_summary.csv", run_summary_output_fieldnames, [collected_run]),
        (f"{sequencing_run_id}_acquisitions.csv", acquisitions_output_fieldnames, collected_run.get('acquisitions', [])),
        (f"{sequencing_run_id}_sequenced_libraries.csv", sequenced_libraries_output_fieldnames, collected_run.get('sequenced_libraries', [])),
    ]
    for filename, fieldnames, rows in outputs:
        with open(os.path.join(run_output_path, filename), 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames, quoting=csv.QUOTE_MINIMAL, extrasaction='ignore')
            writer.writeheader()
            for row in rows:
                writer.writerow({**row, 'sequencing_run_id': sequencing_run_id})


def collect_and_write_run(config: dict[str, Any], run: dict[str, Any], run_output_dir: Optional[str] = None) -> bool:
    """
    Collect a single run and write its output files.

    Output is written to a temporary sibling directory and renamed into place
    once complete, so a failure part-way through never leaves a partial output
    directory behind (which would otherwise cause the run to be skipped as
    'already collected' on every later scan).

    Any exception is logged and swallowed so that one bad run can't stop the
    collector from processing the others.

    :param config: Application config.
    :type config: dict[str, Any]
    :param run: Run info. Keys: [run_id, instrument_type, instrument_model, run_dir]
    :type run: dict[str, Any]
    :param run_output_dir: Exact directory to write this run's output into. If not given,
                           output goes to `<output_directory>/<illumina|nanopore>/<run_id>`,
                           as used by the collector daemon. Either way, an existing non-empty
                           directory is never overwritten.
    :type run_output_dir: Optional[str]
    :return: True if the run was collected and written, False otherwise.
    :rtype: bool
    """
    run_id = run['run_id']
    instrument_type = run['instrument_type']
    if instrument_type == 'ILLUMINA':
        collect, write, subdir = collect_illumina_run, write_collected_illumina_run, 'illumina'
    elif instrument_type == 'NANOPORE':
        collect, write, subdir = collect_nanopore_run, write_collected_nanopore_run, 'nanopore'
    else:
        logging.error({'event_type': 'unsupported_instrument_type', 'sequencing_run_id': run_id, 'instrument_type': instrument_type})
        return False

    if run_output_dir is None:
        run_output_dir = os.path.join(str(config['output_directory']), subdir, str(run_id))
    run_output_dir = os.path.abspath(run_output_dir)
    tmp_output_dir = os.path.join(os.path.dirname(run_output_dir), '.' + os.path.basename(run_output_dir) + '.tmp')

    # Check before collecting, since collection (esp. FASTQ stats) can take a while.
    if os.path.isdir(run_output_dir) and os.listdir(run_output_dir):
        logging.error({
            'event_type': 'output_dir_not_empty',
            'sequencing_run_id': run_id,
            'output_dir': run_output_dir,
        })
        return False

    timestamp_collect_run_start = datetime.datetime.now()
    logging.info({
        'event_type': 'collect_run_start',
        'sequencing_run_id': run_id,
        'run_dir': run['run_dir'],
    })
    try:
        collected_run = collect(config, run)
        if collected_run is None:
            logging.error({'event_type': 'collect_run_returned_none', 'sequencing_run_id': run_id})
            return False

        if os.path.exists(tmp_output_dir):
            shutil.rmtree(tmp_output_dir)
        os.makedirs(tmp_output_dir)
        write(collected_run, Path(tmp_output_dir))
        if os.path.isdir(run_output_dir):
            # Already checked to be empty above; a pre-created empty dir is fine.
            os.rmdir(run_output_dir)
        os.rename(tmp_output_dir, run_output_dir)
    except Exception as e:
        logging.exception({
            'event_type': 'collect_run_failed',
            'sequencing_run_id': run_id,
            'run_dir': run['run_dir'],
            'error': str(e),
        })
        shutil.rmtree(tmp_output_dir, ignore_errors=True)
        return False

    timestamp_collect_run_complete = datetime.datetime.now()
    logging.info({
        'event_type': 'run_data_written',
        'sequencing_run_id': run_id,
        'output_dir': os.path.abspath(run_output_dir),
        'collect_run_duration_seconds': (timestamp_collect_run_complete - timestamp_collect_run_start).total_seconds(),
    })
    return True
