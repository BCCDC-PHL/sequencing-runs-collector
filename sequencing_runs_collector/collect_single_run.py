#!/usr/bin/env python

import argparse
import datetime
import json
import logging
import os
import sys

import sequencing_runs_collector.config
import sequencing_runs_collector.core as core
from sequencing_runs_collector.__main__ import LOG_FORMAT

DEFAULT_FASTQ_STATS_PROCESSES = 4


def _json_default(obj):
    if isinstance(obj, (datetime.datetime, datetime.date)):
        return obj.isoformat()
    return str(obj)


def main():
    parser = argparse.ArgumentParser(description="Collect a single sequencing run.")
    parser.add_argument('-c', '--config', help="Config file. Optional: provides output_directory (if --output-dir isn't given), "
                        "the default number of FASTQ stats processes, and project ID translation.")
    parser.add_argument('--log-level')
    parser.add_argument('--dry-run', action='store_true', help="Collect the run and print it as JSON to stdout. Nothing is written.")
    parser.add_argument('--run-dir', required=True)
    parser.add_argument('-o', '--output-dir', help="Write this run's CSVs directly into this directory (created if needed; "
                        "must be empty if it exists). Without it, output goes to <output_directory>/<illumina|nanopore>/<run_id>/ "
                        "from the config, as the collector daemon does.")
    parser.add_argument('--no-fastq-stats', action='store_true',
                        help="Skip per-library FASTQ stats (read/base counts, Q30, md5, file size). "
                        "They're collected by default, which reads every FASTQ in the run.")
    parser.add_argument('--fastq-stats-processes', type=int,
                        help="Number of FASTQ files to process in parallel. Default: the config's "
                        f"num_fastq_stats_collection_processes, or {DEFAULT_FASTQ_STATS_PROCESSES}.")
    args = parser.parse_args()

    try:
        log_level = getattr(logging, args.log_level.upper())
    except AttributeError as e:
        log_level = logging.INFO

    logging.basicConfig(
        format=LOG_FORMAT,
        datefmt='%Y-%m-%dT%H:%M:%S',
        encoding='utf-8',
        level=log_level,
    )
    logging.debug(json.dumps({"event_type": "debug_logging_enabled"}))

    config = {}
    if args.config:
        try:
            config = sequencing_runs_collector.config.load_config(args.config)
            logging.info(json.dumps({"event_type": "config_loaded", "config_file": os.path.abspath(args.config)}))
        except (OSError, ValueError) as e:
            logging.error(json.dumps({"event_type": "load_config_failed", "config_file": os.path.abspath(args.config), "error": str(e)}))
            sys.exit(1)
    elif not (args.dry_run or args.output_dir):
        parser.error("--config is required unless --dry-run or --output-dir is used")

    # Unlike the daemon, single-run collection always collects FASTQ stats unless
    # opted out, regardless of the config's collect_fastq_stats setting.
    config['collect_fastq_stats'] = not args.no_fastq_stats
    if args.fastq_stats_processes is not None:
        if args.fastq_stats_processes < 1:
            parser.error("--fastq-stats-processes must be at least 1")
        config['num_fastq_stats_collection_processes'] = args.fastq_stats_processes
    else:
        config.setdefault('num_fastq_stats_collection_processes', DEFAULT_FASTQ_STATS_PROCESSES)

    if not args.dry_run and not args.output_dir and 'output_directory' not in config:
        logging.error(json.dumps({"event_type": "missing_config_key", "key": "output_directory"}))
        sys.exit(1)

    run_dir = os.path.abspath(args.run_dir)
    run_id = os.path.basename(run_dir.rstrip('/'))
    instrument = core.get_instrument_info_by_sequencing_run_id(run_id)
    if instrument['instrument_model'] == "UNKNOWN":
        logging.error(json.dumps({'event_type': 'failed_to_determine_run_type', 'directory': run_dir}))
        sys.exit(1)
    if not os.path.isdir(run_dir):
        logging.error(json.dumps({'event_type': 'run_dir_not_found', 'directory': run_dir}))
        sys.exit(1)
    if not os.path.exists(os.path.join(run_dir, "upload_complete.json")):
        logging.warning(json.dumps({'event_type': 'upload_complete_json_missing', 'directory': run_dir}))

    run = {
        "run_id": run_id,
        "instrument_type": instrument['instrument_type'],
        "instrument_model": instrument['instrument_model'],
        "run_dir": run_dir,
    }

    if args.dry_run:
        if run['instrument_type'] == 'ILLUMINA':
            collected_run = core.collect_illumina_run(config, run)
        else:
            collected_run = core.collect_nanopore_run(config, run)
        json.dump(collected_run, sys.stdout, indent=2, default=_json_default)
        sys.stdout.write('\n')
        return

    succeeded = core.collect_and_write_run(config, run, run_output_dir=args.output_dir)
    sys.exit(0 if succeeded else 1)


if __name__ == '__main__':
    main()
