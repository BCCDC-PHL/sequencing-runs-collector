#!/usr/bin/env python

import argparse
import datetime
import glob
import json
import logging
import os
import time
import traceback

import sequencing_runs_collector.budget_tracker as budget_tracker
import sequencing_runs_collector.config
import sequencing_runs_collector.core as core

DEFAULT_SCAN_INTERVAL_SECONDS = 3600

LOG_FORMAT = '{"timestamp": "%(asctime)s.%(msecs)03d", "level": "%(levelname)s", "module": "%(module)s", "function_name": "%(funcName)s", "line_num": %(lineno)d, "message": %(message)s}'


def load_config_or_keep_previous(config_path, previous_config, log_level=logging.INFO):
    """
    Load the config file. If it can't be loaded (missing, unreadable, invalid JSON),
    log an error and keep using the last valid config.

    :param config_path: Path to config file
    :type config_path: str
    :param previous_config: Last successfully-loaded config
    :type previous_config: dict[str, object]
    :param log_level: Level to log successful loads at
    :type log_level: int
    :return: Config
    :rtype: dict[str, object]
    """
    try:
        config = sequencing_runs_collector.config.load_config(config_path)
        logging.log(log_level, json.dumps({
            "event_type": "config_loaded",
            "config_file": os.path.abspath(config_path)
        }))
        return config
    except (OSError, ValueError) as e:
        # json.JSONDecodeError is a subclass of ValueError
        logging.error(json.dumps({
            "event_type": "load_config_failed",
            "config_file": os.path.abspath(config_path),
            "error": str(e),
        }))
        return previous_config


def get_existing_run_output_ids(output_directory):
    """
    Get the IDs of runs that already have output written.

    :param output_directory: Top-level output directory
    :type output_directory: str
    :return: Set of sequencing run IDs
    :rtype: set[str]
    """
    existing_run_output_dirs = glob.glob(os.path.join(str(output_directory), '*', '*'))
    return set(os.path.basename(d) for d in existing_run_output_dirs if os.path.isdir(d))


def export_budget_tracker(config, num_runs_collected, last_export_state):
    """
    Update the budget tracker site's data after a scan, if it's configured and
    there are new runs or config changes since the last successful export.
    A failure is logged, and tried again after the next scan.

    :param config: Application config
    :type config: dict[str, object]
    :param num_runs_collected: Number of runs collected by the scan
    :type num_runs_collected: int
    :param last_export_state: Return value of the previous call (None at first)
    :type last_export_state: Optional[str]
    :return: State of the last successful export, or None if one is still needed
    :rtype: Optional[str]
    """
    state = budget_tracker.export_state(config)
    if state is None or (state == last_export_state and num_runs_collected == 0):
        return state
    try:
        budget_tracker.export(config)
        return state
    except Exception as e:
        logging.error(json.dumps({"event_type": "budget_tracker_export_failed", "error": repr(e), "traceback": traceback.format_exc()}))
        return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('-c', '--config', required=True)
    parser.add_argument('--log-level')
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
    quit_when_safe = False
    scan_interval = DEFAULT_SCAN_INTERVAL_SECONDS
    last_export_state = None

    while True:
        if quit_when_safe:
            exit(0)
        try:
            config = load_config_or_keep_previous(args.config, config)
            if 'output_directory' not in config:
                logging.error(json.dumps({
                    "event_type": "no_valid_config",
                    "config_file": os.path.abspath(args.config),
                    "detail": "No valid config with 'output_directory' has been loaded; skipping scan.",
                }))
            else:
                scan_start_timestamp = datetime.datetime.now()
                num_runs_collected = 0
                existing_run_output_ids = get_existing_run_output_ids(config['output_directory'])

                for run in core.scan(config):
                    if quit_when_safe:
                        exit(0)
                    if run is None:
                        continue
                    if run['run_id'] in existing_run_output_ids:
                        logging.debug(json.dumps({'event_type': 'skipped_existing_run', 'run': run}))
                        continue

                    config = load_config_or_keep_previous(args.config, config, log_level=logging.DEBUG)
                    # Errors from a single run are logged inside and never stop the scan.
                    if core.collect_and_write_run(config, run):
                        num_runs_collected += 1

                scan_complete_timestamp = datetime.datetime.now()
                scan_duration_seconds = (scan_complete_timestamp - scan_start_timestamp).total_seconds()
                logging.info(json.dumps({"event_type": "scan_complete", "scan_duration_seconds": scan_duration_seconds}))

                last_export_state = export_budget_tracker(config, num_runs_collected, last_export_state)

            if quit_when_safe:
                exit(0)

            if "scan_interval_seconds" in config:
                try:
                    scan_interval = float(str(config['scan_interval_seconds']))
                except ValueError as e:
                    scan_interval = DEFAULT_SCAN_INTERVAL_SECONDS
            time.sleep(scan_interval)
        except KeyboardInterrupt as e:
            logging.info(json.dumps({"event_type": "quit_when_safe_enabled"}))
            quit_when_safe = True
        except Exception as e:
            # Something went wrong outside of collecting an individual run
            # (e.g. a run parent dir became unreadable). Log it and try again
            # on the next scan rather than exiting the daemon.
            logging.error(json.dumps({"event_type": "scan_failed", "error": str(e), "traceback": traceback.format_exc()}))
            try:
                time.sleep(scan_interval)
            except KeyboardInterrupt:
                quit_when_safe = True


if __name__ == '__main__':
    main()
