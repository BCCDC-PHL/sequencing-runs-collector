#!/usr/bin/env python
"""
The collector service: scans for sequencing runs that haven't been collected yet
and collects each one, repeatedly, until it's told to stop.
"""

import argparse
import datetime
import glob
import logging
import math
import os
import signal
import sys
import threading
import time

from typing import Any, Optional

import sequencing_runs_collector.budget_tracker as budget_tracker
import sequencing_runs_collector.config
import sequencing_runs_collector.core as core

from sequencing_runs_collector.jsonl_logging import LOG_LEVELS, configure_logging

DEFAULT_SCAN_INTERVAL_SECONDS = 3600.0
MAX_SCAN_INTERVAL_SECONDS = 365 * 24 * 3600.0

REQUIRED_CONFIG_KEYS = ('run_parent_dirs', 'output_directory')


def install_signal_handlers() -> threading.Event:
    """
    Request a graceful shutdown on SIGINT (Ctrl-C) or SIGTERM.

    The first signal sets the returned event, which is checked between runs and
    while waiting for the next scan. The default handlers are then restored, so a
    second signal stops the process immediately.

    :return: Event that is set when a shutdown has been requested.
    :rtype: threading.Event
    """
    stop = threading.Event()

    # Python runs signal handlers in the main thread, in between whatever else it's doing. It may be
    # writing a log entry or holding the lock in `stop`, so logging or setting `stop` in a handler could fail or
    # deadlock. If it's just about to wait, the handler may not run until it's finished waiting.
    # So we have the signal number written to a pipe as soon as it arrives, and act on it in another thread.
    read_fd, write_fd = os.pipe()
    os.set_blocking(write_fd, False)
    signal.set_wakeup_fd(write_fd)

    def restore_default_handlers(signum: int, frame: Any) -> None:
        """Let a second signal stop the process."""
        signal.signal(signal.SIGINT, signal.default_int_handler)
        signal.signal(signal.SIGTERM, signal.SIG_DFL)

    def wait_for_signal() -> None:
        """Request a shutdown when the first signal arrives."""
        signum = os.read(read_fd, 1)[0]
        # Until the default handlers are restored, a second signal would be ignored. That's normally done
        # right away, but not if the main thread is busy or about to wait, so don't hold up the shutdown for it.
        deadline = time.monotonic() + 1
        while signal.getsignal(signum) is restore_default_handlers and time.monotonic() < deadline:
            time.sleep(0.01)
        try:
            logging.info({"event_type": "shutdown_requested", "signal": signal.Signals(signum).name})
        finally:
            stop.set()

    threading.Thread(target=wait_for_signal, daemon=True).start()

    signal.signal(signal.SIGINT, restore_default_handlers)
    signal.signal(signal.SIGTERM, restore_default_handlers)

    return stop


def reload_config(config_path: str, previous: dict[str, Any], log_level: int = logging.INFO) -> dict[str, Any]:
    """
    Reload the config file, so that changes take effect without restarting. If it
    can't be loaded, log an error and keep using the last valid config.

    :param config_path: Path to config file
    :type config_path: str
    :param previous: Last successfully-loaded config
    :type previous: dict[str, Any]
    :param log_level: Level to log successful loads at
    :type log_level: int
    :return: The newly-loaded config, or `previous` if loading failed.
    :rtype: dict[str, Any]
    """
    try:
        config = sequencing_runs_collector.config.load_config(config_path, REQUIRED_CONFIG_KEYS)
    except Exception:
        logging.exception({"event_type": "load_config_failed", "config_file": os.path.abspath(config_path)})
        return previous
    logging.log(log_level, {"event_type": "config_loaded", "config_file": os.path.abspath(config_path)})
    return config


def get_scan_interval_seconds(config: dict[str, Any]) -> float:
    """
    Get the scan interval from the config, falling back to the default if it's
    missing or invalid (not a number, not positive, or too long to wait for).

    :param config: Application config
    :type config: dict[str, Any]
    :return: Number of seconds to wait between scans
    :rtype: float
    """
    configured_interval = config.get('scan_interval_seconds', DEFAULT_SCAN_INTERVAL_SECONDS)
    try:
        scan_interval_seconds = float(configured_interval)
    except (TypeError, ValueError, OverflowError):
        scan_interval_seconds = math.nan

    # Comparisons with NaN are always false.
    if 0 < scan_interval_seconds <= MAX_SCAN_INTERVAL_SECONDS:
        return scan_interval_seconds

    logging.warning({
        "event_type": "invalid_scan_interval",
        "scan_interval_seconds": configured_interval,
        "default_scan_interval_seconds": DEFAULT_SCAN_INTERVAL_SECONDS,
    })
    return DEFAULT_SCAN_INTERVAL_SECONDS


def get_existing_run_output_ids(output_directory: str) -> set[str]:
    """
    Get the IDs of runs that already have output written.

    :param output_directory: Top-level output directory
    :type output_directory: str
    :return: Set of sequencing run IDs
    :rtype: set[str]
    """
    existing_run_output_dirs = glob.glob(os.path.join(glob.escape(str(output_directory)), '*', '*'))
    return set(os.path.basename(d) for d in existing_run_output_dirs if os.path.isdir(d))


def export_budget_tracker(config: dict[str, Any], num_runs_collected: int, last_export_state: Optional[str]) -> Optional[str]:
    """
    Update the budget tracker site's data after a scan, if it's configured and
    there are new runs or config changes since the last successful export.
    A failure is logged, and tried again after the next scan.

    :param config: Application config
    :type config: dict[str, Any]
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
    except Exception:
        logging.exception({"event_type": "budget_tracker_export_failed"})
        return None


def run_scan(config_path: str, config: dict[str, Any], stop: threading.Event) -> tuple[dict[str, Any], int]:
    """
    Run one complete scan, collecting every run that has no output yet. A failure
    while collecting one run is logged, and the scan moves on to the next. Any
    other failure propagates to the caller, and ends the scan.

    :param config_path: Path to the config file, reloaded before each run
    :type config_path: str
    :param config: Application config
    :type config: dict[str, Any]
    :param stop: Event that is set when a shutdown has been requested
    :type stop: threading.Event
    :return: The most recently loaded config, and the number of runs collected
    :rtype: tuple[dict[str, Any], int]
    """
    scan_start_timestamp = datetime.datetime.now()
    num_runs_collected = 0
    existing_run_output_ids = get_existing_run_output_ids(config['output_directory'])

    for run in core.scan(config):
        if stop.is_set():
            logging.info({"event_type": "scan_interrupted"})
            return config, num_runs_collected
        if run['run_id'] in existing_run_output_ids:
            logging.debug({'event_type': 'skipped_existing_run', 'run': run})
            continue

        config = reload_config(config_path, config, log_level=logging.DEBUG)
        # Errors from a single run are logged inside and never stop the scan.
        if core.collect_and_write_run(config, run):
            num_runs_collected += 1
            # The same run may be in more than one parent dir, eg. while it's being archived.
            existing_run_output_ids.add(run['run_id'])

    scan_duration_seconds = (datetime.datetime.now() - scan_start_timestamp).total_seconds()
    logging.info({"event_type": "scan_complete", "scan_duration_seconds": scan_duration_seconds, "num_runs_collected": num_runs_collected})
    return config, num_runs_collected


def run_service(config_path: str, stop: threading.Event, once: bool = False) -> int:
    """
    Scan repeatedly until a shutdown is requested, or just once.

    :param config_path: Path to the config file
    :type config_path: str
    :param stop: Event that is set when a shutdown has been requested
    :type stop: threading.Event
    :param once: Run a single scan, then return
    :type once: bool
    :return: Exit status
    :rtype: int
    """
    # If the config can't be loaded at startup, there's nothing useful we can do.
    config = reload_config(config_path, {})
    if not config:
        return 1

    last_export_state = None
    while True:
        succeeded = True
        try:
            config, num_runs_collected = run_scan(config_path, config, stop)
            last_export_state = export_budget_tracker(config, num_runs_collected, last_export_state)
            if budget_tracker.export_state(config) != last_export_state:
                succeeded = False
        except Exception:
            # Eg. the output dir is temporarily unavailable. Try again on the next scan.
            logging.exception({"event_type": "scan_failed"})
            succeeded = False
            # Some runs may have been collected before it failed.
            last_export_state = None

        if once:
            return 0 if succeeded else 1
        # Returns early (True) if a shutdown is requested while we're waiting.
        if stop.wait(get_scan_interval_seconds(config)):
            break
        config = reload_config(config_path, config)

    logging.info({"event_type": "shutdown_complete"})
    return 0


def _non_negative_int(value: str) -> int:
    """Argument type for integers that are 0 or more."""
    number = int(value)
    if number < 0:
        raise argparse.ArgumentTypeError("must be 0 or more")
    return number


def make_parser() -> argparse.ArgumentParser:
    """
    Make the command-line argument parser.

    :return: Argument parser
    :rtype: argparse.ArgumentParser
    """
    parser = argparse.ArgumentParser(prog='sequencing-runs-collector', description="Scan for new sequencing runs and collect data from them.")
    parser.add_argument('-c', '--config', required=True, help="Path to the config file")
    parser.add_argument('--log-level', type=str.upper, choices=LOG_LEVELS, default='INFO', help="(default: INFO)")
    parser.add_argument('--log-file', help="Append logs to this file, rotated daily at midnight (default: log to stderr)")
    parser.add_argument('--log-retention-days', type=_non_negative_int, default=90,
                        help="Number of rotated log files to keep. 0 keeps all of them (default: 90)")
    parser.add_argument('--once', action='store_true',
                        help="Run a single scan, then exit. The status is 1 if the scan or the budget tracker export failed")
    return parser


def main() -> int:
    """
    Run the collector service from the command line.

    :return: Exit status
    :rtype: int
    """
    args = make_parser().parse_args()
    configure_logging(getattr(logging, args.log_level), args.log_file, args.log_retention_days)
    stop = install_signal_handlers()
    try:
        return run_service(args.config, stop, once=args.once)
    except KeyboardInterrupt:
        # A second Ctrl-C after a shutdown was already requested.
        logging.warning({"event_type": "shutdown_forced"})
        return 130


if __name__ == '__main__':
    sys.exit(main())
