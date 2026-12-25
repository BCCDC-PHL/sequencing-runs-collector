"""
Summarize collected runs into the JSON files that the sequencing budget
tracker site loads:

  runs.json                 one entry per sequencing run
  libraries_by_month.json   libraries sequenced per project per month

This only reads the collector's own output, never the run directories. The
daemon runs it after each scan when the config has a `budget_tracker` section,
and `export-budget-tracker` runs it on demand.
"""
import argparse
import csv
import json
import logging
import os
import re
import sys

from collections import Counter
from pathlib import Path
from typing import Optional

import sequencing_runs_collector.config
import sequencing_runs_collector.core as core

LEGACY_COUNTS_SUFFIX = '_num_libraries_by_project_id.csv'
NO_PROJECT_ID = '_NONE_'

# YVR (airport) wastewater libraries share a samplesheet project ID with the
# routine wastewater libraries, but are tracked separately.
WASTEWATER_PROJECT_ID = 'covid-19-wastewater_production'
YVR_WASTEWATER_PROJECT_ID = 'covid19-wastewater_production-yvr'
YVR_LIBRARY_ID_PREFIX = 'YVR'


def _read_csv(path) -> list[dict[str, str]]:
    with open(path, 'r', newline='') as f:
        return list(csv.DictReader(f))


def _log(level, event_type, **fields):
    logging.log(level, json.dumps({'event_type': event_type, **fields}))


def _budget_project_id(library: dict, project_id_translation: dict) -> str:
    """
    Translation is applied here, starting from the samplesheet's project ID, so
    that changes to the translation file also reach runs collected before them.
    """
    samplesheet_project_id = (library.get('project_id_samplesheet') or '').strip()
    project_id = project_id_translation.get(samplesheet_project_id, samplesheet_project_id)
    if project_id == WASTEWATER_PROJECT_ID and library['library_id'].startswith(YVR_LIBRARY_ID_PREFIX):
        return YVR_WASTEWATER_PROJECT_ID
    return project_id or NO_PROJECT_ID


def _read_illumina_libraries(run_output_dir: Path) -> list[dict[str, str]]:
    """
    Libraries from the run's latest demultiplexing that has any. A run may be
    demultiplexed several times, but its libraries were only sequenced once.
    """
    def demultiplexing_num(path):
        match = re.search(r'-DEMUX-(\d+)$', path.parent.name)
        return int(match.group(1)) if match else -1

    paths = run_output_dir.glob('demultiplexings/*/*_sequenced_libraries.csv')
    for path in sorted(paths, key=demultiplexing_num, reverse=True):
        libraries = _read_csv(path)
        if libraries:
            return libraries
    return []


def read_collected_run(run_output_dir: Path, instrument_type: str, project_id_translation: dict) -> dict:
    """
    Read one run from the collector's output.

    :return: Run info, with `counts`: a Counter of libraries by project ID.
    """
    run_id = run_output_dir.name
    if instrument_type == 'ILLUMINA':
        libraries = _read_illumina_libraries(run_output_dir)
    else:
        libraries = _read_csv(run_output_dir / f"{run_id}_sequenced_libraries.csv")

    summary = _read_csv(run_output_dir / f"{run_id}_run_summary.csv")[0]
    return {
        'sequencing_run_id': run_id,
        'sequencing_run_date': summary['run_date'],
        'sequencing_instrument_id': summary['instrument_id'],
        'sequencing_instrument_type': core.get_instrument_info_by_sequencing_run_id(run_id)['instrument_model'],
        'counts': Counter(_budget_project_id(library, project_id_translation) for library in libraries),
    }


def read_collected_runs(collector_output_dir: Path, instrument_types: list[str], project_id_translation: dict) -> dict[str, dict]:
    runs = {}
    for instrument_type in instrument_types:
        for run_output_dir in sorted((collector_output_dir / instrument_type.lower()).glob('*')):
            # Dirs starting with '.' are partial output from a run being collected.
            if run_output_dir.name.startswith('.') or not run_output_dir.is_dir():
                continue
            runs[run_output_dir.name] = read_collected_run(run_output_dir, instrument_type, project_id_translation)
    return runs


def read_legacy_runs(legacy_counts_dir: Path, instrument_types: list[str], project_id_translation: dict) -> dict[str, dict]:
    """
    Read the per-run CSVs written by the older `summarize-sequenced-libraries`
    scripts, from `legacy_counts_dir` or its immediate subdirectories.
    """
    if not legacy_counts_dir.is_dir():
        raise FileNotFoundError(f"legacy_counts_directory not found: {legacy_counts_dir}")

    runs = {}
    paths = [*legacy_counts_dir.glob(f"*{LEGACY_COUNTS_SUFFIX}"), *legacy_counts_dir.glob(f"*/*{LEGACY_COUNTS_SUFFIX}")]
    for path in sorted(paths):
        run_id = path.name.removesuffix(LEGACY_COUNTS_SUFFIX)
        instrument = core.get_instrument_info_by_sequencing_run_id(run_id)
        if instrument['instrument_type'] not in instrument_types:
            continue
        rows = _read_csv(path)
        if not rows:
            continue
        counts = Counter()
        for row in rows:
            project_id = row['project_id'].strip()
            counts[project_id_translation.get(project_id, project_id) or NO_PROJECT_ID] += int(row['num_sequenced_libraries'])
        runs[run_id] = {
            'sequencing_run_id': run_id,
            'sequencing_run_date': rows[0]['sequencing_run_date'],
            'sequencing_instrument_id': rows[0]['sequencing_instrument_id'],
            'sequencing_instrument_type': instrument['instrument_model'],
            'counts': counts,
        }
    return runs


def merge_runs(collected: dict[str, dict], legacy: dict[str, dict]) -> dict[str, dict]:
    """
    Collected runs take precedence over legacy ones, unless no libraries were
    collected. Differences are logged, so the two can be compared.
    """
    runs = {**legacy, **collected}
    for run_id, run in collected.items():
        legacy_run = legacy.get(run_id)
        if legacy_run is None:
            if not run['counts']:
                _log(logging.WARNING, 'budget_tracker_run_without_libraries', sequencing_run_id=run_id)
        elif not run['counts']:
            _log(logging.WARNING, 'budget_tracker_using_legacy_counts', sequencing_run_id=run_id)
            runs[run_id] = legacy_run
        elif run['counts'] != legacy_run['counts']:
            _log(logging.WARNING, 'budget_tracker_legacy_mismatch', sequencing_run_id=run_id,
                 collected=dict(run['counts']), legacy=dict(legacy_run['counts']))
    return {run_id: run for run_id, run in runs.items() if run['counts']}


def _write_json(path: Path, data):
    """Write via a temporary file, so the site never loads a partial one."""
    tmp_path = path.with_name(f".{path.name}.tmp")
    with open(tmp_path, 'w') as f:
        json.dump(data, f, indent=2)
        f.write('\n')
    os.replace(tmp_path, path)


def export(config: dict) -> None:
    """
    Write the budget tracker's JSON files, as set by the config's
    `budget_tracker` section. Raises an exception, leaving any existing files
    alone, if there's nothing to write or some of the input can't be read.
    """
    settings = config['budget_tracker']
    output_dir = Path(settings['output_directory'])
    legacy_counts_dir = settings.get('legacy_counts_directory')
    instrument_types = settings.get('instrument_types', ['ILLUMINA'])
    unknown_types = set(instrument_types) - {'ILLUMINA', 'NANOPORE'}
    if unknown_types:
        raise ValueError(f"Unknown budget_tracker instrument_types: {sorted(unknown_types)}")
    translation = config.get('project_id_translation', {})

    collected = read_collected_runs(Path(config['output_directory']), instrument_types, translation)
    legacy = read_legacy_runs(Path(legacy_counts_dir), instrument_types, translation) if legacy_counts_dir else {}
    runs = merge_runs(collected, legacy)
    if not runs:
        raise ValueError(f"No sequenced libraries found under {config['output_directory']}")

    runs_out = []
    by_month = Counter()
    for run in sorted(runs.values(), key=lambda r: (r['sequencing_run_date'], r['sequencing_run_id'])):
        counts = run['counts']
        runs_out.append({
            **{k: v for k, v in run.items() if k != 'counts'},
            'num_sequenced_libraries': sum(counts.values()),
        })
        for project_id, n in counts.items():
            by_month[(run['sequencing_run_date'][:7], project_id)] += n
    by_month_out = [
        {'month': month, 'project_id': project_id, 'num_sequenced_libraries': n}
        for (month, project_id), n in sorted(by_month.items())
    ]

    output_dir.mkdir(parents=True, exist_ok=True)
    _write_json(output_dir / 'runs.json', runs_out)
    _write_json(output_dir / 'libraries_by_month.json', by_month_out)
    _log(logging.INFO, 'budget_tracker_export_complete', output_dir=str(output_dir.absolute()),
         num_runs=len(runs_out), num_collected_runs=len(collected), num_legacy_runs=len(legacy))


def export_state(config: dict) -> Optional[str]:
    """
    The config that affects the export, as a comparable value. The daemon
    exports again when this changes. None if the export isn't configured.
    """
    if not config.get('budget_tracker'):
        return None
    keys = ('output_directory', 'budget_tracker', 'project_id_translation')
    return json.dumps({k: config.get(k) for k in keys}, sort_keys=True)


def main():
    # Imported here since __main__ imports this module.
    from sequencing_runs_collector.__main__ import LOG_FORMAT

    parser = argparse.ArgumentParser(description="Write the sequencing budget tracker site's JSON files from runs that have already been collected.")
    parser.add_argument('-c', '--config', required=True, help="The collector's config file")
    parser.add_argument('-o', '--output-dir', help="Write here instead of the config's budget_tracker.output_directory")
    args = parser.parse_args()
    logging.basicConfig(format=LOG_FORMAT, datefmt='%Y-%m-%dT%H:%M:%S', encoding='utf-8', level=logging.INFO)

    try:
        config = sequencing_runs_collector.config.load_config(args.config)
        if args.output_dir:
            config['budget_tracker'] = {**(config.get('budget_tracker') or {}), 'output_directory': args.output_dir}
        if not config.get('budget_tracker'):
            parser.error("the config has no budget_tracker section, so --output-dir is required")
        export(config)
    except (OSError, ValueError, KeyError, IndexError) as e:
        _log(logging.ERROR, 'budget_tracker_export_failed', error=repr(e))
        sys.exit(1)


if __name__ == '__main__':
    main()
