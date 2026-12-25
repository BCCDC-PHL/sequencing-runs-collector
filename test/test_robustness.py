import json
import os
import signal
import subprocess
import sys
import tempfile
import threading
import unittest

from pathlib import Path
from unittest import mock

import sequencing_runs_collector.__main__ as service
import sequencing_runs_collector.core as core
import sequencing_runs_collector.illumina as illumina
import sequencing_runs_collector.parsers.demultiplex_stats as demultiplex_stats
import sequencing_runs_collector.parsers.generate_fastq_run_statistics as generate_fastq_run_statistics
import sequencing_runs_collector.parsers.run_parameters as run_parameters
import sequencing_runs_collector.parsers.runinfo as runinfo

from sequencing_runs_collector.config import load_config
from test_miseq_i100 import I100_RUN_ID, make_i100_run

ROOT_DIR = Path(__file__).resolve().parent.parent

# Runs the collector, but collecting a run just takes as long as it takes to create the file 'finish'.
SLOW_COLLECTOR = """
import logging, os, sys, time
import sequencing_runs_collector.__main__ as service
import sequencing_runs_collector.core as core

def collect(config, run):
    logging.info({'event_type': 'collecting', 'run_id': run['run_id']})
    while not os.path.exists(os.path.join(config['output_directory'], 'finish')):
        time.sleep(0.05)
    os.makedirs(os.path.join(config['output_directory'], 'illumina', run['run_id']))
    return True

core.collect_and_write_run = collect
sys.exit(service.main())
"""


def _exit_abruptly(*args):
    os._exit(1)


class TempDirTestCase(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.runs = self.tmp / 'runs'
        self.output = self.tmp / 'output'
        self.runs.mkdir()
        self.output.mkdir()

    def write(self, name, content):
        path = self.tmp / name
        path.write_text(content if isinstance(content, str) else json.dumps(content))
        return str(path)

    def write_config(self, **extra):
        return self.write('config.json', {'run_parent_dirs': [str(self.runs)], 'output_directory': str(self.output), **extra})


class TestConfig(TempDirTestCase):
    def test_invalid_configs(self):
        for config, error in [
            ('[]', 'JSON object'),
            ('{', 'Expecting'),
            ({'run_parent_dirs': ['x']}, 'output_directory'),
            ({'run_parent_dirs': '/runs', 'output_directory': 'x'}, 'must be a list'),
            ({'run_parent_dirs': ['x'], 'output_directory': 'x', 'collect_fastq_stats': 'false'}, 'true or false'),
            ({'run_parent_dirs': ['x'], 'output_directory': 'x', 'num_fastq_stats_collection_processes': 0}, 'whole number'),
        ]:
            with self.subTest(config=config), self.assertRaisesRegex(ValueError, error):
                load_config(self.write('bad.json', config), service.REQUIRED_CONFIG_KEYS)

    def test_project_id_translation(self):
        translation = self.write('t.csv', '\ufeffsamplesheet_project_id,translated_project_id\n28 , abc\n,x\n')
        self.assertEqual(load_config(self.write_config(project_id_translation_file=translation))['project_id_translation'], {'28': 'abc'})
        # Carrying on without the translations would write the wrong project IDs.
        with self.assertRaises(FileNotFoundError):
            load_config(self.write_config(project_id_translation_file=str(self.tmp / 'missing.csv')))
        with self.assertRaisesRegex(ValueError, 'Missing columns'):
            load_config(self.write_config(project_id_translation_file=self.write('t.csv', 'a,b\n1,2\n')))

    def test_reload_keeps_the_last_valid_config(self):
        with self.assertLogs(level='ERROR'):
            self.assertEqual(service.reload_config(self.write('bad.json', '{'), {'a': 1}), {'a': 1})

    def test_scan_interval(self):
        self.assertEqual(service.get_scan_interval_seconds({'scan_interval_seconds': '10'}), 10)
        self.assertEqual(service.get_scan_interval_seconds({}), 3600)
        for invalid in (0, -1, 'x', None, 'nan', 'inf'):
            with self.assertLogs(level='WARNING'):
                self.assertEqual(service.get_scan_interval_seconds({'scan_interval_seconds': invalid}), 3600)


class TestFindingRuns(TempDirTestCase):
    def test_renamed_copies_are_not_runs(self):
        for run_id in ("240101_VH00123_12_AAAAAAAM5", "240101_M00123_0012_000000000-ABCDE", I100_RUN_ID,
                       "20261201_1000_X2_FAA00001_1a2b3c4d", "20261202_1100_P2S_00099-B_PAA00002_5e6f7a8b"):
            self.assertNotEqual(core.get_instrument_info_by_sequencing_run_id(run_id)['instrument_model'], 'UNKNOWN')
            self.assertEqual(core.get_instrument_info_by_sequencing_run_id(run_id + '_old')['instrument_model'], 'UNKNOWN')

    def test_run_is_skipped_until_its_upload_is_complete(self):
        sentinel = Path(make_i100_run(str(self.runs))) / 'upload_complete.json'
        sentinel.unlink()
        config_path = self.write_config()
        config = load_config(config_path)
        self.assertEqual(service.run_scan(config_path, config, threading.Event())[1], 0)
        self.assertEqual(list(self.output.iterdir()), [])

        sentinel.touch()
        self.assertEqual(service.run_scan(config_path, config, threading.Event())[1], 1)
        self.assertTrue((self.output / 'illumina' / I100_RUN_ID).is_dir())

    def test_unusable_parent_dirs_do_not_stop_the_others(self):
        make_i100_run(str(self.runs))
        not_a_dir = self.write('file', '')
        config = {'run_parent_dirs': [str(self.tmp / 'missing'), not_a_dir, str(self.runs)]}
        with self.assertLogs(level='INFO') as logs:
            self.assertEqual([run['run_id'] for run in core.find_runs(config)], [I100_RUN_ID])
        self.assertIn('run_parent_dir_not_found', logs.output[0])
        self.assertIn('run_parent_dir_unreadable', logs.output[1])

    def test_run_in_two_parent_dirs_is_collected_once(self):
        make_i100_run(str(self.runs))
        make_i100_run(str(self.tmp / 'archive'))
        config = self.write_config(run_parent_dirs=[str(self.runs), str(self.tmp / 'archive')])
        with mock.patch.object(core, 'collect_and_write_run', return_value=True) as collect:
            service.run_scan(config, load_config(config), threading.Event())
        self.assertEqual(collect.call_count, 1)

    def test_demultiplexings_are_in_numeric_order(self):
        for n in (1, 2, 10):
            (self.runs / 'Analysis' / str(n)).mkdir(parents=True)
        dirs = illumina.find_demultiplexing_output_dirs(str(self.runs), 'NEXTSEQ')
        self.assertEqual([os.path.basename(d) for d in dirs], ['1', '2', '10'])


class TestCollecting(TempDirTestCase):
    def test_killed_fastq_worker_fails_the_run_instead_of_hanging(self):
        run_dir = make_i100_run(str(self.runs))
        run = {'run_id': I100_RUN_ID, 'instrument_type': 'ILLUMINA', 'instrument_model': 'MISEQ_I100', 'run_dir': run_dir}
        config = {'output_directory': str(self.output), 'collect_fastq_stats': True}
        with mock.patch.object(illumina, 'get_fastq_stats', _exit_abruptly), self.assertLogs(level='ERROR') as logs:
            self.assertFalse(core.collect_and_write_run(config, run))
        self.assertIn('collect_run_failed', logs.output[-1])
        self.assertEqual(list(self.output.glob('illumina/*')), [])

    def test_run_without_libraries_is_logged(self):
        run_dir = make_i100_run(str(self.runs))
        os.remove(os.path.join(run_dir, 'Analysis', '1', 'inputs', 'SampleSheet.csv'))
        with self.assertLogs(level='WARNING') as logs:
            core.collect_illumina_run({}, {'run_dir': run_dir})
        self.assertIn('no_libraries_collected', logs.output[-1])


class TestService(TempDirTestCase):
    def start(self, *args, script=None):
        command = ['-c', script] if script else ['-m', 'sequencing_runs_collector']
        process = subprocess.Popen(
            [sys.executable, *command, '--config', str(self.tmp / 'config.json'), *args],
            stderr=subprocess.PIPE, text=True, env={**os.environ, 'PYTHONPATH': str(ROOT_DIR)})
        self.addCleanup(process.stderr.close)
        self.addCleanup(process.wait)
        self.addCleanup(process.kill)
        # Don't wait forever for its log to end if something goes wrong.
        timer = threading.Timer(30, process.kill)
        self.addCleanup(timer.cancel)
        timer.start()
        return process

    def events(self, process, on_event=lambda event_type: None):
        """Read the log to the end. Every line must be valid JSON."""
        events = []
        for line in process.stderr:
            events.append(json.loads(line)['message']['event_type'])
            on_event(events[-1])
        return events

    def test_once(self):
        make_i100_run(str(self.runs))
        self.write_config(budget_tracker={'output_directory': str(self.tmp / 'site')})
        process = self.start('--once')
        self.assertIn('scan_complete', self.events(process))
        self.assertEqual(process.wait(timeout=30), 0)
        self.assertTrue((self.output / 'illumina' / I100_RUN_ID / f"{I100_RUN_ID}_run_summary.csv").exists())
        self.assertTrue((self.tmp / 'site' / 'runs.json').exists())

    def test_once_reports_failed_export(self):
        self.write_config(budget_tracker={'output_directory': str(self.tmp / 'site')})
        process = self.start('--once')
        self.assertIn('budget_tracker_export_failed', self.events(process))
        self.assertEqual(process.wait(timeout=30), 1)

    def test_invalid_config_at_startup(self):
        self.write_config(output_directory='')
        process = self.start()
        self.assertEqual(self.events(process), ['load_config_failed'])
        self.assertEqual(process.wait(timeout=30), 1)

    def test_shutdown_while_waiting(self):
        self.write_config()
        for signum in (signal.SIGTERM, signal.SIGINT):
            process = self.start()
            events = self.events(process, lambda e: process.send_signal(signum) if e == 'scan_complete' else None)
            self.assertEqual(events[-2:], ['shutdown_requested', 'shutdown_complete'])
            self.assertEqual(process.wait(timeout=30), 0)

    def test_shutdown_finishes_the_current_run(self):
        make_i100_run(str(self.runs))
        os.rename(self.runs / I100_RUN_ID, self.runs / "20261209_SH01373_0013_ASC2249259-SC3")
        make_i100_run(str(self.runs))
        self.write_config()
        process = self.start(script=SLOW_COLLECTOR)

        def on_event(event_type):
            if event_type == 'collecting':
                process.send_signal(signal.SIGTERM)
            elif event_type == 'shutdown_requested':
                (self.output / 'finish').touch()

        events = self.events(process, on_event)
        self.assertEqual(events[-4:], ['collecting', 'shutdown_requested', 'scan_interrupted', 'shutdown_complete'])
        self.assertEqual(process.wait(timeout=30), 0)
        self.assertEqual(os.listdir(self.output / 'illumina'), [I100_RUN_ID])

    def test_second_signal_stops_immediately(self):
        make_i100_run(str(self.runs))
        self.write_config()
        process = self.start(script=SLOW_COLLECTOR)
        self.events(process, lambda e: process.send_signal(signal.SIGTERM) if e in ('collecting', 'shutdown_requested') else None)
        self.assertEqual(process.wait(timeout=30), -signal.SIGTERM)

    def test_second_signal_right_after_the_first(self):
        # The main thread is in a call that signal handlers can't interrupt when the first signal arrives,
        # so it can't get ready for the second one until that's finished.
        self.write_config()
        busy_collector = """
import hashlib, logging, sys, time
import sequencing_runs_collector.__main__ as service

def run_scan(config_path, config, stop):
    logging.info({'event_type': 'collecting'})
    hashlib.pbkdf2_hmac('sha256', b'x', b'x', 1000000)
    time.sleep(20)
    return config, 0

service.run_scan = run_scan
sys.exit(service.main())
"""
        process = self.start(script=busy_collector)
        self.events(process, lambda e: process.send_signal(signal.SIGTERM) if e in ('collecting', 'shutdown_requested') else None)
        self.assertEqual(process.wait(timeout=30), -signal.SIGTERM)

    def test_log_file(self):
        self.write_config()
        log_file = self.tmp / 'logs' / 'x.jsonl'
        process = self.start('--once', '--log-file', str(log_file))
        self.assertEqual(self.events(process), [])
        self.assertEqual(json.loads(log_file.read_text().splitlines()[0])['message']['event_type'], 'config_loaded')


class TestParsers(TempDirTestCase):
    def test_missing_values(self):
        path = self.write('RunParameters.xml', '<RunParameters><CompletedCycles><Read1>151</Read1></CompletedCycles></RunParameters>')
        self.assertEqual(run_parameters.parse_run_parameters(path)['completed_cycles'],
                         {'read_1': 151, 'index_1': None, 'index_2': None, 'read_2': None})

        header = ','.join(demultiplex_stats.FIELD_TRANSLATION)
        path = self.write('Demultiplex_Stats.csv', f"{header}\nA,ACGT,10,,x,4,\n")
        self.assertEqual(demultiplex_stats.parse_demultiplex_stats(path), [{
            'library_id': 'A', 'index': 'ACGT', 'num_reads': 10, 'num_perfect_index_reads': None,
            'num_one_mismatch_index_reads': None, 'num_bases_above_q30': 4, 'mean_quality_score': None}])

    def test_single_sample(self):
        path = self.write('stats.xml', '<StatisticsGenerateFASTQ><OverallSamples><SummarizedSampleStatistics><SampleID>A</SampleID>'
                          '<NumberOfClustersPF>5</NumberOfClustersPF></SummarizedSampleStatistics></OverallSamples></StatisticsGenerateFASTQ>')
        stats = generate_fastq_run_statistics.parse_generate_fastq_run_statistics(path)
        self.assertEqual([(s['sample_id'], s['num_clusters_passed_filter']) for s in stats['sample_stats']], [('A', 5)])

    def test_runinfo_with_unexpected_structure(self):
        with self.assertLogs(level='ERROR'):
            self.assertEqual(runinfo.parse_runinfo_nextseq_v1(Path(self.write('RunInfo.xml', '<RunInfo/>'))), {})


if __name__ == '__main__':
    unittest.main()
