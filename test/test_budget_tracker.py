import json
import tempfile
import unittest

from pathlib import Path
from unittest import mock

import sequencing_runs_collector.__main__ as daemon
import sequencing_runs_collector.budget_tracker as budget_tracker
import sequencing_runs_collector.core as core
import sequencing_runs_collector.illumina as illumina

from test_miseq_i100 import make_i100_run, I100_RUN_ID
from test_nanopore import make_run as make_nanopore_run

NEXTSEQ_RUN_ID = "261127_VH00123_465_AAAAAAAM5"
LEGACY_HEADER = "sequencing_run_id,sequencing_run_date,sequencing_instrument_id,sequencing_instrument_type,project_id,num_sequenced_libraries\n"


def write(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content)


class TestBudgetTracker(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.site = self.tmp / 'site'
        self.config = {
            'output_directory': str(self.tmp / 'collected'),
            'project_id_translation': {},
            'budget_tracker': {'output_directory': str(self.site)},
        }

    def write_run(self, demultiplexings, run_id=NEXTSEQ_RUN_ID):
        """`demultiplexings` maps demultiplexing num -> [(library_id, project_id)]"""
        run = {
            'sequencing_run_id': run_id, 'run_date': core.run_id_to_date(run_id), 'instrument_id': run_id.split('_')[1],
            'demultiplexings': [
                {'demultiplexing_id': f"{run_id}-DEMUX-{num}",
                 'sequenced_libraries': [{'library_id': lib, 'project_id_samplesheet': project} for lib, project in libs]}
                for num, libs in demultiplexings.items()
            ],
        }
        out = self.tmp / 'collected' / 'illumina' / run_id
        out.mkdir(parents=True)
        core.write_collected_illumina_run(run, out)

    def write_legacy(self, counts, run_id=NEXTSEQ_RUN_ID, subdir='illumina'):
        legacy = self.tmp / 'legacy'
        self.config['budget_tracker']['legacy_counts_directory'] = str(legacy)
        rows = "".join(f"{run_id},{core.run_id_to_date(run_id)},VH00123,NEXTSEQ,{p},{n}\n" for p, n in counts.items())
        write(legacy / subdir / f"{run_id}_num_libraries_by_project_id.csv", LEGACY_HEADER + rows)

    def export(self):
        budget_tracker.export(self.config)
        by_month = json.loads((self.site / 'libraries_by_month.json').read_text())
        return {(r['month'], r['project_id']): r['num_sequenced_libraries'] for r in by_month}

    def runs(self):
        return json.loads((self.site / 'runs.json').read_text())

    def test_real_collected_runs(self):
        make_i100_run(str(self.tmp / 'runs'))
        make_nanopore_run(str(self.tmp / 'runs'))
        self.config['run_parent_dirs'] = [str(self.tmp / 'runs')]
        for run in core.scan(self.config):
            self.assertTrue(core.collect_and_write_run(self.config, run))

        self.assertEqual(self.export(), {('2026-12', 'proj_a'): 2, ('2026-12', 'proj_b'): 1})
        self.assertEqual(self.runs(), [{
            'sequencing_run_id': I100_RUN_ID, 'sequencing_run_date': '2026-12-08',
            'sequencing_instrument_id': 'SH01373', 'sequencing_instrument_type': 'MISEQ_I100',
            'num_sequenced_libraries': 3,
        }])

        self.config['budget_tracker']['instrument_types'] = ['ILLUMINA', 'NANOPORE']
        self.assertEqual(self.export()[('2026-12', 'PRJ_TWO_X')], 1)
        self.assertEqual({r['sequencing_instrument_id'] for r in self.runs()}, {'SH01373', 'GXB99999'})

    def test_libraries_by_run(self):
        self.write_run({1: [('A', 'q'), ('B', 'p'), ('C', 'q'), ('D', '')]})
        self.write_legacy({'p': 5}, run_id="220101_VH00123_69_AAAAAAAM5")
        self.export()
        by_run = json.loads((self.site / 'libraries_by_run.json').read_text())
        self.assertEqual([(r['sequencing_run_id'], r['project_id'], r['num_sequenced_libraries']) for r in by_run], [
            ("220101_VH00123_69_AAAAAAAM5", 'p', 5),
            (NEXTSEQ_RUN_ID, '_NONE_', 1),
            (NEXTSEQ_RUN_ID, 'p', 1),
            (NEXTSEQ_RUN_ID, 'q', 2),
        ])

    def test_only_latest_demultiplexing_with_libraries_is_counted(self):
        self.write_run({2: [('A', 'old')], 10: [('A', 'new'), ('B', 'new')], 11: []})
        self.assertEqual(self.export(), {('2026-11', 'new'): 2})

    def test_project_ids(self):
        self.write_run({1: [('A', '63'), ('B', ''), ('C', None),
                            ('YVR-1', 'covid-19-wastewater_production'), ('D', 'covid-19-wastewater_production')]})
        self.config['project_id_translation'] = {'63': 'cpo_production'}
        self.assertEqual(self.export(), {
            ('2026-11', 'cpo_production'): 1,
            ('2026-11', '_NONE_'): 2,
            ('2026-11', 'covid19-wastewater_production-yvr'): 1,
            ('2026-11', 'covid-19-wastewater_production'): 1,
        })

    def test_collected_counts_win_over_legacy_and_differences_are_logged(self):
        self.write_run({1: [('A', 'p')]})
        self.write_legacy({'p': 5})
        self.write_legacy({'q': 7}, run_id="220101_VH00123_69_AAAAAAAM5")
        with self.assertLogs(level='WARNING') as logs:
            self.assertEqual(self.export(), {('2026-11', 'p'): 1, ('2022-01', 'q'): 7})
        self.assertIn('budget_tracker_legacy_mismatch', logs.output[0])

    def test_legacy_counts_used_when_no_libraries_were_collected(self):
        self.write_run({1: []})
        self.write_legacy({'p': 5})
        self.assertEqual(self.export(), {('2026-11', 'p'): 5})

    def test_renamed_copy_of_collected_run_is_not_counted(self):
        self.write_run({1: [('A', 'p')]})
        self.write_run({1: [('A', 'p')]}, run_id=f"{NEXTSEQ_RUN_ID}_old")
        self.assertEqual(self.export(), {('2026-11', 'p'): 1})

    def test_existing_files_are_kept_when_input_is_missing(self):
        write(self.site / 'runs.json', 'existing')
        with self.assertRaises(ValueError):
            self.export()
        self.write_run({1: [('A', 'p')]})
        self.config['budget_tracker']['legacy_counts_directory'] = str(self.tmp / 'not-mounted')
        with self.assertRaises(FileNotFoundError):
            self.export()
        self.assertEqual((self.site / 'runs.json').read_text(), 'existing')

    def test_daemon_exports_only_when_needed(self):
        with mock.patch.object(budget_tracker, 'export') as export:
            self.assertIsNone(daemon.export_budget_tracker({'output_directory': 'x'}, 1, None))
            export.assert_not_called()

            state = daemon.export_budget_tracker(self.config, 0, None)        # at startup
            state = daemon.export_budget_tracker(self.config, 0, state)       # nothing new
            self.assertEqual(export.call_count, 1)
            state = daemon.export_budget_tracker(self.config, 1, state)       # new run
            self.config['project_id_translation'] = {'a': 'b'}
            state = daemon.export_budget_tracker(self.config, 0, state)       # config changed
            self.assertEqual(export.call_count, 3)

            export.side_effect = OSError('disk full')
            state = daemon.export_budget_tracker(self.config, 1, state)       # failure is logged...
            daemon.export_budget_tracker(self.config, 0, state)               # ...and retried
            self.assertEqual(export.call_count, 5)

    def test_nextseq_samplesheet_with_nonstandard_name(self):
        data = self.tmp / 'Analysis' / '1' / 'Data'
        write(data / 'dmx_dragen_events.csv', '')
        self.assertIsNone(illumina.find_samplesheet(str(data.parent), 'NEXTSEQ'))
        write(data / 'my_research_run.csv', '')
        self.assertEqual(illumina.find_samplesheet(str(data.parent), 'NEXTSEQ'), str(data / 'my_research_run.csv'))
        write(data / 'SampleSheet.csv', '')
        self.assertEqual(illumina.find_samplesheet(str(data.parent), 'NEXTSEQ'), str(data / 'SampleSheet.csv'))


if __name__ == '__main__':
    unittest.main()
