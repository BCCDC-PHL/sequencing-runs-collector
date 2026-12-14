import csv
import json
import os
import tempfile
import unittest

import sequencing_runs_collector.core as core
import sequencing_runs_collector.nanopore as nanopore
import sequencing_runs_collector.parsers.samplesheet as samplesheet

# Synthetic runs laid out like real MinKNOW output. All IDs are made up.
GRIDION_RUN_ID = "20261201_1000_X2_FAA00001_1a2b3c4d"
P2S_RUN_ID = "20261202_1100_P2S_00099-B_PAA00002_5e6f7a8b"

SAMPLESHEET = """protocol_run_id,position_id,flow_cell_id,sample_id,experiment_id,flow_cell_product_code,kit,barcode,alias,type
1a2b3c4d-0000-0000-0000-000000000000,X2,FAA00001,20261201_EXP01,20261201_EXP01,FLO-MIN114,SQK-RBK114-96,barcode01,LIB001_PRJ_ONE,test_sample
1a2b3c4d-0000-0000-0000-000000000000,X2,FAA00001,20261201_EXP01,20261201_EXP01,FLO-MIN114,SQK-RBK114-96,barcode02,LIB002_PRJ_TWO_X,test_sample
1a2b3c4d-0000-0000-0000-000000000000,X2,FAA00001,20261201_EXP01,20261201_EXP01,FLO-MIN114,SQK-RBK114-96,barcode03,NOPROJECT,test_sample
"""

FINAL_SUMMARY = """instrument=GXB99999
position=X2
flow_cell_id=FAA00001
sample_id=20261201_EXP01
protocol_group_id=20261201_EXP01
protocol=sequencing/sequencing_MIN114_DNA_e8_2_400K:FLO-MIN114:SQK-RBK114-96:400
protocol_run_id=1a2b3c4d-0000-0000-0000-000000000000
acquisition_run_id=bbbb
started=2026-12-01T10:03:00.123456-08:00
acquisition_stopped=2026-12-04T10:03:00.654321-08:00
processing_stopped=2026-12-04T10:03:10.000000-08:00
basecalling_enabled=1
fastq_files_in_final_dest=146
fastq_files_in_fallback=0
"""


# Real column layout (MinKNOW 6.x); only the columns the collector reads carry meaningful values.
SEQUENCING_SUMMARY_COLUMNS = ['filename_fastq', 'filename_fast5', 'filename_pod5', 'filename_bam', 'parent_read_id', 'read_id', 'run_id',
                              'channel', 'mux', 'minknow_events', 'start_time', 'duration', 'passes_filtering', 'template_start',
                              'num_events_template', 'template_duration', 'sequence_length_template', 'mean_qscore_template',
                              'pore_type', 'experiment_id', 'sample_id', 'end_reason', 'alias', 'type', 'barcode_arrangement',
                              'barcode_kit', 'barcode_variant', 'barcode_score', 'barcode_front_score', 'barcode_front_foundseq_length',
                              'barcode_front_begin_index', 'barcode_rear_score', 'barcode_rear_foundseq_length', 'barcode_rear_end_index']
# (barcode, passes_filtering, length, mean qscore)
SEQUENCING_SUMMARY_READS = [
    ('barcode01', 'TRUE', 100, 20.0),
    ('barcode01', 'TRUE', 300, 10.0),
    ('barcode01', 'FALSE', 50, 5.0),
    ('barcode02', 'FALSE', 20, 3.0),
    ('barcode77', 'TRUE', 1000, 30.0),     # not on the samplesheet
    ('unclassified', 'TRUE', 10, 12.0),
]


def make_sequencing_summary(reads=SEQUENCING_SUMMARY_READS):
    lines = ['\t'.join(SEQUENCING_SUMMARY_COLUMNS)]
    for barcode, passed, length, qscore in reads:
        row = dict.fromkeys(SEQUENCING_SUMMARY_COLUMNS, '-')
        row.update({'barcode_arrangement': barcode, 'passes_filtering': passed,
                    'sequence_length_template': str(length), 'mean_qscore_template': f'{qscore:.6f}'})
        lines.append('\t'.join(row[c] for c in SEQUENCING_SUMMARY_COLUMNS))
    return '\n'.join(lines) + '\n'


def make_report():
    return {
        'host': {'serial': 'GXB99999', 'product_name': 'GridION'},
        'protocol_run_info': {
            'run_id': '1a2b3c4d-0000-0000-0000-000000000000',
            'protocol_id': 'sequencing/sequencing_MIN114_DNA_e8_2_400K:FLO-MIN114:SQK-RBK114-96:400',
            'start_time': '2026-12-01T18:02:00.000000001Z',
            'end_time': '2026-12-04T18:03:11.000000001Z',
            'user_info': {'kit_info': {'sequencing_kit': 'SQK-RBK114-96'}},
            'device': {'device_id': 'X2', 'device_type': 'GRIDION'},
            'flow_cell': {'flow_cell_id': 'FAA00001', 'product_code': 'FLO-MIN114', 'channel_count': 512},
            'software_versions': {'minknow': {'full': '24.11.8'}},
        },
        'acquisitions': [
            {   # Calibration: protobuf JSON omits zero counts, so the yield summary is empty.
                'acquisition_run_info': {
                    'run_id': 'aaaa', 'state': 'ACQUISITION_FINISHED', 'stop_reason': 'STOPPED_PROTOCOL_ENDED',
                    'start_time': '2026-12-01T18:02:00.000000001Z', 'end_time': '2026-12-01T18:02:50.000000001Z',
                    'yield_summary': {},
                    'config_summary': {'purpose': 'CALIBRATION', 'channel_count': 512, 'sample_rate': 5000,
                                       'events_to_base_ratio': 0.0, 'basecalling_enabled': False},
                },
            },
            {
                'acquisition_run_info': {
                    'run_id': 'bbbb', 'state': 'ACQUISITION_FINISHED', 'stop_reason': 'STOPPED_PROTOCOL_ENDED',
                    'start_time': '2026-12-01T18:03:00.123456789Z', 'end_time': '2026-12-04T18:03:00.987654321Z',
                    'yield_summary': {
                        'read_count': '1000', 'basecalled_pass_read_count': '900', 'basecalled_fail_read_count': '100',
                        'basecalled_pass_bases': '9000000', 'basecalled_fail_bases': '1000000',
                    },
                    'config_summary': {'purpose': 'SEQUENCING', 'channel_count': 512, 'sample_rate': 5000,
                                       'events_to_base_ratio': 1.8, 'basecalling_enabled': True,
                                       'basecalling_model_version': 'dna_r10.4.1_e8.2_400bps_hac@v5.0.0'},
                },
            },
        ],
    }


def write(path, content):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        f.write(content)
    return path


def make_run(parent, run_id=GRIDION_RUN_ID, report=True, final_summary=True, sequencing_summary=True):
    run_dir = os.path.join(parent, run_id)
    flowcell, prid = run_id.split('_')[-2:]
    write(os.path.join(run_dir, 'upload_complete.json'), '{}')
    write(os.path.join(run_dir, f'sample_sheet_{flowcell}_20261201_1000_{prid}.csv'), SAMPLESHEET)
    # Non-canonical copies that must be ignored.
    write(os.path.join(run_dir, f'sample_sheet_{flowcell}_20261201_1000_{prid}.csv.bak'), SAMPLESHEET)
    write(os.path.join(run_dir, f'sample_sheet_{flowcell}_20261201_1000_{prid}_part_01.csv'), SAMPLESHEET)
    if final_summary:
        write(os.path.join(run_dir, f'final_summary_{flowcell}_{prid}_bbbb.txt'), FINAL_SUMMARY)
    if sequencing_summary:
        write(os.path.join(run_dir, f'sequencing_summary_{flowcell}_{prid}_bbbb.txt'), make_sequencing_summary())
    if report:
        write(os.path.join(run_dir, f'report_{flowcell}_20261201_1000_{prid}.json'), json.dumps(make_report()))
    # MinKNOW names per-barcode dirs after the alias when one is set.
    for d in ('fastq_pass/LIB001_PRJ_ONE', 'fastq_pass/barcode02', 'fastq_pass/barcode77', 'fastq_pass/unclassified'):
        write(os.path.join(run_dir, d, 'reads_0.fastq.gz'), '')
    return run_dir


def read_csv(path):
    with open(path, newline='') as f:
        return list(csv.DictReader(f))


class TestNanoporeDetection(unittest.TestCase):
    def test_run_id_models(self):
        self.assertEqual(core.get_instrument_info_by_sequencing_run_id(GRIDION_RUN_ID)['instrument_model'], 'GRIDION')
        self.assertEqual(core.get_instrument_info_by_sequencing_run_id(P2S_RUN_ID)['instrument_model'], 'PROMETHION')
        # P2 Solo positions are lettered (P2S_<serial>-A / -B), not numbered.
        self.assertEqual(core.get_instrument_info_by_sequencing_run_id("20260828_1544_P2S_00020-A_PAA00003_44eda675")['instrument_model'], 'PROMETHION')

    def test_find_runs(self):
        with tempfile.TemporaryDirectory() as tmp:
            make_run(tmp, GRIDION_RUN_ID)
            make_run(tmp, P2S_RUN_ID)
            found = {r['run_id']: r['instrument_model'] for r in core.find_runs({'run_parent_dirs': [tmp]})}
            self.assertEqual(found, {GRIDION_RUN_ID: 'GRIDION', P2S_RUN_ID: 'PROMETHION'})


class TestNanoporeSamplesheet(unittest.TestCase):
    def test_canonical_samplesheet_ignores_parts_and_backups(self):
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = make_run(tmp)
            path = nanopore.find_samplesheet(run_dir)
            self.assertIsNotNone(path)
            self.assertTrue(path.name.endswith('1a2b3c4d.csv'))

    def test_two_canonical_samplesheets_is_ambiguous(self):
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = make_run(tmp)
            write(os.path.join(run_dir, 'sample_sheet_other.csv'), SAMPLESHEET)
            with self.assertLogs(level='ERROR'):
                self.assertIsNone(nanopore.find_samplesheet(run_dir))

    def test_alias_split_on_first_underscore(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(os.path.join(tmp, 'sample_sheet.csv'), SAMPLESHEET)
            for model in ('GRIDION', 'PROMETHION'):
                rows = samplesheet.parse_samplesheet(path, 'NANOPORE', model)
                self.assertEqual([(r['library_id'], r['project_id']) for r in rows],
                                 [('LIB001', 'PRJ_ONE'), ('LIB002', 'PRJ_TWO_X'), (None, None)])


class TestNanoporeCollection(unittest.TestCase):
    def _collect(self, tmp, collect_fastq_stats=True, **make_kwargs):
        run_dir = make_run(os.path.join(tmp, 'runs'), **make_kwargs)
        run = {'run_id': GRIDION_RUN_ID, 'instrument_type': 'NANOPORE', 'instrument_model': 'GRIDION', 'run_dir': run_dir}
        config = {'output_directory': os.path.join(tmp, 'out'), 'project_id_translation': {'PRJ_ONE': 'P1'},
                  'collect_fastq_stats': collect_fastq_stats}
        self.assertTrue(core.collect_and_write_run(config, run))
        out = os.path.join(tmp, 'out', 'nanopore', GRIDION_RUN_ID)
        return {name: read_csv(os.path.join(out, f'{GRIDION_RUN_ID}_{name}.csv'))
                for name in ('run_summary', 'acquisitions', 'sequenced_libraries')}

    def test_run_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertLogs(level='WARNING'):  # NOPROJECT alias
                summary = self._collect(tmp)['run_summary']
            self.assertEqual(len(summary), 1)
            s = summary[0]
            self.assertEqual(s['instrument_id'], 'GXB99999')
            self.assertEqual(s['instrument_position'], 'X2')
            self.assertEqual(s['flowcell_id'], 'FAA00001')
            self.assertEqual(s['flowcell_product_code'], 'FLO-MIN114')
            self.assertEqual(s['flowcell_channel_count'], '512')
            self.assertEqual(s['experiment_name'], '20261201_EXP01')
            self.assertEqual(s['sequencing_kit'], 'SQK-RBK114-96')
            self.assertEqual(s['minknow_version'], '24.11.8')
            self.assertEqual(s['run_date'], '2026-12-01')
            self.assertEqual(s['timestamp_acquisition_started'], '2026-12-01 10:03:00.123456-08:00')
            # The QC acquisition's empty yield summary counts as zero.
            self.assertEqual(s['num_reads_total'], '1000')
            self.assertEqual(s['num_reads_passed_filter'], '900')
            self.assertEqual(s['yield_bases'], '9000000')
            self.assertEqual(s['yield_gigabases'], '0.009')

    def test_acquisitions(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertLogs(level='WARNING'):
                acqs = self._collect(tmp)['acquisitions']
            self.assertEqual([a['purpose'] for a in acqs], ['CALIBRATION', 'SEQUENCING'])
            qc, seq = acqs
            self.assertEqual(qc['num_reads_total'], '0')
            self.assertEqual(qc['percent_reads_passed_filter'], '')
            self.assertEqual(seq['num_reads_failed_filter'], '100')
            self.assertEqual(seq['num_reads_skipped'], '0')
            self.assertEqual(seq['num_bases_total'], '10000000')
            self.assertEqual(seq['percent_reads_passed_filter'], '90.0')
            self.assertEqual(seq['percent_bases_passed_filter'], '90.0')
            self.assertEqual(seq['timestamp_acquisition_ended'], '2026-12-04 18:03:00.987654+00:00')
            self.assertEqual(seq['basecalling_model_version'], 'dna_r10.4.1_e8.2_400bps_hac@v5.0.0')

    def test_sequenced_libraries_only_from_samplesheet(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertLogs(level='WARNING') as logs:
                libs = self._collect(tmp)['sequenced_libraries']
            self.assertTrue(any('samplesheet_alias_not_split' in m for m in logs.output))
            # barcode77 and unclassified have reads but aren't on the samplesheet; NOPROJECT has no project.
            self.assertEqual([(l['library_id'], l['project_id_samplesheet'], l['project_id_translated'], l['barcode'], l['fastq_dir_path'])
                              for l in libs],
                             [('LIB001', 'PRJ_ONE', 'P1', 'barcode01', 'fastq_pass/LIB001_PRJ_ONE'),
                              ('LIB002', 'PRJ_TWO_X', 'PRJ_TWO_X', 'barcode02', 'fastq_pass/barcode02')])
            self.assertTrue(all(l['sequencing_run_id'] == GRIDION_RUN_ID for l in libs))

    def test_library_read_stats_from_sequencing_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertLogs(level='WARNING'):
                libs = {l['library_id']: l for l in self._collect(tmp)['sequenced_libraries']}
            lib1, lib2 = libs['LIB001'], libs['LIB002']
            self.assertEqual((lib1['num_reads_passed_filter'], lib1['num_reads_failed_filter']), ('2', '1'))
            self.assertEqual((lib1['num_bases_passed_filter'], lib1['num_bases_failed_filter']), ('400', '50'))
            self.assertEqual(lib1['read_n50_passed_filter'], '300')
            self.assertEqual(lib1['mean_read_qscore_passed_filter'], '15.0')
            # Only failed reads: no N50 or mean qscore.
            self.assertEqual((lib2['num_reads_passed_filter'], lib2['num_reads_failed_filter'], lib2['num_bases_failed_filter']), ('0', '1', '20'))
            self.assertEqual((lib2['read_n50_passed_filter'], lib2['mean_read_qscore_passed_filter']), ('', ''))

    def test_barcode_without_reads_gets_zero_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(os.path.join(tmp, 'ss.txt'), make_sequencing_summary([('barcode01', 'TRUE', 10, 9.0)]))
            stats = nanopore.summarize_reads_by_barcode(path, {'barcode01', 'barcode02'})
            self.assertEqual(set(stats), {'barcode01'})
            self.assertEqual(stats['barcode01']['read_n50_passed_filter'], 10)

    def test_read_stats_opt_out(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertLogs(level='WARNING'):
                libs = self._collect(tmp, collect_fastq_stats=False)['sequenced_libraries']
            self.assertEqual([l['num_reads_passed_filter'] for l in libs], ['', ''])

    def test_missing_sequencing_summary_leaves_stats_blank(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertLogs(level='WARNING') as logs:
                libs = self._collect(tmp, sequencing_summary=False)['sequenced_libraries']
            self.assertTrue(any('failed_to_find_sequencing_summary' in m for m in logs.output))
            self.assertEqual(len(libs), 2)
            self.assertEqual([l['num_reads_passed_filter'] for l in libs], ['', ''])

    def test_sequencing_summary_missing_columns(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(os.path.join(tmp, 'ss.txt'), 'read_id\tchannel\nr1\t1\n')
            with self.assertLogs(level='ERROR'):
                self.assertIsNone(nanopore.summarize_reads_by_barcode(path))

    def test_missing_report_still_collects(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertLogs(level='WARNING') as logs:
                out = self._collect(tmp, report=False)
            self.assertTrue(any('failed_to_find_report_json' in m for m in logs.output))
            s = out['run_summary'][0]
            self.assertEqual(s['instrument_id'], 'GXB99999')
            self.assertEqual(s['num_reads_total'], '')
            self.assertEqual(out['acquisitions'], [])
            self.assertEqual(len(out['sequenced_libraries']), 2)

    def test_missing_final_summary_falls_back_to_report(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertLogs(level='WARNING'):
                s = self._collect(tmp, final_summary=False)['run_summary'][0]
            self.assertEqual(s['flowcell_id'], 'FAA00001')
            self.assertEqual(s['instrument_id'], '')
            self.assertEqual(s['protocol_run_id'], '1a2b3c4d-0000-0000-0000-000000000000')


if __name__ == '__main__':
    unittest.main()
