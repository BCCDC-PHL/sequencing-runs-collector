import datetime
import gzip
import json
import os
import tempfile
import textwrap
import unittest

from pathlib import Path
from unittest import mock

import sequencing_runs_collector.core as core
import sequencing_runs_collector.illumina as illumina
import sequencing_runs_collector.parsers.nanopore as nanopore_parser
import sequencing_runs_collector.parsers.samplesheet as samplesheet


NEXTSEQ_RUN_ID = "240101_VH00123_12_AAAAAAAM5"
MISEQ_RUN_ID = "240101_M00123_0012_000000000-ABCDE"


def write(path, content, mode='w'):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, mode) as f:
        f.write(content)
    return path


def runinfo_xml(reads):
    read_elems = "".join(
        f'<Read Number="{n}" NumCycles="{c}" IsIndexedRead="{"Y" if idx else "N"}"/>'
        for n, c, idx in reads
    )
    return (
        '<?xml version="1.0"?>\n'
        '<RunInfo Version="2"><Run Id="x" Number="1"><Date>1/1/2024</Date>'
        f'<Reads>{read_elems}</Reads></Run></RunInfo>\n'
    )


class TestNextSeqSamplesheet(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.path = write(os.path.join(self.tmp.name, "SampleSheet.csv"), textwrap.dedent("""\
            [Header],,
            FileFormatVersion,2,
            RunName,my-run,
            ,,
            [Reads],,
            Read1Cycles,151,
            Read2Cycles,151,
            ,,
            [BCLConvert_Settings],,
            SoftwareVersion,3.10.12,
            AdapterRead1,CTGTCTCTTATACACATCT,
            OverrideCycles,Y151;I10;Y151,
            ,,
            [BCLConvert_Data],,
            Sample_ID,Index,Index2
            LIB-1,ACGTACGTAC,
            LIB-2,TTTTACGTAC,
            ,,
            [Cloud_Data],,
            Sample_ID,ProjectName,
            LIB-1,proj1,
            LIB-2,proj2,
            """))

    def tearDown(self):
        self.tmp.cleanup()

    def test_all_bclconvert_settings_are_kept(self):
        parsed = samplesheet.parse_samplesheet(self.path, "ILLUMINA", "NEXTSEQ")
        settings = parsed['bclconvert_settings']
        self.assertEqual(settings.get('software_version'), '3.10.12')
        self.assertEqual(settings.get('adapter_read1'), 'CTGTCTCTTATACACATCT')
        self.assertEqual(settings.get('override_cycles'), 'Y151;I10;Y151')

    def test_single_index_rows_parse(self):
        parsed = samplesheet.parse_samplesheet(self.path, "ILLUMINA", "NEXTSEQ")
        libs = samplesheet.samplesheet_to_sequenced_libraries(parsed, "NEXTSEQ")
        by_id = {lib['library_id']: lib for lib in libs}
        self.assertEqual(set(by_id), {'LIB-1', 'LIB-2'})
        self.assertEqual(by_id['LIB-1']['index'], 'ACGTACGTAC')
        self.assertIsNone(by_id['LIB-1']['index2'])
        self.assertEqual(by_id['LIB-2']['project_id_samplesheet'], 'proj2')


class TestMiSeqSamplesheet(unittest.TestCase):
    def test_data_section_without_sample_name_or_with_blank_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(os.path.join(tmp, "SampleSheetUsed.csv"), textwrap.dedent("""\
                [Header]
                Experiment Name,exp1
                [Reads]
                151
                151
                [Settings]
                [Data]
                Sample_ID,Sample_Project,index,index2
                LIB_1,42,ACGT,TTTT
                ,42,ACGT,TTTT
                """))
            parsed = samplesheet.parse_samplesheet(path, "ILLUMINA", "MISEQ")
            libs = samplesheet.samplesheet_to_sequenced_libraries(parsed, "MISEQ")
            self.assertEqual([lib['library_id'] for lib in libs], ['LIB-1'])

    def test_no_data_section(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(os.path.join(tmp, "SampleSheetUsed.csv"), "[Header]\nExperiment Name,exp1\n[Reads]\n151\n[Settings]\n[Data]\n")
            parsed = samplesheet.parse_samplesheet(path, "ILLUMINA", "MISEQ")
            self.assertEqual(parsed['data'], [])


class TestRunInfoCycles(unittest.TestCase):
    def _cycles(self, run_id, reads):
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = os.path.join(tmp, run_id)
            write(os.path.join(run_dir, "RunInfo.xml"), runinfo_xml(reads))
            return illumina.get_runinfo(run_dir)

    def test_dual_index(self):
        info = self._cycles(NEXTSEQ_RUN_ID, [(1, 151, False), (2, 10, True), (3, 10, True), (4, 151, False)])
        self.assertEqual((info['num_cycles_r1'], info['num_cycles_r2']), (151, 151))

    def test_single_index(self):
        info = self._cycles(MISEQ_RUN_ID, [(1, 251, False), (2, 8, True), (3, 251, False)])
        self.assertEqual((info['num_cycles_r1'], info['num_cycles_r2']), (251, 251))

    def test_single_end(self):
        info = self._cycles(NEXTSEQ_RUN_ID, [(1, 76, False), (2, 10, True)])
        self.assertEqual((info['num_cycles_r1'], info['num_cycles_r2']), (76, None))

    def test_missing_runinfo(self):
        with tempfile.TemporaryDirectory() as tmp:
            info = illumina.get_runinfo(os.path.join(tmp, NEXTSEQ_RUN_ID))
        self.assertEqual(info, {'num_cycles_r1': None, 'num_cycles_r2': None})


class TestFastq(unittest.TestCase):
    def test_library_id_prefix_does_not_collide(self):
        with tempfile.TemporaryDirectory() as tmp:
            for name in ["ABC_2_S1_L001_R1_001.fastq.gz", "ABC_S2_L001_R1_001.fastq.gz", "XYZ_S3_R1_001.fastq.gz"]:
                write(os.path.join(tmp, name), "")
            self.assertEqual(os.path.basename(illumina.find_fastq_for_library(tmp, "ABC", "R1")), "ABC_S2_L001_R1_001.fastq.gz")
            self.assertEqual(os.path.basename(illumina.find_fastq_for_library(tmp, "ABC_2", "R1")), "ABC_2_S1_L001_R1_001.fastq.gz")
            # No-lane-splitting filenames are matched too
            self.assertEqual(os.path.basename(illumina.find_fastq_for_library(tmp, "XYZ", "R1")), "XYZ_S3_R1_001.fastq.gz")
            self.assertIsNone(illumina.find_fastq_for_library(tmp, "ABC", "R2"))

    def test_stats_short_reads_and_corrupt_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            good = os.path.join(tmp, "good.fastq.gz")
            with gzip.open(good, 'wt') as f:
                # 10bp read, all Q40 ('I'): last-25 window is only 10 bases long
                f.write("@r1\nACGTACGTAC\n+\nIIIIIIIIII\n")
            stats = illumina.get_fastq_stats(good, "LIB", "R1")['fastq_stats']
            self.assertEqual(stats['num_reads_r1'], 1)
            self.assertEqual(stats['q30_percent_r1'], 100.0)
            self.assertEqual(stats['q30_percent_last_25_bases_r1'], 100.0)

            bad = write(os.path.join(tmp, "bad.fastq.gz"), b"\x1f\x8b\x08\x00not really gzip", mode='wb')
            result = illumina.get_fastq_stats(bad, "LIB", "R2")
            self.assertIn('fastq_stats', result)
            self.assertIsNone(result['fastq_stats']['num_reads_r2'])


class TestNanoporeParsers(unittest.TestCase):
    def test_minknow_timestamp(self):
        ts = nanopore_parser._parse_minknow_timestamp("2024-01-02T03:04:05.123456789Z")
        self.assertEqual(ts, datetime.datetime(2024, 1, 2, 3, 4, 5, 123456, tzinfo=datetime.timezone.utc))
        self.assertIsNotNone(nanopore_parser._parse_minknow_timestamp("2024-01-02T03:04:05Z"))
        self.assertIsNone(nanopore_parser._parse_minknow_timestamp(None))

    def test_acquisition_end_time_uses_end_time(self):
        report = {'acquisitions': [{'acquisition_run_info': {
            'run_id': 'a1',
            'start_time': '2024-01-01T00:00:00.000000001Z',
            'end_time': '2024-01-03T12:00:00.500000001Z',
            'yield_summary': {
                'read_count': '10', 'basecalled_pass_read_count': '8', 'basecalled_skipped_read_count': '0',
                'basecalled_pass_bases': '800', 'basecalled_fail_bases': '200',
            },
            'startup_state': 'a', 'state': 'b', 'finishing_state': 'c', 'stop_reason': 'd',
            'config_summary': {
                'basecalling_config_filename': 'x.cfg', 'purpose': 'sequencing_run',
                'events_to_base_ratio': '1.8', 'sample_rate': '5000', 'channel_count': '512',
            },
        }}]}
        acq = nanopore_parser.collect_acquisition_runs_from_run_report(report)[0]
        utc = datetime.timezone.utc
        self.assertEqual(acq['timestamp_acquisition_started'], str(datetime.datetime(2024, 1, 1, 0, 0, 0, 0, tzinfo=utc)))
        # Previously the end timestamp was built from the start time's date/time.
        self.assertEqual(acq['timestamp_acquisition_ended'], str(datetime.datetime(2024, 1, 3, 12, 0, 0, 500000, tzinfo=utc)))
        self.assertEqual(acq['channel_count'], 512)

    def test_final_summary_bools_and_missing_fields(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(os.path.join(tmp, "final_summary.txt"), "instrument=GXB01\nbasecalling_enabled=0\nnot a key value line\n")
            parsed = nanopore_parser.parse_final_summary(path)
            self.assertIs(parsed['basecalling_enabled'], False)
            self.assertEqual(parsed['instrument_id'], 'GXB01')
            self.assertIsNone(parsed['flowcell_id'])


class TestCollectAndWriteRun(unittest.TestCase):
    def _run(self, tmp):
        return {'run_id': NEXTSEQ_RUN_ID, 'instrument_type': 'ILLUMINA', 'instrument_model': 'NEXTSEQ', 'run_dir': os.path.join(tmp, NEXTSEQ_RUN_ID)}

    def test_failure_leaves_no_output_dir(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = {'output_directory': os.path.join(tmp, 'out')}
            with mock.patch.object(core, 'collect_illumina_run', return_value={'sequencing_run_id': NEXTSEQ_RUN_ID, 'demultiplexings': []}), \
                 mock.patch.object(core, 'write_collected_illumina_run', side_effect=RuntimeError("disk full")):
                self.assertFalse(core.collect_and_write_run(config, self._run(tmp)))
            self.assertEqual(os.listdir(os.path.join(tmp, 'out', 'illumina')), [])

    def test_collect_exception_is_contained(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = {'output_directory': os.path.join(tmp, 'out')}
            with mock.patch.object(core, 'collect_illumina_run', side_effect=FileNotFoundError("RunInfo.xml")):
                self.assertFalse(core.collect_and_write_run(config, self._run(tmp)))

    def test_success_writes_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = {'output_directory': os.path.join(tmp, 'out')}
            collected = {'sequencing_run_id': NEXTSEQ_RUN_ID, 'demultiplexings': []}
            with mock.patch.object(core, 'collect_illumina_run', return_value=collected):
                self.assertTrue(core.collect_and_write_run(config, self._run(tmp)))
            self.assertEqual(os.listdir(os.path.join(tmp, 'out', 'illumina')), [NEXTSEQ_RUN_ID])
            self.assertTrue(os.path.exists(os.path.join(tmp, 'out', 'illumina', NEXTSEQ_RUN_ID, f"{NEXTSEQ_RUN_ID}_run_summary.csv")))


class TestFindRuns(unittest.TestCase):
    def test_only_complete_known_runs_are_found(self):
        with tempfile.TemporaryDirectory() as tmp:
            write(os.path.join(tmp, NEXTSEQ_RUN_ID, "upload_complete.json"), "{}")
            write(os.path.join(tmp, MISEQ_RUN_ID, "RunInfo.xml"), "")  # not upload-complete
            write(os.path.join(tmp, "not_a_run", "upload_complete.json"), "{}")
            runs = [r for r in core.scan({'run_parent_dirs': [tmp]}) if r]
            self.assertEqual([r['run_id'] for r in runs], [NEXTSEQ_RUN_ID])


if __name__ == '__main__':
    unittest.main()
