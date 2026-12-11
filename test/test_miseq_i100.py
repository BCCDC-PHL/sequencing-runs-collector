import csv
import gzip
import os
import re
import tempfile
import textwrap
import unittest

import sequencing_runs_collector.core as core
import sequencing_runs_collector.illumina as illumina


I100_RUN_ID = "20261208_SH01373_0012_ASC2249259-SC3"

# Structure taken from a real i100 run; sample IDs and projects are made up.
I100_SAMPLESHEET = textwrap.dedent("""\
    [Header],
    FileFormatVersion,2
    RunName,SampleSheet-20261208-300cyc-SH01373
    InstrumentPlatform,MiSeqi100Series
    IndexOrientation,Forward
    AnalysisLocation,Local

    [Reads]
    Read1Cycles,151
    Read2Cycles,151
    Index1Cycles,10
    Index2Cycles,10

    [Sequencing_Settings]
    InputContainerIdentifier,SC2249259-SC3
    LibraryPrepKits,IlluminaDNAPrep

    [BCLConvert_Settings]
    SoftwareVersion,4.4.6
    AdapterRead1,CTGTCTCTTATACACATCT
    AdapterRead2,CTGTCTCTTATACACATCT
    OverrideCycles,R1:Y151;I1:I10;I2:I10;R2:Y151
    FastqCompressionFormat,gzip
    NoLaneSplitting,TRUE
    GenerateFastqcMetrics,TRUE

    [BCLConvert_Data]
    Sample_ID,Index,Index2
    TEST-001,AAAAAAAAAA,CCCCCCCCCC
    TEST-002,GGGGGGGGGG,TTTTTTTTTT
    ntc20261207,ACACACACAC,GTGTGTGTGT

    [Cloud_Settings]
    GeneratedVersion,2.9.0.202509222053

    [Cloud_Data]
    Sample_ID,ProjectName,LibraryName,LibraryPrepKitName,IndexAdapterKitName
    TEST-001,proj_a,TEST-001_AAAAAAAAAA_CCCCCCCCCC,IlluminaDNAPrep,IDT
    TEST-002,proj_b,TEST-002_GGGGGGGGGG_TTTTTTTTTT,IlluminaDNAPrep,IDT
    ntc20261207,proj_a,ntc20261207_ACACACACAC_GTGTGTGTGT,IlluminaDNAPrep,IDT
    """)

# Index reads come first on the i100.
I100_RUNINFO = (
    '<?xml version="1.0"?>\n'
    '<RunInfo Version="7"><Run Id="20261208_SH01373_0012_ASC2249259-SC3" Number="12">'
    '<Flowcell>BXD88311-2107_BXD88311-1519</Flowcell><Instrument>SH01373</Instrument>'
    '<Date>2026-12-08T20:40:30Z</Date><Reads>'
    '<Read Number="1" NumCycles="10" IsIndexedRead="Y" IsReverseComplement="N" IsPairedEndComplete="N"/>'
    '<Read Number="2" NumCycles="10" IsIndexedRead="Y" IsReverseComplement="N" IsPairedEndComplete="N"/>'
    '<Read Number="3" NumCycles="151" IsIndexedRead="N" IsReverseComplement="N" IsPairedEndComplete="N"/>'
    '<Read Number="4" NumCycles="151" IsIndexedRead="N" IsReverseComplement="N" IsPairedEndComplete="Y"/>'
    '</Reads></Run></RunInfo>\n'
)


# First rows of a real i100 Analysis/1/Data/logs/dragen_events.csv. DRAGEN starts
# twice: once for BCL conversion, then again for FASTQC.
I100_DRAGEN_EVENTS = textwrap.dedent("""\
    time,label
    2026-12-05 04:14:30,DRAGEN START
    2026-12-05 04:14:31,POPULATE_READ_GROUP_LIST START
    2026-12-05 04:14:45,BCL CONVERSION START
    2026-12-05 04:16:27,BCL CONVERSION STOP
    2026-12-05 04:16:27,DRAGEN STOP
    2026-12-05 04:16:55,DRAGEN START
    2026-12-05 04:16:55,FASTQC_READ_LEN_ESTIMATION START
    """)


def _write(path, content):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        f.write(content)


def _write_fastq_gz(path, num_reads):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(path, 'wt') as f:
        for i in range(num_reads):
            f.write(f"@r{i}\n{'ACGT' * 10}\n+\n{'I' * 40}\n")


def make_i100_run(parent_dir):
    run_dir = os.path.join(parent_dir, I100_RUN_ID)
    _write(os.path.join(run_dir, 'RunInfo.xml'), I100_RUNINFO)
    _write(os.path.join(run_dir, 'SampleSheet.csv'), I100_SAMPLESHEET)
    _write(os.path.join(run_dir, 'upload_complete.json'), '{}')
    analysis_dir = os.path.join(run_dir, 'Analysis', '1')
    _write(os.path.join(analysis_dir, 'inputs', 'SampleSheet.csv'), I100_SAMPLESHEET)
    _write(os.path.join(analysis_dir, 'Data', 'logs', 'dragen_events.csv'), I100_DRAGEN_EVENTS)
    fastq_dir = os.path.join(analysis_dir, 'Data', 'BCLConvert', 'fastq')
    for name, sample_num, num_reads in [('Undetermined', 0, 1), ('TEST-001', 1, 3), ('TEST-002', 2, 5), ('ntc20261207', 3, 0)]:
        for read in ('R1', 'R2'):
            _write_fastq_gz(os.path.join(fastq_dir, f"{name}_S{sample_num}_L001_{read}_001.fastq.gz"), num_reads)
    # Per-sample report dirs alongside fastq/, as on the real instrument
    os.makedirs(os.path.join(analysis_dir, 'Data', 'BCLConvert', 'TEST-001'))
    return run_dir


class TestI100Detection(unittest.TestCase):
    def test_run_id_detected_as_i100(self):
        info = core.get_instrument_info_by_sequencing_run_id(I100_RUN_ID)
        self.assertEqual(info, {'instrument_type': 'ILLUMINA', 'instrument_model': 'MISEQ_I100', 'instrument_id': 'SH01373'})
        self.assertEqual(core.run_id_to_date(I100_RUN_ID), '2026-12-08')

    def test_other_run_ids_not_detected_as_i100(self):
        for run_id in ["240101_VH00123_12_AAAAAAAM5", "240101_M00123_0012_000000000-ABCDE", "20240101_1200_X1_FAX12345_abcd1234"]:
            self.assertIsNone(re.match(illumina.MISEQ_I100_RUN_ID_REGEX, run_id), run_id)
            self.assertNotEqual(core.get_instrument_info_by_sequencing_run_id(run_id)['instrument_model'], 'MISEQ_I100')

    def test_find_runs(self):
        with tempfile.TemporaryDirectory() as tmp:
            make_i100_run(tmp)
            runs = [r for r in core.scan({'run_parent_dirs': [tmp]}) if r]
        self.assertEqual([(r['run_id'], r['instrument_model']) for r in runs], [(I100_RUN_ID, 'MISEQ_I100')])


class TestDragenStart(unittest.TestCase):
    def test_missing_or_unusable_events_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.assertIsNone(illumina._get_first_dragen_start(os.path.join(tmp, 'missing.csv')))
            path = os.path.join(tmp, 'events.csv')
            _write(path, "time,label\n2026-12-05 04:14:45,BCL CONVERSION START\n")
            self.assertIsNone(illumina._get_first_dragen_start(path))

    def test_nextseq_uses_first_dragen_start(self):
        with tempfile.TemporaryDirectory() as tmp:
            _write(os.path.join(tmp, 'Data', 'dmx_dragen_events.csv'), I100_DRAGEN_EVENTS)
            ts = illumina.get_demultiplexing_start_timestamp("240101_VH00123_12_AAAAAAAM5", tmp, 'NEXTSEQ')
            self.assertEqual(ts, '2026-12-05 04:14:30')


class TestI100Collection(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.run_dir = make_i100_run(self.tmp.name)
        self.run = {'run_id': I100_RUN_ID, 'instrument_type': 'ILLUMINA', 'instrument_model': 'MISEQ_I100', 'run_dir': self.run_dir}
        self.config = {
            'output_directory': os.path.join(self.tmp.name, 'out'),
            'collect_fastq_stats': True,
            'num_fastq_stats_collection_processes': 1,
            'project_id_translation': {'proj_a': 'translated_a'},
        }

    def tearDown(self):
        self.tmp.cleanup()

    def test_runinfo_with_index_reads_first(self):
        info = illumina.get_runinfo(self.run_dir)
        self.assertEqual((info['num_cycles_r1'], info['num_cycles_r2']), (151, 151))

    def test_collect_run(self):
        # There's no InterOp in the synthetic run, so this also checks that an
        # InterOp failure doesn't stop the rest of the run from being collected.
        collected = core.collect_illumina_run(self.config, self.run)

        self.assertEqual(collected['sequencing_run_id'], I100_RUN_ID)
        self.assertEqual(collected['instrument_id'], 'SH01373')
        self.assertEqual(collected['run_date'], '2026-12-08')
        self.assertEqual(collected['flowcell_id'], 'ASC2249259-SC3')
        self.assertEqual(collected['experiment_name'], 'SampleSheet-20261208-300cyc-SH01373')
        self.assertEqual((collected['num_cycles_r1'], collected['num_cycles_r2']), (151, 151))

        self.assertEqual(len(collected['demultiplexings']), 1)
        demux = collected['demultiplexings'][0]
        self.assertEqual(demux['demultiplexing_id'], f"{I100_RUN_ID}-DEMUX-1")
        # The first DRAGEN START (BCL conversion), not the later FASTQC one
        self.assertEqual(demux['timestamp_demultiplexing_started'], '2026-12-05 04:14:30')
        self.assertEqual(demux['samplesheet_path'], os.path.join('Analysis', '1', 'inputs', 'SampleSheet.csv'))
        self.assertEqual(demux['fastq_dir_path'], os.path.join('Analysis', '1', 'Data', 'BCLConvert', 'fastq'))

        libs = {lib['library_id']: lib for lib in demux['sequenced_libraries']}
        self.assertEqual(set(libs), {'TEST-001', 'TEST-002', 'ntc20261207'})
        lib = libs['TEST-001']
        self.assertEqual(lib['project_id_samplesheet'], 'proj_a')
        self.assertEqual(lib['project_id_translated'], 'translated_a')
        self.assertEqual(libs['TEST-002']['project_id_translated'], 'proj_b')
        self.assertEqual((lib['index'], lib['index2']), ('AAAAAAAAAA', 'CCCCCCCCCC'))
        self.assertEqual(lib['fastq_filename_r1'], 'TEST-001_S1_L001_R1_001.fastq.gz')
        self.assertEqual(lib['fastq_filename_r2'], 'TEST-001_S1_L001_R2_001.fastq.gz')
        self.assertEqual(lib['sample_number'], 1)
        self.assertEqual(lib['num_reads'], 6)
        self.assertEqual(libs['TEST-002']['num_reads'], 10)
        self.assertEqual(lib['q30_percent'], 100.0)
        # Empty FASTQs (e.g. a clean NTC) shouldn't break stats collection
        self.assertEqual(libs['ntc20261207']['num_reads'], 0)

    def test_collect_and_write_run(self):
        self.assertTrue(core.collect_and_write_run(self.config, self.run))
        run_out = os.path.join(self.config['output_directory'], 'illumina', I100_RUN_ID)
        demux_id = f"{I100_RUN_ID}-DEMUX-1"
        libs_csv = os.path.join(run_out, 'demultiplexings', demux_id, f"{demux_id}_sequenced_libraries.csv")
        with open(libs_csv) as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(sorted(r['library_id'] for r in rows), ['TEST-001', 'TEST-002', 'ntc20261207'])
        self.assertTrue(os.path.exists(os.path.join(run_out, f"{I100_RUN_ID}_run_summary.csv")))


class TestCollectSingleRunOutputDir(unittest.TestCase):
    def _relative_files(self, root):
        found = set()
        for dirpath, _, filenames in os.walk(root):
            for filename in filenames:
                found.add(os.path.relpath(os.path.join(dirpath, filename), root))
        return found

    def _run_cli(self, argv):
        import sys
        from unittest import mock
        import sequencing_runs_collector.collect_single_run as collect_single_run
        with mock.patch.object(sys, 'argv', ['collect-single-run'] + argv):
            with self.assertRaises(SystemExit) as exit_info:
                collect_single_run.main()
        return exit_info.exception.code

    def test_output_dir_gets_run_files_directly(self):
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = make_i100_run(os.path.join(tmp, 'runs'))
            run = {'run_id': I100_RUN_ID, 'instrument_type': 'ILLUMINA', 'instrument_model': 'MISEQ_I100', 'run_dir': run_dir}

            daemon_out = os.path.join(tmp, 'daemon_out')
            daemon_config = {'output_directory': daemon_out, 'collect_fastq_stats': True, 'num_fastq_stats_collection_processes': 1}
            self.assertTrue(core.collect_and_write_run(daemon_config, run))
            daemon_run_out = os.path.join(daemon_out, 'illumina', I100_RUN_ID)

            cli_out = os.path.join(tmp, 'new', 'cli_out')  # doesn't exist yet: should be created
            # FASTQ stats are on by default for single-run collection
            self.assertEqual(self._run_cli(['--run-dir', run_dir, '--output-dir', cli_out, '--fastq-stats-processes', '1']), 0)

            # Same files as the daemon's per-run folder, but directly in the given dir.
            cli_files = self._relative_files(cli_out)
            self.assertIn(f"{I100_RUN_ID}_run_summary.csv", cli_files)
            self.assertEqual(cli_files, self._relative_files(daemon_run_out))
            for rel in cli_files:
                with open(os.path.join(cli_out, rel)) as a, open(os.path.join(daemon_run_out, rel)) as b:
                    self.assertEqual(a.read(), b.read(), rel)
            self.assertEqual(os.listdir(os.path.dirname(cli_out)), ['cli_out'])  # no leftover tmp dir

            # A non-empty output dir is refused (nothing overwritten).
            self.assertEqual(self._run_cli(['--run-dir', run_dir, '--output-dir', cli_out]), 1)

    def test_existing_empty_output_dir_is_accepted(self):
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = make_i100_run(os.path.join(tmp, 'runs'))
            cli_out = os.path.join(tmp, 'empty_out')
            os.makedirs(cli_out)
            self.assertEqual(self._run_cli(['--run-dir', run_dir, '-o', cli_out]), 0)
            self.assertIn(f"{I100_RUN_ID}_run_summary.csv", os.listdir(cli_out))


    def _libraries_csv(self, out_dir):
        demux_id = f"{I100_RUN_ID}-DEMUX-1"
        path = os.path.join(out_dir, 'demultiplexings', demux_id, f"{demux_id}_sequenced_libraries.csv")
        with open(path) as f:
            return {row['library_id']: row for row in csv.DictReader(f)}

    def test_fastq_stats_default_and_opt_out(self):
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = make_i100_run(os.path.join(tmp, 'runs'))

            with_stats = os.path.join(tmp, 'with_stats')
            self.assertEqual(self._run_cli(['--run-dir', run_dir, '-o', with_stats, '--fastq-stats-processes', '1']), 0)
            libs = self._libraries_csv(with_stats)
            self.assertEqual(libs['TEST-001']['num_reads'], '6')
            self.assertEqual(libs['TEST-001']['q30_percent'], '100.0')
            self.assertNotEqual(libs['TEST-001']['fastq_md5_r1'], '')

            without_stats = os.path.join(tmp, 'without_stats')
            self.assertEqual(self._run_cli(['--run-dir', run_dir, '-o', without_stats, '--no-fastq-stats']), 0)
            libs = self._libraries_csv(without_stats)
            self.assertEqual(libs['TEST-001']['num_reads'], '')
            # FASTQ filenames are still recorded without stats
            self.assertEqual(libs['TEST-001']['fastq_filename_r1'], 'TEST-001_S1_L001_R1_001.fastq.gz')


if __name__ == '__main__':
    unittest.main()
