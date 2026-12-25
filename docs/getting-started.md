# Getting started

## Install

Python 3.10 to 3.13 is required. From the top level of the repo:

```
conda create -n sequencing-runs-collector python=3.13 pip
conda activate sequencing-runs-collector
pip install .
```

## Try it on one run

This collects a single run and prints it as JSON, without writing anything:

```
collect-single-run --run-dir /path/to/240101_VH00123_12_AAAAAAAM5 --dry-run --no-fastq-stats
```

`--no-fastq-stats` skips the per-library read counts and quality, which need every FASTQ file in the run to be read.

## Run a scan

Make a copy of `config-template.json`, and set `run_parent_dirs` and `output_directory`. The other settings are
described in [Configuration](reference/configuration.md). Then run a single scan:

```
sequencing-runs-collector --config config.json --once
```

Without `--once`, it keeps scanning until it's stopped. See [Running as a service](guides/service.md).
