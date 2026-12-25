# sequencing-runs-collector

Scans the output directories of Illumina (MiSeq, NextSeq 2000, MiSeq i100) and Oxford Nanopore (GridION, P2 Solo)
sequencers, and writes run and library-level data for each sequencing run to CSV files.

Full documentation is in [docs](docs/index.md), and is published to GitHub Pages.

# Installation
Depending on the deployment environment, it may make sense to create a conda or virtualenv. If doing so, ensure that the python version is >=3.10,<3.14.

```
conda create -n sequencing-runs-collector python=3.13 pip
conda activate sequencing-runs-collector
```

From the top-level of this repo, use pip to install the app module.

```
pip install .
```

If setting up a development environment, install the app module in 'editable' mode:

```
pip install -e .
```

## Config

A [config template](config-template.json) is provided in the repo. The config file should look like this:

```json
{
    "run_parent_dirs": [
	"/path/to/runs",
	"/path/to/more/runs"
    ],
    "project_id_translation_file": "project_id_translation.csv",
    "scan_interval_seconds": 10,
    "collect_fastq_stats": true,
    "num_fastq_stats_collection_processes": 16,
    "output_directory": "test_output"
}
```

An optional `project_id_translation_file` can be provided to translate from the project IDs in SampleSheet files to the project IDs to store in the database. If one is provided, it should be a two-column .csv file with the headers:

`samplesheet_project_id`
`translated_project_id`

For example:

```csv
samplesheet_project_id,translated_project_id
28,antibiotic_resistance
35,outbreak_investigation
48,emerging_pathogens
35,assay_development
```


## Usage

```
sequencing-runs-collector --config config.json          # run continuously
sequencing-runs-collector --config config.json --once   # run a single scan
collect-single-run --run-dir /path/to/run --dry-run     # collect one run, and print it as JSON
```

- [Configuration](docs/reference/configuration.md)
- [Output files](docs/reference/outputs.md)
- [Running as a service](docs/guides/service.md)

## Sequencing budget tracker

The collector can also produce the data files for the
[sequencing budget tracker site](https://github.com/BCCDC-PHL/sequencing-budget-tracker-site).
See [Feeding the budget tracker](docs/guides/budget-tracker.md).

## Development

```
pip install -e '.[dev,docs]'
./test.sh
mypy
mkdocs serve
```
