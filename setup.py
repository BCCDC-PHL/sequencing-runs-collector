from setuptools import setup, find_packages

setup(
    name='sequencing-runs-collector',
    version="0.1.0",
    description='Collects data from the output directories of Illumina and Oxford Nanopore sequencers',
    author='Dan Fornika',
    author_email='dan.fornika@bccdc.ca',
    url='https://github.com/BCCDC-PHL/sequencing-runs-collector',
    packages=find_packages(include=('sequencing_runs_collector', 'sequencing_runs_collector.*')),
    package_data={'sequencing_runs_collector': ['resources/*.json']},
    python_requires='>=3.10,<3.15',
    install_requires=[
        "jsonschema",
        "xmltodict==0.14.2",
        "interop==1.9.0",
        "pyfastx==2.2.0",
        "pytz==2023.3"
    ],
    extras_require={
        'dev': [
            "mypy",
        ],
        'docs': [
            "mkdocs>=1.6,<2",  # MkDocs 2 is announced as incompatible with existing themes and plugins
            "mkdocs-material>=9.5",
            "mkdocs-gen-files>=0.5",
            "mkdocstrings[python]>=0.26",
        ],
    },
    entry_points = {
        'console_scripts': [
            "sequencing-runs-collector = sequencing_runs_collector.__main__:main",
            "export-budget-tracker = sequencing_runs_collector.budget_tracker:main",
            "collect-single-run = sequencing_runs_collector.collect_single_run:main",
        ],
    }
)
