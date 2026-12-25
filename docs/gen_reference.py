"""
Generate the command line and Python API pages of the docs. Run by the
mkdocs-gen-files plugin (see mkdocs.yml); nothing is written to the repo.
"""

import argparse
import pkgutil

import mkdocs_gen_files

import sequencing_runs_collector.__main__ as service
import sequencing_runs_collector.budget_tracker as budget_tracker
import sequencing_runs_collector.collect_single_run as collect_single_run
import sequencing_runs_collector.parsers as parsers

PACKAGE = 'sequencing_runs_collector'


def option_table(parser: argparse.ArgumentParser) -> str:
    """Make a table of a parser's options."""
    lines = ['| Option | Description |', '|---|---|']
    for action in parser._actions:
        names = ', '.join(f"`{name}`" for name in action.option_strings)
        description = (action.help or '').replace('|', '\\|').replace('<', '&lt;')
        if action.required:
            description += ' **(required)**'
        if action.choices:
            description += ' One of ' + ', '.join(f"`{choice}`" for choice in action.choices)
        lines.append(f"| {names} | {description} |")
    return '\n'.join(lines)


with mkdocs_gen_files.open('reference/cli.md', 'w') as f:
    f.write('# Command line\n')
    for module in (service, collect_single_run, budget_tracker):
        parser = module.make_parser()
        f.write(f"\n## {parser.prog}\n\n{parser.description}\n\n{option_table(parser)}\n")

for name in ('core', 'illumina', 'nanopore', 'budget_tracker', 'config', 'jsonl_logging', 'util'):
    with mkdocs_gen_files.open(f"reference/api/{name}.md", 'w') as f:
        f.write(f"# {name}\n\n::: {PACKAGE}.{name}\n    options:\n      show_root_heading: false\n")

with mkdocs_gen_files.open('reference/api/parsers.md', 'w') as f:
    f.write('# parsers\n')
    for module_info in pkgutil.iter_modules(parsers.__path__):
        f.write(f"\n## {module_info.name}\n\n::: {PACKAGE}.parsers.{module_info.name}\n    options:\n      show_root_heading: false\n      heading_level: 3\n")
