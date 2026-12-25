"""
Loading and checking the collector's config file.
"""

import csv
import json
import os

from typing import Any, Iterable, Union


def load_project_id_translation(path: Union[str, os.PathLike]) -> dict[str, str]:
    """
    Load the project ID translation file: a CSV with the columns
    `samplesheet_project_id` and `translated_project_id`.

    :param path: Path to the file
    :type path: Union[str, os.PathLike]
    :return: Translated project IDs, by samplesheet project ID
    :rtype: dict[str, str]
    :raises ValueError: If either column is missing.
    """
    translation = {}
    # 'utf-8-sig' also accepts the byte-order mark that Excel adds.
    with open(path, 'r', newline='', encoding='utf-8-sig') as f:
        reader = csv.DictReader(f)
        missing = {'samplesheet_project_id', 'translated_project_id'} - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing columns in {path}: {', '.join(sorted(missing))}")
        for row in reader:
            samplesheet_project_id = (row['samplesheet_project_id'] or '').strip()
            translated_project_id = (row['translated_project_id'] or '').strip()
            if samplesheet_project_id and translated_project_id:
                translation[samplesheet_project_id] = translated_project_id

    return translation


def _check_config(config: Any, required_keys: Iterable[str]) -> None:
    """
    :raises ValueError: If a required key is missing or empty, or a value has the wrong type.
    """
    if not isinstance(config, dict):
        raise ValueError("Config must be a JSON object")

    missing = [key for key in required_keys if not config.get(key)]
    if missing:
        raise ValueError(f"Missing required config keys: {', '.join(missing)}")

    # A single path would otherwise be read one character at a time.
    if not isinstance(config.get('run_parent_dirs', []), list):
        raise ValueError("run_parent_dirs must be a list")
    # The string "false" would otherwise count as true.
    if not isinstance(config.get('collect_fastq_stats', False), bool):
        raise ValueError("collect_fastq_stats must be true or false")
    num_processes = config.get('num_fastq_stats_collection_processes', 1)
    if type(num_processes) is not int or num_processes < 1:
        raise ValueError("num_fastq_stats_collection_processes must be a whole number, 1 or more")
    if not isinstance(config.get('budget_tracker') or {}, dict):
        raise ValueError("budget_tracker must be a JSON object")


def load_config(config_path: Union[str, os.PathLike], required_keys: Iterable[str] = ()) -> dict[str, Any]:
    """
    Load the app config from a JSON file, and the project ID translations from the
    `project_id_translation_file` that it refers to (if any).

    :param config_path: Path to config file
    :type config_path: Union[str, os.PathLike]
    :param required_keys: Keys that must be present, and not empty
    :type required_keys: Iterable[str]
    :return: App config, with the translations under `project_id_translation`
    :rtype: dict[str, Any]
    :raises OSError: If the config or the project ID translation file can't be read.
    :raises ValueError: If the config isn't valid JSON, or a value is missing or invalid.
    """
    with open(config_path, 'r') as f:
        config = json.load(f)
    _check_config(config, required_keys)

    config['project_id_translation'] = {}
    if config.get('project_id_translation_file'):
        config['project_id_translation'] = load_project_id_translation(config['project_id_translation_file'])

    return config
