"""
Small helpers shared by the rest of the package.
"""

import hashlib
import os
import re

from typing import Any, Optional, Union


def camel_to_snake(name: str) -> str:
    """
    Convert a CamelCase name to snake_case. See https://stackoverflow.com/a/1176023

    :param name: Name, e.g. `RunName`
    :type name: str
    :return: Converted name, e.g. `run_name`
    :rtype: str
    """
    name = re.sub('(.)([A-Z][a-z]+)', r'\1_\2', name)
    return re.sub('([a-z0-9])([A-Z])', r'\1_\2', name).lower()


def row2dict(row: Any) -> dict[str, Any]:
    """
    Convert an SQLAlchemy model instance to a dictionary. See https://stackoverflow.com/a/1960546

    :param row: Model instance
    :type row: Any
    :return: Values by column name
    :rtype: dict[str, Any]
    """
    d = {}
    for column in row.__table__.columns:
        d[column.name] = getattr(row, column.name)

    return d


def md5(file_path: Union[str, os.PathLike]) -> str:
    """
    Calculate MD5 checksum of a file. It's read in chunks, so it doesn't need to fit in memory.

    :param file_path: Path to the file.
    :type file_path: Union[str, os.PathLike]
    :return: MD5 checksum
    :rtype: str
    """
    file_hash = hashlib.md5()
    with open(file_path, 'rb') as f:
        while chunk := f.read(1024 * 1024):
            file_hash.update(chunk)

    return file_hash.hexdigest()


def to_int(value: Any) -> Optional[int]:
    """
    Convert a value to an integer, if possible.

    :param value: Value to convert
    :type value: Any
    :return: Integer, or None if the value is missing or isn't a number (including NaN).
    :rtype: Optional[int]
    """
    try:
        return int(value)
    except (TypeError, ValueError, OverflowError):
        return None


def to_float(value: Any) -> Optional[float]:
    """
    Convert a value to a float, if possible.

    :param value: Value to convert
    :type value: Any
    :return: Float, or None if the value is missing or isn't a number.
    :rtype: Optional[float]
    """
    try:
        return float(value)
    except (TypeError, ValueError, OverflowError):
        return None


def as_list(value: Any) -> list:
    """
    Get a list of an XML element's children. `xmltodict` only makes a list if there's
    more than one of them.

    :param value: Parsed element: a list, a single item, or None
    :type value: Any
    :return: List of items
    :rtype: list
    """
    if value is None:
        return []
    return value if isinstance(value, list) else [value]
