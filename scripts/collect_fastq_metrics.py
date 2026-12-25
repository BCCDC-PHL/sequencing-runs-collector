#!/usr/bin/env python3
"""
Print basic statistics for a FASTQ file, as JSON.
"""

import argparse
import hashlib
import json
import os

import pyfastx


def md5(file_path: str) -> str:
    """
    Calculate the MD5 checksum of a file.

    :param file_path: Path to the file
    :type file_path: str
    :return: MD5 checksum
    :rtype: str
    """
    file_hash = hashlib.md5()
    with open(file_path, 'rb') as f:
        while chunk := f.read(1024 * 1024):
            file_hash.update(chunk)

    return file_hash.hexdigest()


def main(args: argparse.Namespace) -> None:
    """
    Collect statistics for the FASTQ file, and print them.

    :param args: Parsed command-line arguments
    :type args: argparse.Namespace
    :return: None
    :rtype: None
    """
    filename = os.path.basename(args.fastq)
    md5_checksum = md5(args.fastq)
    total_reads = 0
    total_bases = 0
    num_bases_greater_or_equal_to_q30 = 0
    min_read_length = None
    max_read_length = 0
    file_stats = os.stat(args.fastq)
    file_size_bytes = file_stats.st_size
    fq = pyfastx.Fastx(args.fastq)
    
    for name, seq, qual, comment in fq:
        read_length = len(seq)
        if min_read_length is None or read_length < min_read_length:
            min_read_length = read_length
        if read_length > max_read_length:
            max_read_length = read_length
        total_reads += 1
        total_bases += read_length
        for q in qual:
            phred = ord(q) - 33
            if phred >= 30:
                num_bases_greater_or_equal_to_q30 += 1

    stats = {
        'filename': filename,
        'md5_checksum': md5_checksum,
        'size_bytes': file_size_bytes,
        'total_reads': total_reads,
        'total_bases': total_bases,
        'num_bases_greater_or_equal_to_q30': num_bases_greater_or_equal_to_q30,
        'mean_read_length': total_bases / total_reads if total_reads else None,
        'max_read_length': max_read_length,
        'min_read_length': min_read_length,
    }

    print(json.dumps(stats, indent=2))

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('fastq')
    args = parser.parse_args()
    main(args)
