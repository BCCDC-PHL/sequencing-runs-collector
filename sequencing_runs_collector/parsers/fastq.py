"""
Basic statistics for a single FASTQ file. Not currently used by the collector.
"""

from typing import Optional, Union

import pyfastx


def collect_fastq_stats(fastq_path: str) -> dict[str, Union[int, float, None]]:
    """
    Collect a set of statistics from a fastq file.

    :param fastq_path: Path to the FASTQ file
    :type fastq_path: str
    :return: Read and base counts, and read lengths. The mean and minimum length are None if there are no reads.
    :rtype: dict[str, Union[int, float, None]]
    """
    total_reads = 0
    total_bases = 0
    num_bases_greater_or_equal_to_q30 = 0
    min_read_length: Optional[int] = None
    max_read_length = 0

    fq = pyfastx.Fastx(fastq_path)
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
        'total_reads': total_reads,
        'total_bases': total_bases,
        'num_bases_greater_or_equal_to_q30': num_bases_greater_or_equal_to_q30,
        'mean_read_length': total_bases / total_reads if total_reads else None,
        'max_read_length': max_read_length,
        'min_read_length': min_read_length,
    }

    return stats
