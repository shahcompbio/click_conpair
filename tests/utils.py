"""Simulated data for the tests."""

import numpy as np
import pysam

POSITIONS = range(1000, 61000, 500)


def write_markers(path):
    """Write markers, all of them are A or C."""
    path.write_text("".join(f"1 {i} A C 0.5\n" for i in POSITIONS))
    return str(path)


def simulate_bam(path, seed, depth=30):
    """Write an indexed bam, those with the same seed are of the same person."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "1", "LN": 70000}]}
    alleles = np.random.default_rng(seed).integers(0, 2, (len(POSITIONS), 2))

    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for position, genotype in zip(POSITIONS, alleles):
            for i in range(depth):
                read = pysam.AlignedSegment()
                read.query_name = f"{position}-{i}"
                read.query_sequence = "G" * 50 + "AC"[genotype[i % 2]] + "G" * 50
                read.query_qualities = pysam.qualitystring_to_array("I" * 101)
                read.flag = 0
                read.reference_id = 0
                read.reference_start = position - 51
                read.mapping_quality = 60
                read.cigarstring = "101M"
                bam.write(read)

    pysam.index(str(path))
    return str(path)
