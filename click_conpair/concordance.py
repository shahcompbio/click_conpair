"""
Concordance and contamination between samples.

Every target is compared to every reference with the rules of Conpair (Bergmann et al.
2016), implemented from the publication:

- Concordance: percentage of the markers that are homozygous in the reference where the
  target has the same genotype.
- Contamination: fraction of the reads that are from another person. The reference is
  estimated on its own, the target using the markers homozygous in the reference.
"""

from collections import namedtuple
from os.path import basename
from os.path import join
import os
import struct
import sys
import tempfile

import numpy as np
import pysam

BASES = "ACGT"
COLUMNS = ["TARGET", "REFERENCE", "CONCORDANCE", "MARKERS"]
COLUMNS += ["REFERENCE_CONTAM", "TARGET_CONTAM"]

# unmapped, secondary, failed QC, duplicate and supplementary reads
SKIP_FLAGS = 0x4 | 0x100 | 0x200 | 0x400 | 0x800

# genotypes of a marker, in the order of the arrays with their probabilities
HOM_REF, HET, HOM_ALT = range(3)

# log probability of reading an allele that is there, and one that isn't, by quality
ERROR = 10 ** (-np.arange(256) / 10)
LOG_RIGHT = np.log(np.maximum(1 - ERROR, 1e-300))
LOG_WRONG = np.log(ERROR)

Marker = namedtuple("Marker", "chrom pos ref alt ref_frequency")

# genotypes: by marker, only those with enough reads
# qualities: by marker, base qualities of the reads with the ref and with the alt
Sample = namedtuple("Sample", "genotypes qualities")


def load_markers(path):
    """Load a Conpair markers file: chrom, 1-based position, ref, alt, frequency."""
    with open(path, encoding="utf-8") as f:
        return [
            Marker(i[0], int(i[1]), i[2], i[3], float(i[4]))
            for i in map(str.split, f)
            if i
        ]


def get_population(ref_frequency):
    """Get frequency of each genotype in the population."""
    alt_frequency = 1 - ref_frequency
    return np.array(
        [ref_frequency**2, 2 * ref_frequency * alt_frequency, alt_frequency**2]
    )


def get_log_likelihoods(ref_qualities, alt_qualities):
    """Get log likelihood of each genotype given the qualities of the reads."""
    ref = np.frombuffer(ref_qualities, np.uint8)
    alt = np.frombuffer(alt_qualities, np.uint8)
    return np.array(
        [
            LOG_RIGHT[ref].sum() + LOG_WRONG[alt].sum(),
            np.log(0.5) * (len(ref) + len(alt)),
            LOG_WRONG[ref].sum() + LOG_RIGHT[alt].sum(),
        ]
    )


def call_genotype(ref_qualities, alt_qualities, ref_frequency):
    """
    Call the genotype of a marker.

    Conpair divides the likelihoods by the population frequencies, this is kept to get
    the same calls. Logs are needed for targeted data: the likelihoods of Conpair are all
    zero with more than a thousand reads.
    """
    scores = get_log_likelihoods(ref_qualities, alt_qualities)
    return int(np.argmax(scores - np.log(get_population(ref_frequency))))


def get_query_position(read, position):
    """Get index in the read of a reference position, None if deleted or spliced."""
    query, reference = 0, read.reference_start

    for operation, length in read.cigartuples or []:
        in_query = operation in (0, 1, 4, 7, 8)  # M, I, S, =, X
        in_reference = operation in (0, 2, 3, 7, 8)  # M, D, N, =, X

        if in_reference and position < reference + length:
            return query + position - reference if in_query else None

        query += length * in_query
        reference += length * in_reference

    return None


def read_bases(bam, marker, min_mapping_quality=10):
    """Get the base qualities of the reads that cover a marker, by base."""
    bases = {i: bytearray() for i in BASES}

    for read in bam.fetch(marker.chrom, marker.pos - 1, marker.pos):
        if read.flag & SKIP_FLAGS or read.mapping_quality < min_mapping_quality:
            continue

        ix = get_query_position(read, marker.pos - 1)
        sequence, qualities = read.query_sequence, read.query_qualities

        if ix is not None and sequence and qualities is not None:
            if sequence[ix] in bases:
                bases[sequence[ix]].append(qualities[ix])

    return bases


def is_index_stale(path, checks=200):
    """
    Check if a bam was edited after it was indexed.

    Reading with a stale index can miss reads without any error. The positions in the
    index must be the start of a compressed block of the bam, if it was edited they
    aren't. The dates of the files aren't used, they change if files are copied.
    """
    # other kinds of index are not checked
    if not os.path.exists(path + ".bai"):
        return False

    with open(path + ".bai", "rb") as f:
        data = f.read()

    offsets = set()
    references = struct.unpack_from("<i", data, 4)[0]
    position = 8

    for _ in range(references):
        bins = struct.unpack_from("<i", data, position)[0]
        position += 4

        for _ in range(bins):
            number, chunks = struct.unpack_from("<Ii", data, position)
            position += 8

            # this one has the number of reads, not positions
            if number != 37450:
                limits = np.frombuffer(data, "<u8", 2 * chunks, position)
                offsets.update((limits >> np.uint64(16)).tolist())

            position += 16 * chunks

        position += 4 + 8 * struct.unpack_from("<i", data, position)[0]

    # the last one can be the end of the file
    offsets = sorted(offsets - {os.path.getsize(path)})

    with open(path, "rb") as f:
        for offset in offsets[:: max(1, len(offsets) // checks)]:
            f.seek(offset)
            if f.read(4) != b"\x1f\x8b\x08\x04":
                return True

    return False


def read_sample(path, markers, outdir):
    """
    Read the markers of a bam.

    Some bams were edited after they were indexed, a new index is written to outdir
    for these, and removed. The bam and its index are not changed.
    """
    if not is_index_stale(path):
        return read_markers(path, None, markers)

    print(f"{path}: was edited after it was indexed, indexing again", file=sys.stderr)

    with tempfile.TemporaryDirectory(dir=outdir) as tmpdir:
        index = join(tmpdir, basename(path) + ".bai")
        pysam.index("-o", index, path)
        return read_markers(path, index, markers)


def read_markers(
    path, index, markers, min_depth=10, min_mapping_quality=10, min_quality=20
):
    """Read the markers of a bam using an index, None is the one next to the bam."""
    sample = Sample({}, {})

    with pysam.AlignmentFile(path, "rb", index_filename=index) as bam:
        missing = {i.chrom for i in markers} - set(bam.references)
        assert not missing, f"Contigs not in {path}: {', '.join(sorted(missing))}"

        for i in markers:
            bases = read_bases(bam, i, min_mapping_quality)
            ref, alt = bases[i.ref], bases[i.alt]

            # contamination uses all the qualities
            if ref or alt:
                sample.qualities[i] = bytes(ref), bytes(alt)

            good = {
                k: bytes(q for q in v if q >= min_quality) for k, v in bases.items()
            }
            ref, alt = good[i.ref], good[i.alt]

            if sum(map(len, good.values())) >= min_depth and (ref or alt):
                sample.genotypes[i] = call_genotype(ref, alt, i.ref_frequency)

    return sample


def get_concordance(target, reference):
    """Get number of markers homozygous in the reference, and how many agree."""
    shared = [
        (genotype, target[marker])
        for marker, genotype in reference.items()
        if genotype != HET and marker in target
    ]
    return len(shared), sum(i == j for i, j in shared)


def get_homozygous(sample, threshold=0.999):
    """Get probability of each genotype, for the markers that are homozygous."""
    homozygous = {}

    for marker, qualities in sample.qualities.items():
        logs = get_log_likelihoods(*qualities)
        posterior = np.exp(logs - logs.max())
        posterior /= posterior.sum()

        if max(posterior[HOM_REF], posterior[HOM_ALT]) >= threshold:
            homozygous[marker] = posterior

    return homozygous


def estimate_contamination(sample, homozygous=None):
    """
    Estimate the fraction of the reads of a sample that are from another person.

    Each read is from the sample or from a contaminant, whose genotype is unknown and has
    the population frequencies. The estimate is the fraction that best explains the reads.

    Arguments:
        sample (Sample): the sample to estimate.
        homozygous (dict): markers homozygous in the reference, see `get_homozygous`. If
            not given, population frequencies are also used for the sample.

    Returns:
        float: from 0 to 1, or None if there are no markers to use.
    """
    priors, reads = [], []

    for marker, qualities in sample.qualities.items():
        population = get_population(marker.ref_frequency)
        host = population if homozygous is None else homozygous.get(marker)

        if host is None:
            continue

        for is_alt, values in enumerate(qualities):
            values, counts = np.unique(
                np.frombuffer(values, np.uint8), return_counts=True
            )
            reads += [(len(priors), is_alt, q, n) for q, n in zip(values, counts)]

        # rows are the genotypes of the sample, columns those of the contaminant
        priors.append(np.outer(host, population).ravel())

    if not priors:
        return None

    marker, is_alt, quality, count = np.array(reads, dtype=np.int64).T
    starts = np.flatnonzero(np.r_[True, marker[1:] != marker[:-1]])
    error = ERROR[quality][:, None] / 3
    log_priors = np.log(np.maximum(np.array(priors), 1e-300))
    host_ref = np.repeat([1, 0.5, 0], 3)
    contaminant_ref = np.tile([1, 0.5, 0], 3)

    def log_likelihood(fraction):
        ref = (1 - fraction) * host_ref + fraction * contaminant_ref
        ref = ref * (1 - error) + (1 - ref) * error
        base = np.where(is_alt[:, None], 1 - ref, ref)
        logs = np.log(np.maximum(base, 1e-300)) * count[:, None]
        logs = np.add.reduceat(logs, starts) + log_priors
        top = logs.max(axis=1, keepdims=True)
        return (top[:, 0] + np.log(np.exp(logs - top).sum(axis=1))).sum()

    # above a half, a sample without a reference is the same as its contaminant
    low, high = 0, 0.5 if homozygous is None else 1
    step = 0.01
    best = max(np.arange(low, high + step / 2, step), key=log_likelihood)

    # search again around the best one, to a precision of 0.001%
    while step > 1.5e-5:
        start, stop = max(low, best - step), min(high, best + step)
        step /= 10
        best = max(np.arange(start, stop + step / 2, step), key=log_likelihood)

    return float(best)


def compare_to_reference(reference, targets, samples, total):
    """Compare all the targets to a reference, returns the rows of the output."""

    def percent(value, digits):
        return "" if value is None else round(100 * value, digits)

    rows = []
    homozygous = get_homozygous(samples[reference])
    reference_contam = estimate_contamination(samples[reference])

    for i in targets:
        markers, agree = get_concordance(
            samples[i].genotypes, samples[reference].genotypes
        )
        rows.append(
            {
                "TARGET": i,
                "REFERENCE": reference,
                # empty if there are no markers to compare
                "CONCORDANCE": percent(agree / markers if markers else None, 2),
                "MARKERS": f"{markers}/{total}",
                "REFERENCE_CONTAM": percent(reference_contam, 3),
                "TARGET_CONTAM": percent(
                    estimate_contamination(samples[i], homozygous), 3
                ),
            }
        )

    return rows


def get_mismatches(rows, normals=(), threshold=93, min_markers=50):
    """
    Get the comparisons that show that two samples are from different persons.

    A reference that lost a copy of a region has markers that look homozygous but aren't,
    and samples of the same person mismatch it. This doesn't happen with normals, so when
    a sample was compared to a normal only that is used.

    Arguments:
        rows (list): of dicts, the rows of the output.
        normals (iterable): ids of the references that are normal DNA.
        threshold (float): concordance (%) below this is a mismatch.
        min_markers (int): comparisons with fewer markers are ignored.
    """
    rows = [
        i
        for i in rows
        if i["TARGET"] != i["REFERENCE"]
        and i["CONCORDANCE"] != ""
        and int(i["MARKERS"].split("/")[0]) >= min_markers
    ]
    # normals are also here as references, they may be the only one
    judged = {
        sample
        for i in rows
        if i["REFERENCE"] in normals
        for sample in (i["TARGET"], i["REFERENCE"])
    }
    return [
        i
        for i in rows
        if i["CONCORDANCE"] < threshold
        and (i["REFERENCE"] in normals or not {i["TARGET"], i["REFERENCE"]} <= judged)
    ]


def plot_matrix(path, rows, threshold):
    """Plot the concordance of every pair, those without markers are gray."""
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.colors import TwoSlopeNorm

    targets = list(dict.fromkeys(i["TARGET"] for i in rows))
    references = list(dict.fromkeys(i["REFERENCE"] for i in rows))
    matrix = np.full((len(references), len(targets)), np.nan)

    for i in rows:
        if i["CONCORDANCE"] != "":
            row, col = references.index(i["REFERENCE"]), targets.index(i["TARGET"])
            matrix[row, col] = i["CONCORDANCE"]

    cmap = LinearSegmentedColormap.from_list("match", ["#b5390f", "#f7f5f2", "#1f5fa8"])
    cmap = cmap.with_extremes(bad="#d9d9d9")
    norm = TwoSlopeNorm(vmin=0, vcenter=threshold, vmax=100.001)
    size = 0.5 * len(targets) + 5, 0.5 * len(references) + 3
    fig, axis = plt.subplots(figsize=size)
    image = axis.imshow(matrix, cmap=cmap, norm=norm)

    for (row, col), value in np.ndenumerate(matrix):
        missing = np.isnan(value)
        dark = not missing and abs(float(norm(value)) - 0.5) > 0.3
        axis.text(
            col,
            row,
            "NA" if missing else f"{value:.0f}",
            ha="center",
            va="center",
            fontsize=7,
            color="white" if dark else "#222222",
        )

    axis.set_xticks(range(len(targets)))
    axis.set_xticklabels(targets, rotation=90, fontsize=8)
    axis.set_yticks(range(len(references)))
    axis.set_yticklabels(references, fontsize=8)
    axis.set_xlabel("Target")
    axis.set_ylabel("Reference")
    axis.set_title("Concordance at markers homozygous in the reference", fontsize=10)
    axis.tick_params(length=0)
    fig.colorbar(image, ax=axis, label=f"Concordance (%), cutoff {threshold:g}")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
