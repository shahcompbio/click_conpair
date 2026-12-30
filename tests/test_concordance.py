"""Tests of concordance and contamination."""

import shutil

import numpy as np
import pysam
import pytest

from click_conpair import concordance

from .utils import simulate_bam
from .utils import write_markers

HOM_REF, HET, HOM_ALT = concordance.HOM_REF, concordance.HET, concordance.HOM_ALT
MARKERS = [concordance.Marker("1", i, "A", "C", 0.5) for i in range(1, 3001)]


@pytest.mark.parametrize(
    "ref,alt,expected",
    [
        (20, 0, HOM_REF),
        (19, 1, HOM_REF),
        (10, 10, HET),
        (0, 20, HOM_ALT),
        # likelihoods without logs are zero with this depth
        (3000, 3000, HET),
        (10, 6000, HOM_ALT),
    ],
)
def test_call_genotype(ref, alt, expected):
    assert concordance.call_genotype(b"\x25" * ref, b"\x25" * alt, 0.5) == expected


def test_only_the_reference_has_to_be_homozygous():
    normal = dict(enumerate([HOM_REF, HET, HOM_ALT, HET]))
    tumor = dict(enumerate([HOM_REF, HOM_REF, HOM_ALT, HOM_ALT]))

    # the tumor lost copies, this is a mismatch only when it is the reference
    assert concordance.get_concordance(tumor, normal) == (2, 2)
    assert concordance.get_concordance(normal, tumor) == (4, 2)
    assert concordance.get_concordance(normal, {}) == (0, 0)


def test_reads_that_are_not_counted(tmp_path):
    """The bases counted are the same ones samtools counts."""
    reads = [  # flag, mapping quality, cigar, index and base of the read at the marker
        (0, 60, "21M", 10, "A"),
        (0, 9, "21M", 10, "C"),
        (0x4, 60, "21M", 10, "C"),
        (0x100, 60, "21M", 10, "C"),
        (0x200, 60, "21M", 10, "C"),
        (0x400, 60, "21M", 10, "C"),
        (0x800, 60, "21M", 10, "C"),
        (0, 60, "5M10D16M", 10, "G"),
        (0, 60, "5M10N16M", 10, "G"),
        (0, 60, "3S18M", 13, "T"),
        (0, 60, "2H4M2I15M", 12, "T"),
        (0, 60, "4M2D17M", 8, "T"),
    ]
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "1", "LN": 1000}]}
    path = str(tmp_path / "reads.bam")

    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for flag, quality, cigar, index, base in reads:
            read = pysam.AlignedSegment()
            read.query_name = f"{flag}-{quality}-{cigar}"
            read.query_sequence = "G" * index + base + "G" * (20 - index)
            read.query_qualities = pysam.qualitystring_to_array("I" * 21)
            read.flag = flag
            read.reference_id = 0
            read.reference_start = 90
            read.mapping_quality = quality
            read.cigarstring = cigar
            bam.write(read)

    pysam.index(path)

    with pysam.AlignmentFile(path) as bam:
        marker = concordance.Marker("1", 101, "A", "C", 0.5)
        bases = concordance.read_bases(bam, marker)

    assert {k: list(v) for k, v in bases.items()} == {
        "A": [40],
        "C": [],
        "G": [],
        "T": [40] * 3,
    }
    args = ["-A", "-B", "-x", "-Q0", "-q10", "-r1:101-101"]
    args += ["--ff", "UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY"]
    column = pysam.mpileup(*args, path).rstrip("\n").split("\t")[4].upper()
    assert {i: column.count(i) for i in "ACGT"} == {k: len(v) for k, v in bases.items()}


def _simulate(fraction=0, depth=60):
    """Simulate a sample with a fraction of the reads from other person."""
    random = np.random.default_rng(1)
    person, other = random.integers(0, 2, (2, len(MARKERS), 2)).mean(axis=2)
    alt = (1 - fraction) * person + fraction * other
    counts = random.binomial(depth, alt * 0.9998 + 0.0001)
    qualities = {
        m: (b"\x25" * (depth - n), b"\x25" * n) for m, n in zip(MARKERS, counts)
    }
    return concordance.Sample({}, qualities)


@pytest.mark.parametrize("fraction", [0, 0.02, 0.1, 0.3, 0.8])
def test_contamination(fraction):
    homozygous = concordance.get_homozygous(_simulate())
    estimate = concordance.estimate_contamination(_simulate(fraction), homozygous)
    assert estimate == pytest.approx(fraction, abs=0.01)


@pytest.mark.parametrize("fraction", [0, 0.02, 0.1, 0.3])
def test_contamination_of_the_reference(fraction):
    estimate = concordance.estimate_contamination(_simulate(fraction))
    assert estimate == pytest.approx(fraction, abs=0.01)


def test_samples_without_shared_markers_are_reported():
    """This made toil_conpair fail."""
    samples = {
        "A": concordance.Sample(
            {MARKERS[0]: HOM_REF}, {MARKERS[0]: (b"\x25" * 20, b"")}
        ),
        "B": concordance.Sample(
            {MARKERS[1]: HOM_REF}, {MARKERS[1]: (b"\x25" * 20, b"")}
        ),
        "C": concordance.Sample({}, {}),
    }
    rows = concordance.compare_to_reference("A", list(samples), samples, 2)
    assert [(i["CONCORDANCE"], i["MARKERS"]) for i in rows] == [
        (100, "1/2"),
        ("", "0/2"),
        ("", "0/2"),
    ]
    assert [i["TARGET_CONTAM"] for i in rows[1:]] == ["", ""]
    rows = concordance.compare_to_reference("C", list(samples), samples, 2)
    assert {i["REFERENCE_CONTAM"] for i in rows} == {""}


def _row(target, reference, value, markers=4000):
    return {
        "TARGET": target,
        "REFERENCE": reference,
        "CONCORDANCE": value,
        "MARKERS": f"{markers}/7387",
    }


def _pairs(rows, normals):
    mismatches = concordance.get_mismatches(rows, normals)
    return [(i["TARGET"], i["REFERENCE"]) for i in mismatches]


def test_tumors_as_reference_are_ignored_if_there_is_a_normal():
    rows = [
        _row("T1", "N", 99.9),
        _row("T2", "N", 99.9),
        _row("N", "T1", 87.0),
        _row("T2", "T1", 88.0),
        _row("T1", "T2", 35.0),
    ]
    assert not _pairs(rows, {"N"})
    assert _pairs(rows, set()) == [("N", "T1"), ("T2", "T1"), ("T1", "T2")]


def test_mismatches_with_a_normal_are_reported():
    rows = [_row("T1", "N", 35.0), _row("N", "T1", 50.0), _row("N", "N", 100.0)]
    assert _pairs(rows, {"N"}) == [("T1", "N")]


def test_tumors_not_compared_to_a_normal_are_compared_to_each_other():
    rows = [
        _row("T1", "N", 100.0, markers=2),
        _row("T2", "N", "", markers=0),
        _row("T1", "T2", 40.0),
    ]
    assert _pairs(rows, {"N"}) == [("T1", "T2")]


def test_few_markers_are_not_a_mismatch():
    rows = [_row("T1", "N", 50.0, 2), _row("T2", "N", "", 0)]
    assert not _pairs(rows, {"N"})
    assert len(concordance.get_mismatches(rows, {"N"}, min_markers=0)) == 1


def test_bam_edited_after_it_was_indexed(tmp_path, capsys):
    markers = concordance.load_markers(write_markers(tmp_path / "markers.txt"))
    path = simulate_bam(tmp_path / "original.bam", seed=1)
    expected = concordance.read_sample(path, markers, str(tmp_path))
    assert len(expected.genotypes) == len(markers)
    assert not capsys.readouterr().err

    # same reads compressed differently, with the index of the original
    outdir = tmp_path / "outdir"
    outdir.mkdir()
    bam, index = outdir / "edited.bam", outdir / "edited.bam.bai"

    with pysam.AlignmentFile(path) as original:
        with pysam.AlignmentFile(str(bam), "wb0", template=original) as edited:
            for read in original:
                edited.write(read)

    shutil.copy(path + ".bai", index)
    before = index.read_bytes()

    assert concordance.is_index_stale(str(bam))
    assert concordance.read_sample(str(bam), markers, str(outdir)) == expected
    assert "indexing again" in capsys.readouterr().err
    assert index.read_bytes() == before
    assert sorted(i.name for i in outdir.iterdir()) == [bam.name, index.name]


def test_index_without_the_name_of_the_bam(tmp_path):
    markers = concordance.load_markers(write_markers(tmp_path / "markers.txt"))
    path = simulate_bam(tmp_path / "sample.bam", seed=1)
    shutil.move(path + ".bai", tmp_path / "sample.bai")
    sample = concordance.read_sample(path, markers, str(tmp_path))
    assert len(sample.genotypes) == len(markers)
