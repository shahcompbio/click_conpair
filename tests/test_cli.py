"""Tests of the command line."""

import csv

from click.testing import CliRunner
import pytest

from click_conpair import VERSION
from click_conpair import concordance
from click_conpair.cli import main

from .utils import simulate_bam
from .utils import write_markers


def _read(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


@pytest.fixture(name="data")
def fixture_data(tmp_path):
    """Two samples of a person and one of another."""
    bams = {
        name: simulate_bam(tmp_path / f"{name}.bam", seed)
        for name, seed in [("N", 1), ("T", 1), ("SWAP", 2)]
    }
    outdir = tmp_path / "outdir"
    outdir.mkdir()
    args = ["--markers", write_markers(tmp_path / "markers.txt")]
    args += ["--outdir", str(outdir), "--cores", "2", "--min-markers", "20"]
    return bams, args, outdir


def _all_pairs(bams):
    return [i for x in bams.items() for i in ("--target", *x, "--reference", *x)]


def test_outputs(data):
    bams, args, outdir = data
    result = CliRunner().invoke(main, [*args, *_all_pairs(bams), "--normal", "N"])
    assert result.exit_code == 0, result.output

    rows = _read(outdir / "output.tsv")
    # the columns of toil_conpair
    assert list(rows[0]) == [
        "TARGET",
        "REFERENCE",
        "CONCORDANCE",
        "MARKERS",
        "REFERENCE_CONTAM",
        "TARGET_CONTAM",
    ]
    assert {(i["TARGET"], i["REFERENCE"]) for i in rows} == {
        (i, j) for i in bams for j in bams
    }
    assert [i for i in rows if (i["TARGET"], i["REFERENCE"]) == ("SWAP", "N")] == _read(
        outdir / "mismatches.tsv"
    )
    assert sorted(i.name for i in outdir.iterdir()) == [
        "mismatches.tsv",
        "output.tsv",
        "similarity_matrix.png",
    ]


def test_mismatches_has_a_header_if_there_are_none(data):
    bams, args, outdir = data
    bams.pop("SWAP")
    assert CliRunner().invoke(main, [*args, *_all_pairs(bams)]).exit_code == 0
    lines = (outdir / "mismatches.tsv").read_text().splitlines()
    assert lines == ["\t".join(concordance.COLUMNS)]


def test_usage_errors(data):
    bams, args, outdir = data
    pair = ["--target", "T", bams["T"], "--reference", "N", bams["N"]]
    result = CliRunner().invoke(main, [*args, *pair, "--normal", "T"])
    assert result.exit_code == 2 and "Normals not in references" in result.output
    result = CliRunner().invoke(main, [*args, *pair, "--reference", "T", bams["N"]])
    assert result.exit_code == 2 and "T was given with two bams" in result.output
    assert not list(outdir.iterdir())


def test_version():
    assert VERSION in CliRunner().invoke(main, ["--version"]).output
