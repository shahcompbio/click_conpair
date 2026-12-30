"""Module that contains the command line app."""

from functools import partial
from multiprocessing import Pool
from os.path import join
import csv
import os

import click

from click_conpair import VERSION
from click_conpair import concordance


def get_bams(targets, references):
    """Get path of each sample, one can be both a target and a reference."""
    bams = {}

    for sample, bam in references + targets:
        if bams.setdefault(sample, bam) != bam:
            raise click.UsageError(f"{sample} was given with two bams")

    return bams


def write_table(path, rows):
    """Write rows in one step, so there is no file if something fails."""
    with open(path + ".tmp", "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f, concordance.COLUMNS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)

    os.replace(path + ".tmp", path)


BAM = (str, click.Path(exists=True, dir_okay=False))


@click.command()
@click.option(
    "--target",
    "targets",
    type=BAM,
    multiple=True,
    required=True,
    metavar="ID BAM",
    help="Sample to compare to every reference, can be repeated.",
)
@click.option(
    "--reference",
    "references",
    type=BAM,
    multiple=True,
    required=True,
    metavar="ID BAM",
    help="Sample to compare the targets to, can be repeated.",
)
@click.option(
    "--normal",
    "normals",
    multiple=True,
    metavar="ID",
    help="Reference that is normal DNA, can be repeated. A sample compared to one of "
    "these is only a mismatch if it mismatches a normal.",
)
@click.option(
    "--markers",
    type=click.Path(exists=True, dir_okay=False),
    required=True,
    help="Conpair markers txt: chromosome, position, ref, alt, ref frequency.",
)
@click.option("--outdir", type=click.Path(exists=True, file_okay=False), required=True)
@click.option(
    "--threshold",
    type=float,
    default=93,
    show_default=True,
    help="Concordance (%) below this is a mismatch.",
)
@click.option(
    "--min-markers",
    type=int,
    default=50,
    show_default=True,
    help="Comparisons with fewer markers are never a mismatch.",
)
@click.option("--cores", type=click.IntRange(min=1), default=1, show_default=True)
@click.version_option(version=VERSION, prog_name="click_conpair")
def main(targets, references, normals, markers, outdir, threshold, min_markers, cores):
    """
    Compare samples to find those that aren't from the same person.

    Writes to the output directory:

    \b
    output.tsv              concordance and contamination of every pair
    mismatches.tsv          rows of the output from different persons
    similarity_matrix.png   heatmap of the concordance
    """
    bams = get_bams(targets, references)
    unknown = set(normals) - set(dict(references))

    if unknown:
        raise click.UsageError(f"Normals not in references: {sorted(unknown)}")

    markers = concordance.load_markers(markers)

    with Pool(cores) as pool:
        read = partial(concordance.read_sample, markers=markers, outdir=outdir)
        samples = dict(zip(bams, pool.map(read, bams.values(), chunksize=1)))
        compare = partial(
            concordance.compare_to_reference,
            targets=list(dict(targets)),
            samples=samples,
            total=len(markers),
        )
        rows = sum(pool.map(compare, dict(references), chunksize=1), [])

    concordance.plot_matrix(join(outdir, "similarity_matrix.png"), rows, threshold)
    mismatches = concordance.get_mismatches(rows, normals, threshold, min_markers)
    write_table(join(outdir, "mismatches.tsv"), mismatches)
    # the last one, if it exists the others do too
    write_table(join(outdir, "output.tsv"), rows)
