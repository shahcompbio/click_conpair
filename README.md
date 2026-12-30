# click_conpair

Compares the BAMs of a person's samples to find swaps, and estimates contamination.

It uses the rules of Conpair ([Bergmann et al. 2016](https://doi.org/10.1093/bioinformatics/btw389)),
implemented from the publication with pysam. It doesn't need GATK, Toil or a container.

## Usage

```bash
click_conpair \
    --target TUMOR tumor.bam --target NORMAL normal.bam \
    --reference TUMOR tumor.bam --reference NORMAL normal.bam \
    --normal NORMAL \
    --markers markers.txt --outdir results --cores 4
```

Every target is compared to every reference. DNA, targeted and RNA BAMs can be mixed, they must be
aligned to the assembly of the markers. For PDX samples use the BAMs without mouse reads.

| Output | Contents |
| --- | --- |
| `output.tsv` | Concordance and contamination of every pair, with the columns of `toil_conpair` |
| `mismatches.tsv` | The rows that show that two samples are from different persons |
| `similarity_matrix.png` | Heatmap of the concordance |

- **Concordance** is the percentage of the markers homozygous in the reference where the target has
  the same genotype.
- **Mismatches** are pairs below `--threshold` (93%) with at least `--min-markers` (50). A tumor
  that lost copies looks like a mismatch when it's the reference, so samples compared to a
  `--normal` are only judged by it.
- **Contamination** isn't reliable for RNA, where one of the alleles may not be expressed.
- **Indexes** are checked before reading. If a BAM was edited after it was indexed, a temporary index
  is made in the output directory. The BAM and its index aren't changed.

## Install

Each version tag publishes an image for linux/amd64:

```bash
singularity exec docker://ghcr.io/shahcompbio/click_conpair:v1.0.0 click_conpair --help
```

To pin the image use its digest, it is in the summary of the workflow that published it.
The versions of the dependencies are in `environment.yml`.

It can also be installed with pip, in Python 3.9 or later. The pysam of PyPI doesn't have libdeflate and
is slower than the one in the image.

## Tests

```bash
pip install -e .[test]
pytest tests
```

`docker build --platform linux/amd64 --target test .` runs them in the image.
