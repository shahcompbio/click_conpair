"""click_conpair setup.py."""

from os.path import abspath
from os.path import dirname
from os.path import join

from setuptools import find_packages
from setuptools import setup

ROOT = abspath(dirname(__file__))

with open(join(ROOT, "click_conpair", "VERSION"), "r", encoding="utf-8") as f:
    VERSION = f.read().strip()

setup(
    name="click_conpair",
    version=VERSION,
    description="Concordance and contamination between samples of a person.",
    url="https://github.com/shahcompbio/click_conpair",
    license="MIT",
    packages=find_packages(exclude=["tests"]),
    package_data={"click_conpair": ["VERSION"]},
    entry_points={"console_scripts": ["click_conpair=click_conpair.cli:main"]},
    python_requires=">=3.9",
    install_requires=[
        "click>=8.0,<9",
        "matplotlib>=3.5,<4",
        "numpy>=1.21,<3",
        "pysam>=0.19,<1",
    ],
    extras_require={"test": ["pytest>=7"]},
)
