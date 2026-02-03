#!/usr/bin/env python3
from setuptools import setup, find_packages


with open("README.md", "r", encoding="utf-8") as fh:
    long_description = fh.read()

with open("requirements.txt", "r", encoding="utf-8") as fh:
    requirements = [
        line.strip()
        for line in fh
        if line.strip() and not line.startswith("#")
    ]

setup(
    name="rna-ensemble-generator",
    version="0.1.0",
    author="RNA Ensemble Generator",
    description="Generate matched RNA ensembles from RNAsubopt samples with global structural edits",
    long_description=long_description,
    long_description_content_type="text/markdown",
    packages=find_packages(),
    python_requires=">=3.9",
    install_requires=requirements,
    entry_points={"console_scripts": ["rna-ensemble-generator=main:main"]},
)
