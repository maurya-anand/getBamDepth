# getBamDepth

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.13356788-blue)](https://doi.org/10.5281/zenodo.13356788)
[![publish](https://img.shields.io/github/actions/workflow/status/maurya-anand/getBamDepth/release.yml)](https://github.com/maurya-anand/getBamDepth/releases)
[![bio.tools](https://img.shields.io/badge/bio.tools-getbamdepth-%23007C82)](https://bio.tools/getbamdepth)

This tool calculates the average depth of coverage for regions in a BED file. The depth can come from a BAM or CRAM file using samtools, or from a pre-calculated depth file. For each region, it also counts the bases that meet the depth thresholds you choose.

Full documentation is available at [getbamdepth.readthedocs.io](https://getbamdepth.readthedocs.io).

## Requirements

- Recommended (automated installation)
  - `mamba` or `conda`

- Optional (manual installation)
  - `Perl` 5.x or later
  - `samtools`

## Quick Start

```bash
make install
```

Activate the environment:

```bash
conda activate bd-env
```

Run a first command:

```bash
getBamDepth --bed example/example-targets.bed --depth example/sample.depth
```

For full details on installation, usage, inputs, outputs, and method, see the [documentation](https://getbamdepth.readthedocs.io).

## Testing

```bash
make test
```

## Citation

If you use this tool, please cite it through its Zenodo record:

Anand Maurya. (2026). maurya-anand/getBamDepth: v2.0.0 (v2.0.0). Zenodo. [https://doi.org/10.5281/zenodo.20460474](https://doi.org/10.5281/zenodo.20460474)

Please also cite samtools:

Danecek P, Bonfield JK, Liddle J, Marshall J, Ohan V, Pollard MO, Whitwham A, Keane T, McCarthy SA, Davies RM, Li H, **Twelve years of SAMtools and BCFtools**, GigaScience (2021) 10(2) giab008 [[33590861]](https://pubmed.ncbi.nlm.nih.gov/33590861)
