# open-pacmuci

[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![Tests](https://github.com/berntpopp/open-pacmuci/workflows/Test%20%26%20Quality/badge.svg)](https://github.com/berntpopp/open-pacmuci/actions)
[![Documentation](https://img.shields.io/badge/docs-MkDocs%20Material-blue)](https://berntpopp.github.io/open-pacmuci/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

Open-source MUC1 VNTR analysis pipeline for PacBio HiFi and ONT amplicon data.

> [!NOTE]
> **Manuscript reproducibility & successor project:** This repository preserves the original PacMUCI reimplementation algorithm evaluated in the [MucOneUp](https://github.com/berntpopp/MucOneUp) manuscript (exact benchmarked state tagged at [`v0.8.0`](https://github.com/berntpopp/open-pacmuci/releases/tag/v0.8.0); algorithm unchanged in `v0.9.x`). Active development with redesigned length inference, consensus polishing, and MUC1-fs translation continues in **[MucOneSpan](https://github.com/berntpopp/MucOneSpan)**.

---

## Overview

open-pacmuci reconstructs the **PacMUCI bioinformatics pipeline** (Vrbacká et al. 2026, *JASN*; originally bioRxiv 2025) for analyzing PacBio HiFi and ONT amplicon long-read sequencing data of the MUC1 VNTR region. The original source code was never published; this project rebuilds it from the methods and extends it with algorithmic improvements.

**Key Capabilities:**

- Detect frameshift mutations in the MUC1 VNTR that cause ADTKD-MUC1 kidney disease
- Resolve close allele pairs (3-9 repeats apart) via indel-valley splitting
- Pre-computed mutation template catalog (13 known mutations) with O(1) lookup
- Per-repeat and per-allele confidence scoring with VCF cross-validation
- Fully automated -- no manual IGV inspection steps

---

## Quick Start

```bash
open-pacmuci run \
  --input reads.fastq \
  --output-dir results/ \
  --clair3-model /path/to/clair3/models/hifi \
  --threads 8
```

**Documentation:** https://berntpopp.github.io/open-pacmuci/

---

## Installation

```bash
git clone https://github.com/berntpopp/open-pacmuci.git
cd open-pacmuci
make dev
open-pacmuci --version
```

**Requires:** minimap2, samtools, bcftools, Clair3 on PATH. See [Installation Guide](https://berntpopp.github.io/open-pacmuci/getting-started/installation/).

---

## Citation

If you use open-pacmuci, please cite the software and the original method:

**Software:**

```bibtex
@software{popp_open_pacmuci_2026,
  author       = {Popp, Bernt},
  title        = {open-pacmuci: Open-source MUC1 VNTR analysis pipeline},
  version      = {0.9.1},
  year         = {2026},
  url          = {https://github.com/berntpopp/open-pacmuci},
  doi          = {},
}
```

**Original method:**

> Vrbacká A, Přistoupilová A, Kidd KO, et al. Single-Molecule Real-Time Sequencing for MUC1 VNTR Variation to Improve Autosomal Dominant Tubulointerstitial Kidney Disease Diagnosis. *Journal of the American Society of Nephrology (JASN).* 2026. doi: [10.1681/ASN.0000001103](https://doi.org/10.1681/ASN.0000001103) (supersedes bioRxiv preprint [10.1101/2025.09.06.673538](https://doi.org/10.1101/2025.09.06.673538)).

See [CITATION.cff](CITATION.cff) for machine-readable citation metadata.

---

## License

MIT License -- see [LICENSE](LICENSE) for details.

---

**Maintained by:** [Bernt Popp](https://github.com/berntpopp)
