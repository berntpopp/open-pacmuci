# Citation Guide

How to cite open-pacmuci in your research publications.

---

## Primary Citation

open-pacmuci reconstructs the PacMUCI pipeline. Please cite the original publication:

### Vrbacká et al. 2026

```bibtex
@article{vrbacka2026pacmuci,
  author = {Vrback{\'a}, Alena and P{\v{r}}istoupilov{\'a}, Anna and Kidd, Kendrah O. and others},
  title = {Single-Molecule Real-Time Sequencing for MUC1 VNTR Variation to Improve Autosomal Dominant Tubulointerstitial Kidney Disease Diagnosis},
  journal = {Journal of the American Society of Nephrology},
  year = {2026},
  doi = {10.1681/ASN.0000001103}
}
```

> Vrbacká A, Přistoupilová A, Kidd KO, et al. Single-Molecule Real-Time Sequencing for MUC1 VNTR Variation to Improve Autosomal Dominant Tubulointerstitial Kidney Disease Diagnosis. *Journal of the American Society of Nephrology (JASN).* 2026. doi: [10.1681/ASN.0000001103](https://doi.org/10.1681/ASN.0000001103) (supersedes bioRxiv preprint [10.1101/2025.09.06.673538](https://doi.org/10.1101/2025.09.06.673538)).

---

## Software Citation

To cite the open-source implementation specifically:

```bibtex
@software{openpacmuci2026,
  author = {Popp, Bernt},
  title = {open-pacmuci: Open-Source MUC1 VNTR Analysis Pipeline},
  year = {2026},
  publisher = {GitHub},
  url = {https://github.com/berntpopp/open-pacmuci},
  note = {Software version available at https://github.com/berntpopp/open-pacmuci/releases}
}
```

---

## MucOneUp Citation

If you use MucOneUp for benchmarking or test data generation:

```bibtex
@software{muconeup2025,
  author = {Popp, Bernt},
  title = {MucOneUp: MUC1 VNTR Simulation and Analysis Toolkit},
  year = {2025},
  publisher = {GitHub},
  url = {https://github.com/berntpopp/MucOneUp},
  note = {Software version available at https://github.com/berntpopp/MucOneUp/releases}
}
```

---

## Methods Section Template

Use this template when describing open-pacmuci in your methods:

> MUC1 VNTR analysis was performed using open-pacmuci v[VERSION] (Popp, 2026; https://github.com/berntpopp/open-pacmuci), an open-source reconstruction of the PacMUCI pipeline (Vrbacká et al., 2026). PacBio HiFi or ONT amplicon reads were mapped to a synthetic reference ladder (150 contigs, 1-150 repeat units) using minimap2. Allele lengths were determined using gap-based clustering with indel-valley splitting. Variants were called per allele using Clair3. Consensus sequences were classified into repeat units using the Vrbacka nomenclature with pre-computed mutation template matching.

---

## Acknowledging Tool Dependencies

open-pacmuci integrates several external tools. Please cite them as appropriate:

- **minimap2** -- Li H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics.* 2018;34(18):3094-3100.
- **Clair3** -- Zheng Z, et al. Symphonizing pileup and full-alignment for deep learning-based long-read variant calling. *Nat Comput Sci.* 2022;2:797-803.
- **samtools/bcftools** -- Danecek P, et al. Twelve years of SAMtools and BCFtools. *GigaScience.* 2021;10(2):giab008.

---

## Contact

**Maintainer:** Bernt Popp

**GitHub:** [@berntpopp](https://github.com/berntpopp)

**Repository:** [berntpopp/open-pacmuci](https://github.com/berntpopp/open-pacmuci)

**Issues:** [GitHub Issue Tracker](https://github.com/berntpopp/open-pacmuci/issues)
