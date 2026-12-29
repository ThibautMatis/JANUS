<img src="img/janus-logo.png" alt="JANUS — Sanger deconvolution & variant calling" height="90">

# JANUS — *Joint Allele aNalysis Using Sanger*

**v0.12.0 · 29 December 2026**

Web tool for variant calling on Sanger chromatograms (`.ab1`), inspired by Tracy (Rausch T et al. *BMC Genomics*. 2020;21:230. doi:10.1186/s12864-020-6635-8).

**Access:** https://thibautmatis.github.io/JANUS/

> ⚠ Research tool, not validated for diagnostic use. Every variant must be confirmed on the chromatogram and by a validated method.

## Usage

1. **Reference**: click a gene in the quick-access bar (BRCA1, BRCA2, PALB2, RAD51C, RAD51D, PTEN, CDH1, MSH2, MSH6, MLH1), or type the gene symbol and click « Charger » (Load). The RefSeqGene (NG_) and the reference transcript are selected automatically, and the reference is cached in the browser.
2. **Chromatograms**: import the Forward and Reverse `.ab1` files, optionally type the **targeted variant** in c. notation (e.g. `1813dup`: the `c.` is already shown in front of the field), then click « Analyser » (Analyse). The targeted variant is reported as found, not found or inconclusive, read by read: « not found » requires at least one read that properly covers its position, otherwise the report says so and does not conclude « Patient non porteur »; if it is absent, the chromatogram is centred on its position and the report concludes « Absence du variant … recherché » (absence of the targeted variant), with the corresponding capture. When a read shows a signal compatible with the targeted variant that JANUS did not call, « Valider ce signal » (validate this signal) lets the user confirm it by eye, read by read; the variant is then added to the table and the report, always labelled « validé manuellement » (manually validated). The readability of each read is shown, together with a **reference sequence check** (« Contrôle Séq. Réf. » column): the bases called by the sequencer are aligned to the genome independently of JANUS, and any discrepancy not explained by the retained variants is flagged.
3. **Variants**: `c.`, `p.` and `g.` nomenclature, exon or intron (conventional numbering for BRCA1: no exon 4), genotype, allele fraction, F/R confirmation. The table can be sorted by any column, and the « Fréquences gnomAD » (gnomAD frequencies) button queries gnomAD v4.
4. **Chromatogram**: click a variant to centre the view on it. Drag to move, scroll the wheel or double-click to zoom. Hovering over a base shows its `c.` position. Below the peaks, the **Génome** (Genome) row shows the reference sequence placed by the direct check (in red where it differs from the reference projected by JANUS on a single peak). The **Déconvolution** button opens allele 1, the reference and allele 2 aligned base by base, with a dotted bar wherever an allele matches the reference.
5. **Report**: select the variants, classify them (classes 1 to 5), check the conclusion, then click « Imprimer / PDF » (Print / PDF).

Each « ? » button opens the help text of its section.

A fictitious demonstration dataset is provided in `demo/` (reference `NG_DEMO.gb`, to be loaded via « Sans connexion à NCBI » (without NCBI connection), and two reads carrying `c.752dup`).

Running locally: `python3 -m http.server`, then open http://localhost:8000.

## References

- Deconvolution method inspired by Tracy: Rausch T, Fritz MH-Y, Untergasser A, Benes V. *BMC Genomics*. 2020;21:230. doi:10.1186/s12864-020-6635-8
- Classification: Richards S et al. *Genet Med*. 2015;17:405-424 (ACMG/AMP).
- Nomenclature: den Dunnen JT et al. *Hum Mutat*. 2016;37:564-569 (HGVS).

## Copyright

© 2026 — All rights reserved. Author: Thibaut Matis. No licence is granted at this time: copying, modifying, distributing or reusing the code, in whole or in part, is prohibited without prior written permission (licence to be defined). See [COPYRIGHT](COPYRIGHT).

The Exo 2 typeface (`fonts/`) is distributed separately under the SIL Open Font License 1.1, see [fonts/OFL.txt](fonts/OFL.txt).
