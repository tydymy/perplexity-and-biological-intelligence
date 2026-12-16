# Data sources

Everything under `data/` is downloaded, not generated, and is not tracked in git (about 85 GB).
Versions are the ones used for the reported results. Hugging Face dataset revisions and file
hashes recorded at download time are in `results/provenance.json`
(`scripts/15_provenance.py`).

| Path under `data/` | Source | Version / identifier |
|---|---|---|
| `clinvar_vs_benign/` | Hugging Face dataset `songlab/clinvar_vs_benign` | revision in `provenance.json` |
| `clinvar/` | Hugging Face dataset `songlab/clinvar` | revision in `provenance.json` |
| `traitgym/` | Hugging Face dataset `songlab/TraitGym` (`mendelian_traits_matched_9`, `complex_traits_matched_9`) | revision in `provenance.json` |
| `omim_traitgym/`, `ukb_finemapped_nc_traitgym/` | Hugging Face datasets `songlab/omim_traitgym`, `songlab/ukb_finemapped_nc_traitgym` (GPN-Star predictions) | revision in `provenance.json` |
| `gpnmsa/scores.tsv.bgz` (+ `.tbi`) | Hugging Face dataset `songlab/gpn-msa-hg38-scores` | 37 GB; index sha256 `6b5241c207be318d35746db54ec20662ba8ae0e63cb97bd44eab9a53f7deb445` |
| `gpn_star_scores/` | Hugging Face dataset `songlab/gpn-star-scores` (calibrated entropy, P243 / M447 / V100) | 52 GB |
| `genome/hg38.fa.gz` | https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz | UCSC hg38 |
| `conservation/hg38.phyloP100way.bw` | https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP100way/hg38.phyloP100way.bw | sha256 `445fa3473c94fc209a6854692143371a57c05a387241e3de55933032ac024973` |
| `conservation/hg38.phastCons100way.bw` | https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phastCons100way/hg38.phastCons100way.bw | sha256 `920977066d9ef80b73d9d973f777ac50b6ed38bee53e3431451e40fbd824e568` |
| `gencode/gencode.v46.basic.annotation.gtf.gz` | GENCODE release 46, basic annotation, GRCh38 | v46 |
| `sge/*.csv`, `*.json` | MaveDB API, `https://api.mavedb.org/api/v1/score-sets/urn:mavedb:<id>/scores` (`data/sge/fetch.sh`) | BRCA1 `00000097-0-2`; DDX3X `00000658-0-1`; BAP1 `00000662-0-1`; RAD51C `00000673-0-1` |
| `eqtl_catalogue/` | eQTL Catalogue release 7, SuSiE credible sets, GTEx gene-expression datasets (49 tissues); dataset IDs in `dataset_metadata.tsv` | r7 |
| `mpra_satmut/` | Kircher et al. 2019 saturation mutagenesis reporter assays (GRCh38 files) | as published |
| `splice_scoping/` | MFASS, Cheung et al. 2019 (supplementary variant table) | as published |
| `spliceai/`, `spliceai_vepyr/` | Ensembl precomputed SpliceAI scores, release 110 (masked, SNV, MANE; model v1.3.1) | release 110 |
| `gnomad/` | gnomAD allele frequencies used by the ClinVar-vs-common table | as distributed with `songlab/clinvar` |

Two checksums and the Hugging Face revisions are recorded; the remaining files should be
checksummed (`sha256sum`) and deposited or pinned before submission. The paths in the last
five rows were not re-downloaded while writing this table, so their source lines are from the
preparation scripts and should be checked against them.
