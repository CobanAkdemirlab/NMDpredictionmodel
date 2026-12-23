# Reference inputs for the TrunKitten annotation pipeline

Paths are set in `../pipeline/config/config.yaml`. Files marked "in repo" are committed;
everything else is a public download that you place here (or point the config at
wherever you keep it). The large files are git-ignored.

| File (default name) | Source | In repo? |
| --- | --- | --- |
| `annotation.gtf.gz` | GENCODE **v26** (hg38) comprehensive/primary-assembly annotation, <https://www.gencodegenes.org/human/release_26.html>. Use v26: it is the annotation TrunCat's training features were built on, and `isoform_count` is counted directly out of this file, so a different release silently changes that feature. | no |
| `genome.fa` (+ `.fai`) | hg38 primary assembly FASTA, indexed with `samtools faidx genome.fa` | no |
| `phylop.bw` | UCSC hg38 phyloP 100-way vertebrate bigWig (`hg38.phyloP100way.bw`), <https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP100way/> | no |
| `half_life_pc1.xlsx` | mRNA half-life PC1 from Agarwal & Kelley (2022), *Genome Biol* 23:245 (supplementary file `13059_2022_2811_MOESM3_ESM.xlsx`). The committed copy already has the columns named in the config (`Ensembl Gene Id`, `Gene name`, `half_life_PC1`). | yes |
| `shap_feature_importance_rankings.csv` | Snapshot of TrunCat's SHAP rankings that defined the candidate set | yes |
| `variants.example.tsv` | Example input: `variant_id, contig, position, refAllele, altAllele, gene, txnames` | yes |

**Changed in v0.3.0 (TOPMed Freeze 10 retrain):** phastCons was replaced by phyloP on the
3'UTR window, and the GTEx median-TPM table is no longer needed at all — `MedianExpression_log2`
left the feature set and `expression.py` was deleted. Its replacement, `isoform_count`, is
counted from the GTF, so it needs no additional input file. If you are coming from an older
checkout, `config.yaml` now takes `phylop:` in place of `phastcons:` and no longer takes
`gtex:` or `expression_symbol_fallback`.

Quick check that the phyloP bigWig is readable and uses the chromosome naming the pipeline
expects:

```bash
# run inside Model/TrunKitten/inputs/
python -c "import pyBigWig; bw=pyBigWig.open('phylop.bw'); print(list(bw.chroms().items())[:3]); print(bw.values('chr1', 1000000, 1000005))"
```

Chromosome naming is worth checking explicitly. `conservation.py` auto-detects `chr1` vs `1`
by probing `bw.chroms()`, but a mismatch that slips past that gives every variant an all-NaN
conservation window rather than raising — so the symptom is a silently missing feature, not an
error. Note also that phyloP is **signed** (positive = conserved, negative = accelerated),
unlike phastCons probabilities in [0, 1]: values from this track are not numerically comparable
to the pre-v0.3.0 `phastcons_new3utr_first200_median` feature.
