# SNV/indel neoantigen prediction from long-read sequencing
## Pipeline for neoantigen prediction in myeloma samples
This pipeline:
1. **Prepares the somatic VCF**: Keeps PASS variants only and re-assigns the genotype (0/1) for the tumour sample.
2. **Phases somatic variants**: Runs WhatsHap `haplotagphase` on the somatic VCF against the haplotagged tumour BAM.
3. **Annotates the somatic VCF**: Runs Ensembl VEP (Frameshift and Wildtype plugins) and, where RNA-seq data are available, adds gene expression with `vcf-expression-annotator`.
4. **Builds a proximal-variant VCF**: Merges the phased somatic VCF with the phased germline (normal) VCF using GATK `MergeVcfs`/`SortVcf`, then annotates it with VEP (Downstream and Wildtype plugins).
5. **Runs neoantigen prediction**: Formats the HLA-LA alleles and runs pVACseq with all prediction algorithms, passing the proximal germline variants so they are taken into account in the binding affinity calculations.

The pipeline runs end-to-end in a single mode; the only optional branch is expression annotation:

| **Full run** | **Run without expression** |
|---|---|
| Steps 1-5, `--expression` provided | Steps 1-5, step 3 expression annotation skipped |

HLA typing with HLA-LA is **not** part of this pipeline - it is run beforehand and its output (`R1_bestguess_G.txt`) is given as an input column.

![Pipeline metro map](./pvacseq_metro_map.png)

### INPUTS:
Input is a CSV file **without a header**, in which each row contains sample name and paths to required files:
- Sample name,
- Phased germline (normal) VCF,
- Somatic (tumour) VCF, unphased,
- Haplotagged tumour BAM (the matching `.bai` must sit next to it - it is picked up as `<bam>.bai`),
- HLA-LA output (`R1_bestguess_G.txt`)

```
name,phased_normal_vcf,unphased_tumour_vcf,haplotagged_tumour_bam,hla_la_output
```

Additionally required/optional on the command line:
- `--ref`: reference genome FASTA (the same build the BAMs and VCFs were called against),
- `--expression`: expression matrix (TSV/TXT), optional.

### OUTPUTS:
Results are written under `--outdir`:
1. `pvac_in/<sample>/` - the intermediate files that go into pVACseq:
    - `<sample>.phased.tumour.PASS.vcf.gz`: PASS-filtered, re-genotyped and read-backed phased somatic VCF,
    - `<sample>.annotated.tumour.vcf.gz(.tbi)`: the above, VEP-annotated (and expression-annotated when `--expression` is given) - this is the main pVACseq input,
    - `<sample>_proximal_variants.vep.vcf.gz(.tbi)`: merged somatic + germline VCF, VEP-annotated - passed to pVACseq as `--phased-proximal-variants-vcf`.
2. `pvac_out/<sample>/<sample>_neoag/` - the full pVACseq output directory, including the per-algorithm reports and the `*.Combined.filtered.tsv` / aggregated reports used for downstream analysis.
3. `pipeline.report.html`, `pipeline.timeline.html`, `pipeline.trace.txt` - Nextflow execution reports.

**NOTE**: the somatic VCF is phased against the haplotagged BAM rather than re-phased from scratch, so the BAM must already be haplotagged (e.g. by the LUMOS/long-read variant calling pipeline). The germline VCF must already be phased.
**NOTE2**: sample names must match across files. The tumour sample is addressed as `<name>-T` throughout (genotype annotation, germline VCF reheadering, expression annotation and the pVACseq call), so the sample column in the tumour VCF has to be `<name>-T`. In the expression matrix, the gene ID column is set by `--expression_geneid_column` (default `ENSEMBL_Gene_ID`) and the expression values are read from the column named exactly `<name>`.

## Running the pipeline
### Command - example use
```
nextflow pull https://github.com/mlubiatowska/pvacseq_pipeline.git -r main
nextflow run https://github.com/mlubiatowska/pvacseq_pipeline.git -r main \
    --input sample_file_paths.csv \
    --outdir output \
    --ref /path/to/genome.fa \
    --expression expression_matrix.tsv \
    -c <path to custom config file>
```

### Parameters:
| Parameter | Version of run | Description |
|---|---|---|
| `--input` | Always required | CSV file with data for all samples (no header). Each row should be 1 sample and must contain: name,phased_normal_vcf,unphased_tumour_vcf,haplotagged_tumour_bam,hla_la_output |
| `--outdir` | Always required | path to output directory. Sub-directories `pvac_in/<sample>` and `pvac_out/<sample>` will be created there. The Nextflow work directory is also placed here |
| `--ref` | Always required | path to the reference genome FASTA. Used by WhatsHap, GATK `MergeVcfs` and both VEP runs |
| `--expression` | Optional | path to the expression matrix (TSV/TXT). When given, `vcf-expression-annotator` adds gene expression to the somatic VCF; when omitted that step is skipped and pVACseq runs without expression data |
| `--expression_geneid_column` | Optional | name of the gene ID column in the expression matrix. Default: `ENSEMBL_Gene_ID` |
| `-c` | Always required | path to nextflow.config. This should be built based on the nextflow.config example in the pipeline (tool modules, conda env and container paths all need to point at your installation) |

### Setup
The config file points at the tools the pipeline needs; these have to exist before the first run:
- Environment modules: `picard/3.3.0-Java-17`, `GATK/4.4.0.0-GCCcore-12.3.0-Java-17`, `BCFtools/1.11`, `Mamba/23.1.0-0` (`--picard`, `--gatk`, `--bcftools`, `--mamba`),
- A conda environment with VEP and VAtools (`--vepenv`; see `bio-perl-vep_env.yml`), plus the VEP cache (`--vepcache`) and the VEP plugin directory (`--program`) holding the Frameshift, Wildtype and Downstream plugins,
- Two Singularity images: WhatsHap (`--whatshap`) and pVACtools (`--pvacseq`).

All the input-preparation tools required by pVACtools must be installed as described at https://pvactools.readthedocs.io/en/latest/pvacseq/input_file_prep.html.

## Additional info about the pipeline
### Tools
- Nextflow v25.10.2
- HLA-LA v1.0.4 - patient-specific HLA allele typing (run outside this pipeline; its output is an input here). Alleles are trimmed to 2-field resolution, with class I prefixed `HLA-` and class II unprefixed
- WhatsHap v2.3 - phasing of the somatic VCF against the haplotagged tumour BAM
- Ensembl VEP v115.2 - annotation of the somatic and the merged somatic+germline VCFs
- VAtools v5.2.0 - `vcf-genotype-annotator` (genotype re-assignment) and `vcf-expression-annotator` (expression annotation, where RNA-seq data were available)
- GATK v4.4.0.0 - `MergeVcfs` and `SortVcf` for building the proximal-variant VCF
- BCFtools v1.11 - PASS filtering, GT removal and germline VCF reheadering
- pVACtools v6.0.5 (pVACseq) - neoantigen candidate prediction with all algorithms, incorporating proximal germline variants in the binding affinity calculations, with allele-specific binding thresholds at IC50 < 500 nM. Candidates with RNA read counts < 2 are filtered where expression data are available. DeepImmuno-CNN scores are generated by the same pVACseq command
- R v4.5.2 with tidyverse v2.0.0

NOTE: `neoag_graph.R` is not part of the Nextflow workflow - it was used for downstream analysis and for generating the graphs from the `*.Combined.filtered.tsv` reports.
