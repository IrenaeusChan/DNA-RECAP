# DNA-RECAP

DNA-RECAP (DNA Repair Event Classification, Analysis, and Processing) annotates DNA repair signatures in small variants and analyzes insertions, deletions, and breakends near CIBAR-seq guide sites. Classifications such as NHEJ and TMEJ describe sequence patterns consistent with those pathways. They do not establish which pathway repaired an individual molecule.

Version 1.0.0 includes three commands.

| Command | Input | Output |
| --- | --- | --- |
| `process vcf` | VCF or compressed VCF and a matching reference | Variant TSV and annotated compressed VCF |
| `process csv` | CSV or TSV with variant columns and a matching reference | Original table with repair annotations |
| `process breaks` | Indexed sample and control BAM/CRAM, guide CSV, and matching reference | Event TSV and per-region summary TSV |

HR-template detection and unrepaired-read analysis are deferred. Use the breaks workflow on regions without an HR donor.

## Install

Use Python 3.12. Open a terminal in the extracted release or repository checkout and run these commands. The virtual environment keeps the dependencies local to this installation.

```bash
python3 --version
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
dna-recap --version
dna-recap process --help
```

Activate the environment again when you open a new terminal.

## Run the downloadable examples

The companion release asset `DNA-RECAP-v1.0.0-examples.tar` contains four indexed chr1 CRAMs, an indexed GRCh38 reference, a guide table, and matching VCF, CSV, and TSV inputs derived from real SR007150 cell-line calls. It also includes the expected outputs. The archive is about 1.2 GiB.

After installing DNA-RECAP v1.0.0, extract the archive and run the examples.

```bash
tar -xf DNA-RECAP-v1.0.0-examples.tar
cd dna-recap-example
bash run_examples.sh
```

The script writes all outputs under `results/`. The provided files supply the inputs for all three commands. See `README.txt` inside the archive for sample provenance.

## Run on lab or user-provided data

Run these commands from the source checkout. Set `REF` to your indexed reference FASTA. The VCF and CRAMs in this walkthrough use hg38 contig names such as `chr1`. For CRAM, use the reference used to encode the alignment. Keep the FASTA index (`.fai`) and each alignment index (`.bai` or `.crai`) alongside their inputs.

```bash
REF=/path/to/all_sequences.fa
mkdir -p example-results
```

### Annotate a TCGA-BRCA VCF, CSV, and TSV

Set `MUTECT2_VCF` to a TCGA-BRCA MuTect2 VCF you can access. Use the sample name in the VCF header if it differs from `TUMOR`. The preparation script keeps all chr1 VCF records and writes one CSV and TSV row per alternate allele using `CHROM`, `POS`, `REF`, and `ALT`. The generated files are local to your checkout. [NCI Genomic Data Commons DNA-Seq pipeline](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/DNA_Seq_Variant_Calling_Pipeline/)

```bash
MUTECT2_VCF=/path/to/tcga_brca.mutect2.vcf.gz
python examples/prepare_variant_examples.py "$MUTECT2_VCF" --chromosome chr1

dna-recap process vcf -i example-data/variants.chr1.vcf.gz -s TUMOR \
  -f "$REF" -o example-results/vcf.chr1.tsv

dna-recap process csv -i example-data/variants.chr1.csv \
  -f "$REF" -o example-results/csv.chr1.csv

dna-recap process csv -i example-data/variants.chr1.tsv \
  -f "$REF" -o example-results/tsv.chr1.tsv
```

The VCF workflow writes a classified-allele TSV and a compressed VCF with the `DNARECAP_CLASS` INFO field. By default it classifies `PASS` records with at least one alternate read in the selected sample’s FORMAT/AD. Use `-m 0` for a sites-only VCF or one without AD. Use `--ignore_filters` to include records with other FILTER values. For a dedicated negative-control VCF column, specify `--has_control --control_sample_name CONTROL` to apply the control-depth filter.

The table workflow retains every input row and adds `classification`, `mh` (microhomology), `lft_tmplt`, and `rt_tmplt`. Empty annotation fields indicate no classification. Column names are case insensitive, and the command accepts `.csv`, `.tsv`, and gzip-compressed versions of both.

### Process breaks in two CIBAR-seq samples

Both examples use [all seven chr1 guides](examples/guides.chr1.csv) and indexed chr1-only CRAMs in `examples/chr1-crams/`. Both samples are retinal pigment epithelial (RPE) cells with p53 and BRCA1 knocked out (p53KO–BRCA1KO). The SR007150 (MG126 Capture) comparison uses the RPE p53KO–BRCA1KO control from that run. The SR011707 comparison uses its RPE p53KO no-mgRNA control. Keep the four `.crai` indexes beside the CRAMs and use the full matching reference FASTA for `REF`. DNA-RECAP can still use the reference sequence at a breakend partner on another chromosome.

The chr1 CRAMs and their indexes are local example data. To recreate them from the lab alignments, use the commands below with samtools and the same `REF` as above.

<details>
<summary>Prepare the four chr1 CRAMs</summary>

```bash
SR007150_DIR=/storage1/fs1/krais/Active/SR007150_Krais_MG126_Capture/watchmaker
SR011707_DIR=/storage1/fs1/krais/Active/GTAC/2026-07-07_SR11707_CIBAR/SR011707_krais
mkdir -p examples/chr1-crams

make_chr1_cram() {
  samtools view -C -T "$REF" --output-fmt-option store_md=1 \
    --output-fmt-option store_nm=1 -o "$2" "$1" chr1 &&
  samtools index "$2"
}

make_chr1_cram \
  "$SR007150_DIR/SA_RPE_P53KO-BRCA1KO_72hMG126/SA_RPE_P53KO-BRCA1KO_72hMG126.cram" \
  examples/chr1-crams/SR007150-sample.chr1.cram
make_chr1_cram \
  "$SR007150_DIR/SA_RPE_P53KO-BRCA1KO_ctrl/SA_RPE_P53KO-BRCA1KO_ctrl.cram" \
  examples/chr1-crams/SR007150-control.chr1.cram
make_chr1_cram \
  "$SR011707_DIR/RPE_p53KO_BRCA1_KO_umi/RPE_p53KO_BRCA1_KO_umi.cram" \
  examples/chr1-crams/SR011707-sample.chr1.cram
make_chr1_cram \
  "$SR011707_DIR/RPE_p53KO_no_mgRNA_umi/RPE_p53KO_no_mgRNA_umi.cram" \
  examples/chr1-crams/SR011707-control.chr1.cram
```

</details>

From the checkout, run DNA-RECAP on the local subsets.

```bash
CRAMS=examples/chr1-crams
GUIDES=examples/guides.chr1.csv

dna-recap process breaks \
  -b "$CRAMS/SR007150-sample.chr1.cram" -cb "$CRAMS/SR007150-control.chr1.cram" \
  -i "$GUIDES" -f "$REF" -c chr1 -t 4 -o example-results/mg126.chr1.breaks.tsv

dna-recap process breaks \
  -b "$CRAMS/SR011707-sample.chr1.cram" -cb "$CRAMS/SR011707-control.chr1.cram" \
  -i "$GUIDES" -f "$REF" -c chr1 -t 4 -o example-results/sr011707.chr1.breaks.tsv
```

Each command writes an event TSV and a matching `.summary.tsv` with one summary per processed region. The default `--window 500` merges nearby guides and expands the sample and control fetch intervals on both sides. `--distance 25` limits calls by proximity to the PAM anchor. `--maxcontrol 0` removes events with detected control support.

`REF` means the read spans the region without a reported repair event. The summary’s `total_reads` describes retained records counted by read name within each event class. A read name can contribute to multiple classes. Use `sample_primary_molecules` and `control_usable_molecules` for distinct read-name denominators before event filtering, and `control_alt_counts` for per-event control support.

To run other samples, use their indexed alignments and a guide CSV with `guide_name,target_sequence,PAM,Chromosome,strand,pam_site,on_target`. Use 1-based PAM anchors and `+` or `-` strand values. Restrict the analysis with `-c` or omit it to process the entire guide table.

## License

[ISC License](LICENSE)
