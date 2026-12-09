"""Extract one chromosome from a real VCF and write matching CSV and TSV input."""

import argparse
import csv
from pathlib import Path

import pysam


def prepare_examples(vcf_path, chromosome, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = output_dir / f'variants.{chromosome}'
    output_vcf = Path(f'{prefix}.vcf.gz')
    if output_vcf.resolve() == vcf_path.resolve():
        raise ValueError('Choose an output directory that keeps the original VCF separate.')

    with pysam.VariantFile(vcf_path) as source:
        if chromosome not in source.header.contigs:
            raise ValueError(f'{chromosome} is absent from the VCF header. Check the contig name.')
        if source.index is None:
            records = (record for record in source if record.chrom == chromosome)
        else:
            records = source.fetch(chromosome)
        with (
            pysam.VariantFile(output_vcf, 'wz', header=source.header) as subset,
            Path(f'{prefix}.csv').open('w', newline='') as comma_file,
            Path(f'{prefix}.tsv').open('w', newline='') as tab_file,
        ):
            csv_writer = csv.writer(comma_file)
            tsv_writer = csv.writer(tab_file, delimiter='\t')
            header = ('CHROM', 'POS', 'REF', 'ALT')
            csv_writer.writerow(header)
            tsv_writer.writerow(header)
            num_records = num_alleles = 0
            for record in records:
                subset.write(record)
                num_records += 1
                for alternate in record.alts or ():
                    allele = (record.chrom, record.pos, record.ref, alternate)
                    csv_writer.writerow(allele)
                    tsv_writer.writerow(allele)
                    num_alleles += 1

    pysam.tabix_index(str(output_vcf), preset='vcf', force=True)
    print(f'{chromosome}: {num_records} VCF records and {num_alleles} allele rows in each table.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('vcf', type=Path, help='Path to an accessible VCF or VCF.gz')
    parser.add_argument('--chromosome', default='chr1', help='VCF chromosome name (default: chr1)')
    parser.add_argument('--output-dir', type=Path, default=Path('example-data'))
    args = parser.parse_args()
    try:
        prepare_examples(args.vcf, args.chromosome, args.output_dir)
    except (OSError, ValueError) as exc:
        parser.exit(1, f'{exc}\n')
