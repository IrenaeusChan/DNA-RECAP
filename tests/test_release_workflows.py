import csv
import gzip
from pathlib import Path
import random
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from click.testing import CliRunner
import pandas as pd
import pysam

from dnarecap.cli import cli
from dnarecap.process import scarmapper


def write_bam(path, sequence, include_deletion):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chrDemo", "LN": len(sequence)}]}
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        reads = [("reference_read", "100M", sequence[150:250], 0)]
        if include_deletion:
            reads.append(("deletion_read", "50M2D50M", sequence[150:200] + sequence[202:252], 2))
        for name, cigar, bases, mismatches in reads:
            read = pysam.AlignedSegment(bam.header)
            read.query_name = name
            read.reference_id = 0
            read.reference_start = 150
            read.mapping_quality = 60
            read.cigarstring = cigar
            read.query_sequence = bases
            read.query_qualities = pysam.qualitystring_to_array("I" * len(bases))
            read.set_tag("NM", mismatches)
            bam.write(read)
    pysam.index(str(path))


def write_fixtures(out):
    rng = random.Random(43)
    sequence = "".join(rng.choices("ACGT", k=500))
    fasta = out / "reference.fa"
    fasta.write_text(f">chrDemo\n{sequence}\n")
    pysam.faidx(str(fasta))
    ref, alt = sequence[199:202], sequence[199]
    (out / "variants.csv").write_text(f"CHROM,POS,REF,ALT,example\nchrDemo,200,{ref},{alt},deletion\n")
    (out / "variants.vcf").write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chrDemo,length=500>\n"
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\n"
        f"chrDemo\t200\t.\t{ref}\t{alt}\t60\tPASS\t.\tAD\t1,1\n"
    )
    (out / "guides.csv").write_text(
        "guide_name,target_sequence,PAM,Chromosome,strand,pam_site,on_target\n"
        f"demo_guide,{sequence[178:198]},{sequence[198:201]},chrDemo,+,199,Yes\n"
    )
    write_bam(out / "sample.bam", sequence, include_deletion=True)
    write_bam(out / "control.bam", sequence, include_deletion=False)


class ReleaseWorkflowsTest(unittest.TestCase):
    def setUp(self):
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.work = Path(work.name)
        write_fixtures(self.work)
        self.runner = CliRunner()

    def invoke(self, *args):
        result = self.runner.invoke(cli, [str(arg) for arg in args])
        self.assertEqual(result.exit_code, 0, result.output or repr(result.exception))
        return result.output

    def table(self, filename, delimiter='\t'):
        with (self.work / filename).open() as handle:
            return list(csv.DictReader(handle, delimiter=delimiter))

    def breaks(self, guides, output, *options):
        self.invoke(
            'process', 'breaks', '-b', self.work / 'sample.bam',
            '-cb', self.work / 'control.bam', '-i', self.work / guides,
            '-f', self.work / 'reference.fa', '-o', self.work / output, *options,
        )

    def test_vcf_uses_each_alternate_alleles_depth(self):
        path = self.work / 'variants.vcf'
        lines = path.read_text().splitlines()
        fields = lines[-1].split('\t')
        fields[4] = f'{fields[3]}A,{fields[4]}'
        fields[-1] = '10,0,3'
        lines[-1] = '\t'.join(fields)
        path.write_text('\n'.join(lines) + '\n')
        self.invoke(
            'process', 'vcf', '-i', path, '-c', 'chrDemo',
            '-f', self.work / 'reference.fa', '-o', self.work / 'variants.tsv',
        )
        rows = self.table('variants.tsv')
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]['sample_alt_counts'], '3')
        with pysam.VariantFile(self.work / 'variants.annotated.vcf.gz') as vcf:
            variant = next(iter(vcf))
            self.assertEqual(variant.info['DNARECAP_CLASS'], ('.', 'NHEJ'))

    def test_tsv_annotation_preserves_rows_and_columns(self):
        text = (self.work / 'variants.csv').read_text().replace(',', '\t')
        input_file = self.work / 'variants.tsv'
        input_file.write_text(text)
        self.invoke(
            'process', 'csv', '-i', input_file,
            '-f', self.work / 'reference.fa', '-o', self.work / 'annotated.tsv.gz', '-t', '2',
        )
        with gzip.open(self.work / 'annotated.tsv.gz', 'rt') as handle:
            row = next(csv.DictReader(handle, delimiter='\t'))
        self.assertEqual(row['example'], 'deletion')
        self.assertEqual(row['classification'], 'NHEJ')

    def test_breaks_outputs_events_and_denominators_without_hr(self):
        self.breaks('guides.csv', 'breaks.tsv', '-w', '50', '-t', '2')
        rows = self.table('breaks.tsv')
        self.assertEqual({row['type'] for row in rows}, {'REF', 'INDEL'})
        self.assertTrue(all(row['control_usable_read_records'] == '1' for row in rows))
        summary, = self.table('breaks.summary.tsv')
        self.assertEqual(summary['retained_molecules'], '2')
        self.assertEqual(summary['retained_repaired_molecules'], '1')
        self.assertFalse(any('hr_' in field for field in (*rows[0], *summary)))
        self.assertNotIn('hr_template', self.invoke('process', '--help'))
        self.assertEqual(set(cli.commands['process'].commands), {'vcf', 'csv', 'breaks'})

    def test_scarmapper_reuses_reference_and_allele_results(self):
        variant = pd.read_csv(self.work / 'variants.csv').rename(columns=str.lower)
        variant['type'] = 'INDEL'
        other = variant.assign(alt=variant['alt'] + 'C')
        rows = pd.concat([variant, other, variant], ignore_index=True)
        fasta = self.work / 'reference.fa'
        with patch.object(scarmapper.pysam, 'FastaFile', wraps=pysam.FastaFile) as open_fasta:
            with patch.object(scarmapper, '_indel_scars', wraps=scarmapper._indel_scars) as lookup:
                annotated = scarmapper.run_scarmapper(rows, fasta)
        open_fasta.assert_called_once_with(fasta)
        self.assertEqual(lookup.call_count, 2)
        self.assertEqual(len(annotated), 3)
        pd.testing.assert_series_equal(annotated.iloc[0], annotated.iloc[2], check_names=False)

    def test_empty_breaks_region_gets_summary(self):
        (self.work / 'empty.csv').write_text(
            (self.work / 'guides.csv').read_text().replace(',199,', ',450,')
        )
        self.breaks('empty.csv', 'empty.tsv', '-w', '5')
        self.assertEqual(self.table('empty.tsv'), [])
        summary, = self.table('empty.summary.tsv')
        self.assertEqual(summary['sample_window_read_records'], '0')
        self.assertEqual(summary['control_interval_start'], '444')
        self.assertEqual(summary['retained_molecules'], '0')


if __name__ == '__main__':
    unittest.main()
