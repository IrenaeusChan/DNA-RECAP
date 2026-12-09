from pathlib import Path
import random
from tempfile import TemporaryDirectory
import unittest

import pysam

from dnarecap.process.process import process_regions
from dnarecap.utils.tools import _bnd_alternate_sequence, add_normal_counts


def reverse_complement(bases):
    return bases.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def make_read(header, primary, partner, strands, clip_side, evidence):
    """Make a split read from two 60-base pieces with a known junction."""
    primary_start = 440 if clip_side == 'right' else 500
    partner_left_clip = (clip_side == 'right') == (strands[0] == strands[1])
    partner_start = 660 if partner_left_clip else 600
    primary_segment = primary[primary_start:primary_start + 60]
    partner_segment = partner[partner_start:partner_start + 60]
    if strands[0] != strands[1]:
        partner_segment = reverse_complement(partner_segment)

    read = pysam.AlignedSegment(header)
    read.query_name = evidence
    read.reference_id = 0
    read.reference_start = primary_start
    read.mapping_quality = 60
    read.flag = 16 if strands[0] == '-' else 0
    if clip_side == 'right':
        read.cigarstring = '60M60S'
        junction = primary_segment + partner_segment
        reference = primary[primary_start:primary_start + 120]
    else:
        read.cigarstring = '60S60M'
        junction = partner_segment + primary_segment
        reference = primary[primary_start - 60:primary_start + 60]
    read.query_sequence = reference if evidence == 'reference_decoy' else junction
    read.set_tag('NM', 0)
    sa_cigar = '60S60M' if partner_left_clip else '60M60S'
    sa_strand = strands[1]
    if evidence == 'wrong_partner_strand':
        sa_strand = '+' if sa_strand == '-' else '-'
    read.set_tag('SA', f'chrPartner,{partner_start + 1},{sa_strand},{sa_cigar},60,0;')
    return read


def write_bam(path, header, reads):
    with pysam.AlignmentFile(path, 'wb', header=header) as handle:
        for read in reads:
            handle.write(read)
    pysam.index(str(path))


class BreakendControlTest(unittest.TestCase):
    def test_realigns_both_clipping_sides_for_all_strand_pairs(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            rng = random.Random(0)
            primary, partner = [''.join(rng.choices('ACGT', k=1200)) for _ in range(2)]
            fasta = root / 'reference.fa'
            fasta.write_text(f'>chrPrimary\n{primary}\n>chrPartner\n{partner}\n')
            pysam.faidx(str(fasta))
            header = pysam.AlignmentHeader.from_dict({
                'HD': {'SO': 'coordinate'},
                'SQ': [
                    {'SN': 'chrPrimary', 'LN': len(primary)},
                    {'SN': 'chrPartner', 'LN': len(partner)},
                ],
            })

            for strands in ('++', '+-', '-+', '--'):
                for clip_side in ('left', 'right'):
                    with self.subTest(strands=strands, clip_side=clip_side):
                        junction, decoy, wrong_strand = [
                            make_read(header, primary, partner, strands, clip_side, evidence)
                            for evidence in ('junction', 'reference_decoy', 'wrong_partner_strand')
                        ]
                        sample = root / 'sample.bam'
                        write_bam(sample, header, [junction])
                        calls = process_regions(
                            sample, fasta, 'guide', 'chrPrimary', 499, 501,
                            [500], 100, 25, False,
                        )
                        bnd, = calls.itertuples()
                        self.assertEqual((bnd.type, bnd.strands, bnd.primary_clip_side),
                                         ('BND', strands, clip_side))
                        self.assertEqual(bnd.primary_boundary, 500)
                        with pysam.FastaFile(fasta) as reference:
                            alternate = _bnd_alternate_sequence(reference, bnd, flank=100)
                        self.assertIn(junction.query_sequence, alternate)

                        control = root / 'control.bam'
                        write_bam(control, header, [decoy, wrong_strand])
                        negative = add_normal_counts(
                            calls, control, fasta, 'chrPrimary', 499, 501, 100, 4, False,
                        )
                        self.assertEqual(negative['control_alt_counts'].tolist(), [0])

                        write_bam(control, header, [junction, decoy, wrong_strand])
                        positive = add_normal_counts(
                            calls, control, fasta, 'chrPrimary', 499, 501, 100, 4, False,
                        )
                        self.assertEqual(positive['control_alt_counts'].tolist(), [1])


if __name__ == '__main__':
    unittest.main()
