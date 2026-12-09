import pandas as pd
import pyranges as pr
import re
import pysam
import gzip
from tqdm import tqdm
from clint.textui import indent
import dnarecap.utils.logger as log
import biotite.sequence.align as align
import biotite.sequence as seq

def process_input_file(input_file, window, chromosome, verbose=False):
    """
    Load and validate the input file.
    """
    input_df = pd.read_csv(input_file, keep_default_na=False)
    input_df['End'] = input_df['pam_site']
    input_df['Start'] = input_df['pam_site'] - 1
    input_df['guide_name'] = input_df['guide_name'].astype(str)
    input_df['PAM'] = input_df['PAM'].astype(str)
    if 'HR_mutation' in input_df and input_df['HR_mutation'].astype(str).str.strip().ne('').any():
        log.logit("HR_mutation values are ignored. Use guide regions without an HR donor for v1.0.0 analysis.", color='yellow')
    input_df['strand'] = input_df['strand'].astype(str)
    input_df['info'] = input_df.apply(lambda row: f"{row['guide_name']},{row['target_sequence']},{row['Chromosome']},{row['pam_site']},{row['strand']}", axis=1)
    input_df['ontarget'] = input_df['on_target'] # This can be used because our multiguide RNA can have multiple off-target regions

    # make pyranges object
    input_pr = pr.PyRanges(input_df[['Chromosome','Start','End','guide_name','pam_site','PAM','strand','info','ontarget']])

    # Cluster the intervals
    input_pr = input_pr.cluster(slack=window)
    merged_pr = input_pr.merge(by='Cluster', strand=False, slack=window)
    merged_df = merged_pr.df.join(input_pr.df.groupby('Cluster')['guide_name'].agg(list).reset_index().set_index('Cluster'),on='Cluster',how='left')
    merged_df = merged_df.join(input_pr.df.groupby('Cluster')['pam_site'].agg(list).reset_index().set_index('Cluster'),on='Cluster',how='left')
    merged_df = merged_df.join(input_pr.df.groupby('Cluster')['PAM'].agg(list).reset_index().set_index('Cluster'),on='Cluster',how='left')
    merged_df = merged_df.join(input_pr.df.groupby('Cluster')['strand'].agg(list).reset_index().set_index('Cluster'),on='Cluster',how='left')
    merged_df = merged_df.join(input_pr.df.groupby('Cluster')['info'].agg(list).reset_index().set_index('Cluster'),on='Cluster',how='left')
    merged_df = merged_df.join(input_pr.df.groupby('Cluster')['ontarget'].agg(list).reset_index().set_index('Cluster'),on='Cluster',how='left')

    if chromosome is not None:
        log.logit(f"Processing ONLY chromosome {chromosome}")
        merged_df = merged_df[merged_df['Chromosome'] == chromosome]
    if merged_df.empty:
        raise ValueError("No guide sites match the requested input and chromosome.")
    return merged_df

# make cigar tuples from a cigar string
def make_cigar_tuples(cigar):
    cigar_dict = {'M': 0, 'I': 1, 'D': 2, 'N': 3, 'S': 4, 'H': 5, 'P': 6, '=': 7, 'X': 8}
    # use regex to parse cigar string into tuples
    cigar_tuples = re.findall(r'(\d+)([MIDNSHP=X])', cigar)
    cigar_tuples = [(cigar_dict[operation],int(length)) for length, operation in cigar_tuples]
    return cigar_tuples

def cigar_summary(cigar):
    # use regex to parse cigar string into tuples
    cigar_tuples = re.findall(r'(\d+)([MIDNSHP=X])', cigar)
    cigar_sum = { 'M': 0, 'I': 0, 'D': 0, 'N': 0, 'S': 0, 'H': 0, 'P': 0, '=': 0, 'X': 0 }
    for length, operation in cigar_tuples:
        cigar_sum[operation] += int(length)

    return cigar_sum

def revcomp(seq):
    tab = str.maketrans('ACGTacgtRYMKrymkVBHDvbhd', 'TGCAtgcaYRKMyrkmBVDHbvdh') # maketrans <- maps the reverse complement
    return seq.translate(tab)[::-1] # translate(x)[::-1] <- works backward through the string, effectively reversing the string

# complement function
def comp(sequence):
    complement = {
        'A': 'T', 'T': 'A', 
        'C': 'G', 'G': 'C',
        'a': 't', 't': 'a', 
        'c': 'g', 'g': 'c',
        'N': 'N', 'n': 'n'
    }
    return ''.join(complement.get(base, base) for base in sequence[::-1])

def process_soft_clipping(read, cigar, leftSoftClip, rightSoftClip, read_strand, read_reference_start, read_reference_end, regionStart, regionSeq, window, maxNM, svDistanceThreshold, verbose):
    """
    Adjust alignment cigars for soft clips and supplementary alignments.
    """
    minSecMapQual = 10
    minSoftClipLength = 5

    # Unused parameters
    saAlignmentTolerance = 5
    deletionDistanceThreshold = 1_000

    # Get left soft clip length
    if cigar[0][0] == 4: leftSoftClip = cigar[0][1]
    # Get right soft clip length
    if cigar[-1][0] == 4: rightSoftClip = cigar[-1][1]

    # This adjusts alignment cigars for soft clips and supplementary alignments. 
    # It extends the cigar if the softclips map nearby and therefore the read has a deletion.

    # Process left soft clip, if present
    if leftSoftClip > rightSoftClip:
        # First check for local supplementary alignments 
        sChr, sPos, sStrand, sCigar, sMq, sNm = read.get_tag('SA').split(';')[0].split(',') if read.has_tag('SA') else [None,None,None,None,None,None]

        if (sChr != None and int(sMq)>=minSecMapQual and
            int(sNm)<maxNM and sChr == read.reference_name and
            sStrand == read_strand and int(sPos) < read_reference_start and
            abs(int(sPos) - read_reference_start) < svDistanceThreshold):
            
            sPos = int(sPos)
            sCigarTuples = make_cigar_tuples(sCigar)

            if sCigarTuples[-1][0] >= 4 and sCigarTuples[0][0] == 0 and sCigarTuples[0][1] == cigar[0][1]:
                cigar = sCigarTuples[:-1] + [(2,read_reference_start-sPos-1)] + cigar[1:]

            else:
                # If there is a supplementary alignment, then realign the entire read to the reference sequence
                cigar = make_cigar_tuples(align.write_alignment_to_cigar(align.align_optimal(seq.NucleotideSequence(regionSeq[sPos-regionStart:read_reference_end-regionStart+1]), #seq.NucleotideSequence(fasta.fetch(chr,sPos-1,read_reference_end)),
                                                                            seq.NucleotideSequence(read.query_sequence),
                                                                            matrix=align.SubstitutionMatrix.std_nucleotide_matrix(),
                                                                            gap_penalty=(-10,-1),local=False,max_number=1)[0]))
            read_reference_start = sPos

        else:
            # If the left soft clip is long enough, see if it supports a deletion within window
            # this performs an exact match and so isnt ideal, but should be good enough for now
            if leftSoftClip >= minSoftClipLength:
                clippedSeq = read.query_sequence[:leftSoftClip]
                refSeq = regionSeq[read_reference_start - regionStart - window + 1:read_reference_start - regionStart +  1] #fasta.fetch(chr,read_reference_start - window,read_reference_start)
                # Find the position of the left-most occurance of clippedSeq in refSeq
                leftClipPos = refSeq.rfind(clippedSeq)
                # Irenaeus Edit: leftClipPos < len(refSeq) - len(clippedSeq) to avoid cases where the clippedSeq is found at the very end and there is no detectable deletion
                if leftClipPos != -1 and leftClipPos < len(refSeq) - len(clippedSeq):
                    delSeq = refSeq[leftClipPos + len(clippedSeq)-1:]
                    cigar = [(0,len(clippedSeq))] + [(2,len(delSeq))] + cigar[1:]
                    read_reference_start = read_reference_end - sum([x[1] for x in cigar if x[0] == 0 or x[0] == 2 or x[0] == 3]) + 1

    # Process right soft clip, if present
    if rightSoftClip > leftSoftClip:
        # first check for local supplementary alignments 
        sChr, sPos, sStrand, sCigar, sMq, sNm = read.get_tag('SA').split(';')[0].split(',') if read.has_tag('SA') else [None,None,None,None,None,None]

        if (sChr != None):
            sPos = int(sPos)
            sCigarTuples = make_cigar_tuples(sCigar)

            if (int(sMq)>=minSecMapQual and sCigarTuples[0][0] >= 4 and sCigarTuples[-1][0] == 0 and
                int(sNm)<maxNM and sChr == read.reference_name and 
                sStrand == read_strand and int(sPos) > read_reference_end and 
                int(sPos) - read_reference_end < svDistanceThreshold):
            
                if sCigarTuples[0][0] >= 4 and sCigarTuples[-1][0] == 0 and sCigarTuples[-1][1] == cigar[-1][1]:
                    cigar = cigar[:-1] + [(2,sPos-read_reference_end)] + sCigarTuples[1:]

                else:
                    cigar = make_cigar_tuples(align.write_alignment_to_cigar(align.align_optimal(seq.NucleotideSequence(regionSeq[read_reference_start-regionStart:sPos-regionStart+sum([x[1] for x in sCigarTuples if x[0] == 0 or x[0] == 2 or x[0] == 3])]), #fasta.fetch(chr,read_reference_start-1,sPos-1+sum([x[1] for x in sCigarTuples if x[0] == 0 or x[0] == 2 or x[0] == 3]))),
                                                                                seq.NucleotideSequence(read.query_sequence),
                                                                                matrix=align.SubstitutionMatrix.std_nucleotide_matrix(),
                                                                                gap_penalty=(-10,-1),local=False,max_number=1)[0]))

            read_reference_end = read_reference_start + sum([x[1] for x in cigar if x[0] == 0 or x[0] == 2 or x[0] == 3])

        else:
            # If the left soft clip is long enough, see if it supports a deletion within deletionDistanceThreshold
            # Basically, if there is a deletion that is being mislabeled as a soft clip, this will find it
            # this performs an exact match and so isnt ideal, but should be good enough for now
            if rightSoftClip >= minSoftClipLength:                    
                clippedSeq = read.query_sequence[-rightSoftClip:]
                refSeq = regionSeq[read_reference_end-regionStart:read_reference_end-regionStart + window] #fasta.fetch(chr,read_reference_end,read_reference_end + window)
                # Find the position of the left-most occurance of clippedSeq in refSeq
                rightClipPos = refSeq.find(clippedSeq)
                # Irenaeus Edit: rightClipPos > 0 to avoid cases where the clippedSeq is found at position 0 and there is no detectable deletion
                if rightClipPos != -1 and rightClipPos > 0:
                    delSeq = refSeq[0:rightClipPos]
                    cigar = cigar[:-1] + [(2,len(delSeq))] + [(0,len(clippedSeq))]
                    read_reference_end = read_reference_start + sum([x[1] for x in cigar if x[0] == 0 or x[0] == 2 or x[0] == 3])

    return cigar, leftSoftClip, rightSoftClip, read_reference_start, read_reference_end

def _iter_cigar_events(read):
    """Yield insertion and deletion events from a read's CIGAR in reference coordinates."""
    if read.cigartuples is None:
        return

    ref_pos = read.reference_start
    for op, length in read.cigartuples:
        if op in (0, 7, 8):  # M, =, X
            ref_pos += length
        elif op == 2:  # D
            yield ("D", ref_pos, ref_pos + length, length)
            ref_pos += length
        elif op == 3:  # N
            # Skipped reference sequence consumes reference coordinates but is
            # not itself an INDEL event for this workflow.
            ref_pos += length
        elif op == 1:  # I
            yield ("I", ref_pos, ref_pos, length)

def parse_sa_tag(read):
    """Parse valid supplementary-alignment records from a read's ``SA`` tag.

    Coordinates in the returned dictionaries are 1-based and inclusive.  A
    malformed SA entry is ignored rather than making a high-depth control
    region fail partway through processing.
    """
    if read is None or not read.has_tag('SA'):
        return []

    records = []
    for entry in str(read.get_tag('SA')).split(';'):
        if not entry:
            continue
        fields = entry.split(',')
        if len(fields) < 6:
            continue
        chrom, position, strand, cigar, mapq, nm = fields[:6]
        try:
            position = int(position)
            mapq = int(mapq)
            nm = int(nm)
            cigar_tuples = make_cigar_tuples(cigar)
        except (TypeError, ValueError):
            continue
        reference_span = sum(
            length for operation, length in cigar_tuples
            if operation in (0, 2, 3, 7, 8)
        )
        if not chrom or strand not in ('+', '-') or reference_span <= 0:
            continue
        records.append({
            'chrom': chrom,
            'start': position,
            'end': position + reference_span - 1,
            'strand': strand,
            'mapq': mapq,
            'nm': nm,
        })
    return records


def _bnd_partner_matches(read, variant, sa_records=None, position_slop=50):
    """Require an SA partner compatible with a reported BND junction."""
    if read is None:
        return False
    if sa_records is None:
        sa_records = parse_sa_tag(read)
    if not sa_records:
        return False

    try:
        partner_position = int(float(variant.pos2))
    except (AttributeError, TypeError, ValueError):
        return False

    partner_chrom = str(getattr(variant, 'chrom2', ''))
    orientation = str(getattr(variant, 'strands', ''))
    if len(orientation) != 2 or orientation[0] not in '+-' or orientation[1] not in '+-':
        return False
    primary_strand = '-' if read.is_reverse else '+'
    if primary_strand != orientation[0]:
        return False

    for sa in sa_records:
        if sa['mapq'] < 10:
            continue
        if sa['chrom'] != partner_chrom or sa['strand'] != orientation[1]:
            continue
        # ``read_to_bndinfo()`` uses either SA start/end, occasionally with a
        # one-base junction adjustment.  Accept all four representations.
        observed_positions = (sa['start'], sa['end'], sa['start'] - 1, sa['end'] + 1)
        if min(abs(position - partner_position) for position in observed_positions) <= position_slop:
            return True
    return False


def _bnd_support_score(read, variant, position_slop=10, partner_slop=50,
                       sa_records=None):
    """Cheap evidence scorer for BND-supporting reads."""
    if read is None:
        return 0
    if read.cigartuples is None:
        return 0
    if read.is_mapped is False:
        return 0
    if read.is_duplicate or read.is_secondary or read.is_supplementary:
        return 0
    if read.mapping_quality == 0:
        return 0

    score = 0

    # Strong split-read signal.  Matching only the primary breakpoint caused
    # dense HR-template regions to create millions of impossible BND pairs.
    if not _bnd_partner_matches(read, variant, sa_records, partner_slop):
        return 0
    score += 3

    # Soft/hard clipping is useful for BND-like reads
    clip_len = sum(length for op, length in read.cigartuples if op in (4, 5))
    if clip_len >= 4:
        score += 2

    # Discordant pair evidence
    if read.is_paired:
        if read.mate_is_unmapped:
            score += 2
        elif read.next_reference_name != read.reference_name:
            score += 2
        elif abs(read.template_length) > 500:
            score += 1

    # Require some real aligned span, not just a tiny fragment
    mapped_len = sum(length for op, length in read.cigartuples if op in (0, 2, 3))
    if mapped_len >= 12:
        score += 1

    # Better mapping quality helps avoid noisy matches
    if read.mapping_quality >= 20:
        score += 1

    # Coarse positional overlap with the event
    pos = int(getattr(variant, "pos", 0))
    pos2 = getattr(variant, "pos2", None)

    if pos2 is not None:
        lo = min(pos, int(pos2))
        hi = max(pos, int(pos2))
        if read.reference_start <= hi + position_slop and read.reference_end >= lo - position_slop:
            score += 1
    else:
        if read.reference_start <= pos + position_slop and read.reference_end >= pos - position_slop:
            score += 1

    return score

def read_supports_variant(read, variant, min_score=4, position_slop=10,
                          size_slop=2, bnd_partner_slop=50,
                          sa_records=None):
    """Fast pre-filter to avoid aligning reads that cannot support the variant."""
    if read.cigartuples is None:
        return False

    variant_type = variant.type
    if variant_type == "BND":
        return _bnd_support_score(
            read, variant, position_slop=position_slop,
            partner_slop=bnd_partner_slop, sa_records=sa_records,
        ) >= min_score

    variant_ref = str(variant.ref)
    variant_alt = str(variant.alt)
    expected_del_size = len(variant_ref) - len(variant_alt)
    expected_ins_size = len(variant_alt) - len(variant_ref)

    variant_start = int(variant.pos)
    variant_end = variant_start + max(len(variant_ref), len(variant_alt))

    for event_type, event_start, event_end, event_size in _iter_cigar_events(read):
        if expected_del_size > 0 and event_type == "D":
            if abs(event_size - expected_del_size) <= size_slop and (
                event_start <= variant_end + position_slop
                and event_end >= variant_start - position_slop
            ):
                return True

        elif expected_ins_size > 0 and event_type == "I":
            if abs(event_size - expected_ins_size) <= size_slop and abs(event_start - variant_start) <= position_slop:
                return True

    return expected_del_size <= 0 and expected_ins_size <= 0

class _VariantCandidateIndex:
    """Reusable event index for bounded control-read processing."""

    def __init__(self, variants):
        from bisect import bisect_left, bisect_right

        self._bisect_left = bisect_left
        self._bisect_right = bisect_right
        self.variant_records = {row.Index: row for row in variants.itertuples()}
        self.variant_order = {idx: order for order, idx in enumerate(self.variant_records)}
        self.deletion_index = {}
        self.insertion_index = {}
        self.bnd_entries = []
        self.bnd_partner_index = {}
        self.max_ref_length = 1
        self._positions = {}

        for idx, variant in self.variant_records.items():
            try:
                position = int(variant.pos)
            except (TypeError, ValueError):
                continue

            ref_length = len(str(variant.ref))
            self.max_ref_length = max(self.max_ref_length, ref_length)
            if variant.type == 'BND':
                self.bnd_entries.append((position, idx))
                orientation = str(getattr(variant, 'strands', ''))
                partner_chrom = str(getattr(variant, 'chrom2', ''))
                if len(orientation) == 2 and partner_chrom:
                    self.bnd_partner_index.setdefault(
                        (partner_chrom, orientation[0], orientation[1]), []
                    ).append((position, idx))
                continue

            expected_del_size = ref_length - len(str(variant.alt))
            expected_ins_size = len(str(variant.alt)) - ref_length
            if expected_del_size > 0:
                self.deletion_index.setdefault(expected_del_size, []).append((position, idx))
            elif expected_ins_size > 0:
                self.insertion_index.setdefault(expected_ins_size, []).append((position, idx))

        for index in (list(self.deletion_index.values()) +
                      list(self.insertion_index.values()) +
                      list(self.bnd_partner_index.values())):
            index.sort(key=lambda item: item[0])
        self.bnd_entries.sort(key=lambda item: item[0])

    def _entries(self, index, left, right):
        if not index:
            return ()
        cache_key = id(index)
        positions = self._positions.get(cache_key)
        if positions is None:
            positions = [item[0] for item in index]
            self._positions[cache_key] = positions
        return index[self._bisect_left(positions, left):self._bisect_right(positions, right)]

    def pairs_for_read(self, read, bnd_threshold=4, bnd_partner_slop=50,
                       diagnostics=None):
        """Return candidate pairs for one read without scanning every variant."""
        candidate_indices = set()

        if self.bnd_entries and read.has_tag('SA'):
            left = read.reference_start - 50 - self.max_ref_length
            right = read.reference_end + 50
            primary_candidates = self._entries(self.bnd_entries, left, right)
            if diagnostics is not None:
                diagnostics['bnd_primary_candidates'] = diagnostics.get('bnd_primary_candidates', 0) + len(primary_candidates)

            sa_records = parse_sa_tag(read)
            if diagnostics is not None:
                diagnostics['bnd_sa_records'] = diagnostics.get('bnd_sa_records', 0) + len(sa_records)
            read_strand = '-' if read.is_reverse else '+'
            partner_indices = set()
            for sa in sa_records:
                index = self.bnd_partner_index.get((sa['chrom'], read_strand, sa['strand']), [])
                partner_indices.update(idx for _, idx in self._entries(index, left, right))
            if diagnostics is not None:
                diagnostics['bnd_partner_candidates'] = diagnostics.get('bnd_partner_candidates', 0) + len(partner_indices)
            for idx in partner_indices:
                variant = self.variant_records[idx]
                if (read.reference_start <= variant.pos + len(variant.ref) + 50 and
                    read.reference_end >= variant.pos - 50 and
                    read_supports_variant(
                        read, variant, min_score=bnd_threshold,
                        bnd_partner_slop=bnd_partner_slop,
                        sa_records=sa_records,
                    )):
                    candidate_indices.add(idx)

        # INDEL candidates are indexed by the CIGAR event position and size.
        for event_type, event_start, event_end, event_size in _iter_cigar_events(read):
            if event_type == 'D':
                event_indices = (
                    idx
                    for size in range(max(1, event_size - 2), event_size + 3)
                    for _, idx in self._entries(
                        self.deletion_index.get(size, []),
                        event_start - self.max_ref_length - 10,
                        event_end + 10,
                    )
                )
            elif event_type == 'I':
                event_indices = (
                    idx
                    for size in range(max(1, event_size - 2), event_size + 3)
                    for _, idx in self._entries(
                        self.insertion_index.get(size, []),
                        event_start - 10,
                        event_start + 10,
                    )
                )
            else:
                continue

            for idx in event_indices:
                variant = self.variant_records[idx]
                if (read.reference_start <= variant.pos + len(variant.ref) + 50 and
                    read.reference_end >= variant.pos - 50 and
                    read_supports_variant(read, variant, min_score=bnd_threshold)):
                    candidate_indices.add(idx)

        return [
            (read, idx)
            for idx in sorted(candidate_indices, key=self.variant_order.__getitem__)
        ]


def get_read_variant_pairs(reads, variants, bnd_threshold=4, bnd_partner_slop=50,
                           diagnostics=None):
    """Find plausible read/variant pairs without a Cartesian scan."""
    if len(variants) == 0:
        return []
    candidate_index = _VariantCandidateIndex(variants)
    pairs = []
    for read in reads:
        pairs.extend(candidate_index.pairs_for_read(
            read, bnd_threshold=bnd_threshold,
            bnd_partner_slop=bnd_partner_slop,
            diagnostics=diagnostics,
        ))
    return pairs

def quick_cigar_check(read, variant_ref, variant_alt):
    """Quick check if read CIGAR could support this variant without alignment"""
    expected_del_size = len(variant_ref) - len(variant_alt)
    expected_ins_size = len(variant_alt) - len(variant_ref)
    
    if expected_del_size > 0:  # Deletion variant
        # Check if read has deletion of approximately the right size
        cigar_deletions = sum(length for op, length in read.cigartuples if op == 2)
        return abs(cigar_deletions - expected_del_size) <= 2  # Allow some tolerance
    
    elif expected_ins_size > 0:  # Insertion variant
        # Check if read has insertion of approximately the right size
        cigar_insertions = sum(length for op, length in read.cigartuples if op == 1)
        return abs(cigar_insertions - expected_ins_size) <= 2
    
    return True  # For other cases, allow through

def classify_variant_type(ref, alt):
    # Handle missing or invalid data
    if pd.isna(ref) or pd.isna(alt) or ref == '' or alt == '':
        return 'UNKNOWN'
    
    ref = str(ref).upper()
    alt = str(alt).upper()
    
    # REF call (no variant)
    if ref == alt or alt == '.':
        return 'REF'  
    elif len(ref) == 1 and len(alt) == 1:
        return 'SNV'
    
    return 'INDEL'

def _control_read_key(read):
    """Return a stable key for one logical control read record."""
    # Paired reads share query_name, so include the read number.  Supplementary
    # alignments with the same read number are intentionally collapsed later
    # when control support is counted per variant/read.
    return (read.query_name, bool(read.is_read1), bool(read.is_read2))


def batch_align_reads(df, read_variant_pairs, alignment_matrix, gap_penalty,
                      diagnostics=None, bnd_partner_slop=50,
                      bnd_threshold=4):
    """Process alignments in batches to reduce object creation overhead"""
    variant_records = {row.Index: row for row in df.itertuples()}
    results = []
    
    # Pre-convert sequences to reduce repeated conversions
    sequence_cache = {}
    if diagnostics is None:
        diagnostics = {}
    
    for read, variant_idx in tqdm(read_variant_pairs, desc="Aligning reads to variants", unit="pairs"):
        variant = variant_records[variant_idx]
        
        # Cache sequence objects, if the sequence already exists, reuse it
        read_key = _control_read_key(read)
        if read_key not in sequence_cache:
            sequence_cache[read_key] = seq.NucleotideSequence(read.query_sequence)
        
        ref_key = f"{variant_idx}_ref"
        alt_key = f"{variant_idx}_alt"
        
        if ref_key not in sequence_cache:
            sequence_cache[ref_key] = seq.NucleotideSequence(variant.refseq)
            sequence_cache[alt_key] = seq.NucleotideSequence(variant.altseq)
        
        read_seq = sequence_cache[read_key]
        ref_seq = sequence_cache[ref_key]
        alt_seq = sequence_cache[alt_key]
        
        # Quick pre-screen
        #if not quick_cigar_check(read, variant.ref, variant.alt):
        #    continue
        # Rather than checking if the read supports the variant based on CIGAR, we can use a more general check to see if the read could possibly support the variant based on position and type.
        if not read_supports_variant(
            read, variant, min_score=bnd_threshold,
            bnd_partner_slop=bnd_partner_slop,
        ):
            diagnostics['alignment_prefilter_rejected'] = diagnostics.get('alignment_prefilter_rejected', 0) + 1
            continue
        diagnostics['alignment_attempts'] = diagnostics.get('alignment_attempts', 0) + 1

        # Perform alignments
        ref_align = align.align_optimal(ref_seq, read_seq, 
                                      matrix=alignment_matrix, gap_penalty=gap_penalty,
                                      local=True, terminal_penalty=False, max_number=1)[0]
        alt_align = align.align_optimal(alt_seq, read_seq,
                                      matrix=alignment_matrix, gap_penalty=gap_penalty,
                                      local=True, terminal_penalty=False, max_number=1)[0]
        
        results.append((variant_idx, read, ref_align, alt_align))
    
    return results

CONTROL_METRIC_COLUMNS = (
    'control_total_counts',
    'control_alt_molecule_count',
    'control_window_read_records',
    'control_primary_read_records',
    'control_primary_molecules',
    'control_usable_read_records',
    'control_usable_molecules',
    'control_interval_start',
    'control_interval_end',
    'control_flank',
)


def _empty_control_metrics(interval_start=0, interval_end=0, window=0):
    return {
        'control_total_counts': 0,
        'control_alt_molecule_count': 0,
        'control_window_read_records': 0,
        'control_primary_read_records': 0,
        'control_primary_molecules': 0,
        'control_usable_read_records': 0,
        'control_usable_molecules': 0,
        'control_interval_start': interval_start,
        'control_interval_end': interval_end,
        # Retained output name for compatibility.  It is always the shared
        # process-breaks --window value, never an independent setting.
        'control_flank': window,
    }


def _apply_control_metrics(frame, control_metrics):
    frame = frame.copy()
    if 'control_alt_counts' not in frame.columns:
        frame['control_alt_counts'] = 0
    for column in CONTROL_METRIC_COLUMNS:
        frame[column] = control_metrics.get(column, 0)
    return frame


# Add control counts back to REF rows after the control-only path.
def _restore_control_rows(processed_df, ref_df, control_metrics):
    # Keep the integer input accepted by the previous helper for compatibility
    # with callers that only supplied the legacy denominator.
    if not isinstance(control_metrics, dict):
        legacy_total = int(control_metrics)
        control_metrics = _empty_control_metrics()
        control_metrics['control_total_counts'] = legacy_total

    frames = []
    if len(processed_df) > 0:
        frames.append(_apply_control_metrics(processed_df, control_metrics))
    if not ref_df.empty:
        ref_df = ref_df.assign(control_alt_counts=0)
        frames.append(_apply_control_metrics(ref_df, control_metrics))
    if not frames:
        return _apply_control_metrics(processed_df, control_metrics)
    return pd.concat(frames, ignore_index=True, sort=False)


def _is_primary_read(read):
    return not (
        read.is_mapped is False or read.is_duplicate is True or
        read.is_secondary is True or read.is_supplementary is True or
        read.mapping_quality == 0
    )


def _chunked(items, chunk_size):
    for start in range(0, len(items), chunk_size):
        yield items[start:start + chunk_size]


def _bnd_alternate_sequence(reference, event, flank):
    """Build the junction in the primary alignment's reference orientation."""
    clip_side = getattr(event, 'primary_clip_side', None)
    if clip_side not in ('left', 'right'):
        raise ValueError("Missing primary clipping side for breakend realignment.")

    primary_boundary = int(event.primary_boundary)
    same_strand = event.strands[0] == event.strands[1]
    partner_boundary = int(float(event.pos2))
    if same_strand or clip_side == 'left':
        # pos2 is a one-based SA start, or one past the inclusive SA end.
        partner_boundary -= 1
    # An opposite-strand right clip reports the inclusive SA end, which
    # already has the same numeric value as the exclusive zero-based boundary.
    if clip_side == 'right':
        primary = reference.fetch(event.chrom, max(0, primary_boundary - flank), primary_boundary)
    else:
        primary = reference.fetch(event.chrom, primary_boundary, primary_boundary + flank)

    if (clip_side == 'right') == same_strand:
        partner = reference.fetch(event.chrom2, partner_boundary, partner_boundary + flank)
    else:
        partner = reference.fetch(event.chrom2, max(0, partner_boundary - flank), partner_boundary)
    if not primary or not partner:
        raise ValueError("Breakend realignment needs sequence on both sides of the junction.")
    if not same_strand:
        partner = revcomp(partner)
    return primary + partner if clip_side == 'right' else partner + primary


# Function to count the number of reads that support an indel or BND event
def add_normal_counts(df, control_bam_file, fasta, chrom, start, end, window,
                      bnd_threshold, verbose, control_batch_size=2000,
                      bnd_partner_slop=50, handicap=5, flank=150):
    """Add unique control support using bounded fetch/candidate/alignment batches.

    ``window`` is the shared process-breaks value used for guide merging and
    both sample/control fetches.  The control interval is
    ``[Start-window, End+window)``.
    """
    df = df.copy()
    control_batch_size = max(1, int(control_batch_size))
    window = max(0, int(window))
    interval_start = max(0, int(start) - window)
    interval_end = max(interval_start, int(end) + window)
    control_metrics = _empty_control_metrics(
        interval_start, interval_end, window,
    )

    ref_df = df[df['type'] == 'REF'].copy()
    df = df[df['type'] != 'REF'].copy()

    alignment_df = pd.DataFrame()
    invalid_control_variants = 0
    if len(df) > 0:
        alignment_columns = [
            column for column in
            ('type', 'chrom', 'pos', 'ref', 'alt', 'chrom2', 'pos2', 'strands',
             'primary_clip_side', 'primary_boundary')
            if column in df.columns
        ]
        alignment_keys = df[alignment_columns].astype('string').fillna('<NA>').apply(tuple, axis=1)
        df['_alignment_group'] = pd.factorize(alignment_keys, sort=False)[0]
        alignment_df = df.drop_duplicates('_alignment_group').reset_index(drop=True)

        valid_alignment_rows = []
        for row in alignment_df.itertuples():
            if row.type == 'BND':
                try:
                    int(float(row.pos2))
                except (TypeError, ValueError):
                    valid_alignment_rows.append(False)
                    invalid_control_variants += 1
                    continue
            valid_alignment_rows.append(True)
        alignment_df = alignment_df.loc[valid_alignment_rows].reset_index(drop=True)

    log.logit(
        f"Getting INDEL/BND control counts from {chrom}:{interval_start}-{interval_end} "
        f"(window={window})"
    )
    control_mode = 'rc' if str(control_bam_file).lower().endswith('.cram') else 'rb'
    with pysam.AlignmentFile(control_bam_file, control_mode, reference_filename=fasta) as control:
        if len(alignment_df) > 0:
            valid_indices, refseqs, altseqs = [], [], []
            with pysam.FastaFile(fasta) as ref_fasta:
                for row in alignment_df.itertuples():
                    try:
                        row_pos = int(row.pos)
                        chrom_length = ref_fasta.get_reference_length(row.chrom)
                        ref_start = max(0, row_pos - 1 - flank)
                        ref_end = min(chrom_length, row_pos + len(row.ref) + flank)
                        refseq = ref_fasta.fetch(row.chrom, ref_start, ref_end)
                        if row.type == 'INDEL':
                            altseq = (
                                ref_fasta.fetch(row.chrom, ref_start, row_pos - 1)
                                + row.alt
                                + ref_fasta.fetch(
                                    row.chrom, row_pos + len(row.ref) - 1,
                                    ref_end,
                                )
                            )
                        elif row.type == 'BND':
                            altseq = _bnd_alternate_sequence(ref_fasta, row, flank)
                        else:
                            continue
                    except (KeyError, TypeError, ValueError):
                        invalid_control_variants += 1
                        continue
                    valid_indices.append(row.Index)
                    refseqs.append(refseq)
                    altseqs.append(altseq)
            alignment_df = alignment_df.loc[valid_indices].copy().reset_index(drop=True)
            alignment_df['refseq'] = refseqs
            alignment_df['altseq'] = altseqs

        candidate_index = _VariantCandidateIndex(alignment_df) if len(alignment_df) > 0 else None
        diagnostics = {
            'fetched_reads': 0,
            'primary_reads': 0,
            'usable_reads': 0,
            'deletion_reads': 0,
            'insertion_reads': 0,
            'bnd_reads': 0,
            'deletion_variants': int(sum(
                (alignment_df['type'] == 'INDEL') &
                (alignment_df['ref'].str.len() > alignment_df['alt'].str.len())
            )) if len(alignment_df) > 0 else 0,
            'insertion_variants': int(sum(
                (alignment_df['type'] == 'INDEL') &
                (alignment_df['alt'].str.len() > alignment_df['ref'].str.len())
            )) if len(alignment_df) > 0 else 0,
            'bnd_variants': int(sum(alignment_df['type'] == 'BND')) if len(alignment_df) > 0 else 0,
            'candidate_pairs': 0,
            'max_alignment_batch': 0,
            'invalid_control_variants': invalid_control_variants,
        }
        primary_names, usable_names = set(), set()
        seen_support, supporting_names, alignment_support = set(), set(), {}
        pair_buffer = []
        alignment_matrix = align.SubstitutionMatrix.std_nucleotide_matrix()

        def consume_pair_buffer():
            if not pair_buffer:
                return
            diagnostics['max_alignment_batch'] = max(
                diagnostics['max_alignment_batch'], len(pair_buffer),
            )
            results = batch_align_reads(
                alignment_df, pair_buffer, alignment_matrix, (-10, -1),
                diagnostics, bnd_partner_slop=bnd_partner_slop,
                bnd_threshold=bnd_threshold,
            )
            for variant_idx, read, ref_align, alt_align in results:
                if alt_align.score <= 0 or alt_align.score - handicap <= ref_align.score:
                    continue
                variant = alignment_df.loc[variant_idx]
                if variant.type == 'BND':
                    supports_event = True
                else:
                    ref_align_cigar_sum = cigar_summary(
                        align.write_alignment_to_cigar(ref_align),
                    )
                    expected_del = len(variant.ref) - len(variant.alt)
                    expected_ins = len(variant.alt) - len(variant.ref)
                    supports_event = (
                        (expected_del > 0 and ref_align_cigar_sum['D'] == expected_del) or
                        (expected_ins > 0 and ref_align_cigar_sum['I'] == expected_ins)
                    )
                if supports_event:
                    alignment_group = variant['_alignment_group']
                    support_key = (alignment_group, read.query_name)
                    if support_key not in seen_support:
                        seen_support.add(support_key)
                        supporting_names.add(read.query_name)
                        alignment_support[alignment_group] = (
                            alignment_support.get(alignment_group, 0) + 1
                        )
            pair_buffer.clear()

        for read in control.fetch(contig=chrom, start=interval_start, end=interval_end):
            diagnostics['fetched_reads'] += 1
            if not _is_primary_read(read):
                continue
            diagnostics['primary_reads'] += 1
            primary_names.add(read.query_name)
            diagnostics['usable_reads'] += 1
            usable_names.add(read.query_name)

            if read.cigartuples:
                if any(operation == 2 for operation, _ in read.cigartuples):
                    diagnostics['deletion_reads'] += 1
                if any(operation == 1 for operation, _ in read.cigartuples):
                    diagnostics['insertion_reads'] += 1
            if read.has_tag('SA'):
                diagnostics['bnd_reads'] += 1

            if candidate_index is None:
                continue
            for pair in candidate_index.pairs_for_read(
                read, bnd_threshold=bnd_threshold,
                bnd_partner_slop=bnd_partner_slop, diagnostics=diagnostics,
            ):
                pair_buffer.append(pair)
                diagnostics['candidate_pairs'] += 1
                if len(pair_buffer) >= control_batch_size:
                    consume_pair_buffer()
        consume_pair_buffer()

    control_metrics.update({
        'control_total_counts': len(usable_names),
        'control_alt_molecule_count': len(supporting_names),
        'control_window_read_records': diagnostics['fetched_reads'],
        'control_primary_read_records': diagnostics['primary_reads'],
        'control_primary_molecules': len(primary_names),
        'control_usable_read_records': diagnostics['usable_reads'],
        'control_usable_molecules': len(usable_names),
    })
    diagnostics['unique_alt_supports'] = len(seen_support)
    diagnostics['unique_alt_molecules'] = len(supporting_names)
    diagnostics['primary_molecules'] = len(primary_names)
    diagnostics['usable_molecules'] = len(usable_names)
    log.logit(
        'Control diagnostics: ' +
        ', '.join(f'{key}={value}' for key, value in diagnostics.items())
    )

    if len(df) > 0:
        df['control_alt_counts'] = df['_alignment_group'].map(alignment_support).fillna(0).astype(int)
        df.drop(columns=['_alignment_group'], inplace=True)
    result = _restore_control_rows(df, ref_df, control_metrics)
    result.attrs['control_metrics'] = control_metrics
    return result

def summarise_repaired_reads(breaks, summary_outfile, input, region_metrics=None):
    log.logit(f"Summarising INDELs/BNDs from {input['guide_name']} to {summary_outfile}")
    total_reads, repaired_reads, control_total_reads, control_repaired_reads = 0, 0, 0, 0
    repaired_fraction, control_repaired_fraction = 0, 0
    indel_keys, bnd_keys = '.', '.'

    indel_count, bnd_count = 0, 0
    num_ins_nhej, num_ins_tins, num_ins_nmh_ej, num_ins_other = 0, 0, 0, 0
    num_del_nhej, num_del_tmej, num_del_nmh_ej, num_del_other = 0, 0, 0, 0
    num_indel_nhej, num_indel_tmej, num_indel_nmh_ej, num_indel_complex, num_indel_other = 0, 0, 0, 0, 0
    num_bnd_tmej, num_bnd_nmh_ej, num_bnd_other = 0, 0, 0

    indel_nhej_fraction, indel_tmej_fraction, indel_nmh_ej_fraction, indel_complex_fraction, indel_other_fraction = 0, 0, 0, 0, 0
    indel_ins_nhej_fraction, indel_ins_tins_fraction, indel_ins_nmh_ej_fraction, indel_ins_other_fraction = 0, 0, 0, 0
    indel_del_nhej_fraction, indel_del_tmej_fraction, indel_del_nmh_ej_fraction, indel_del_other_fraction = 0, 0, 0, 0
    bnd_tmej_fraction, bnd_nmh_ej_fraction, bnd_other_fraction = 0, 0, 0

    refs = breaks[breaks['type']=='REF'].copy()
    indels = breaks[breaks['type']=='INDEL'].copy()
    bnds = breaks[breaks['type']=='BND'].copy()
    all = pd.concat([refs, indels, bnds], ignore_index=True)
    region_metrics = {} if region_metrics is None else region_metrics

    def region_metric(column, default=0):
        if column in all.columns:
            values = all[column].dropna()
            if len(values) > 0:
                return values.iloc[0]
        return region_metrics.get(column, default)

    total_reads = sum(all['counts'])
    repaired_reads = sum(indels['counts']) + sum(bnds['counts'])
    control_repaired_reads = int(region_metric('control_alt_molecule_count'))
    control_total_reads = int(region_metric(
        'control_usable_molecules', region_metric('control_total_counts'),
    ))

    # If we don't have any INDELs, we can skip this
    if len(indels) > 0:
        # indel_count is the sum of counts for all INDELs not REF and HR
        #indel_count = len(indels[~indels['type']!='REF'])
        indel_count = len(indels)

        # DNA damage results
        num_indel_nhej = sum(indels['classification'] == 'NHEJ')
        num_indel_tmej = sum(indels['classification'] == 'TMEJ')
        num_indel_nmh_ej = sum(indels['classification'] == 'Non-MH EJ')
        num_indel_complex = sum(indels['classification'] == 'Complex')
        num_indel_other = sum(indels['classification'] == 'Other')

        # Insertions
        num_ins_nhej = sum((indels['indel_type'] == "Ins") & (indels['classification'] == 'NHEJ'))
        num_ins_tins = sum((indels['indel_type'] == "Ins") & (indels['classification'] == 'TINS'))
        num_ins_nmh_ej = sum((indels['indel_type'] == "Ins") & (indels['classification'] == 'Non-MH EJ'))
        num_ins_other = sum((indels['indel_type'] == "Ins") & (indels['classification'] == 'Other'))

        # Deletions
        num_del_nhej = sum((indels['indel_type'] == "Del") & (indels['classification'] == 'NHEJ'))
        num_del_tmej = sum((indels['indel_type'] == "Del") & (indels['classification'] == 'TMEJ'))
        num_del_nmh_ej = sum((indels['indel_type'] == "Del") & (indels['classification'] == 'Non-MH EJ'))
        num_del_other = sum((indels['indel_type'] == "Del") & (indels['classification'] == 'Other'))

        # Percentage Classification
        indel_nhej_fraction = round(num_indel_nhej/total_reads,4) if total_reads > 0 else 0
        indel_tmej_fraction = round(num_indel_tmej/total_reads,4) if total_reads > 0 else 0
        indel_nmh_ej_fraction = round(num_indel_nmh_ej/total_reads,4) if total_reads > 0 else 0
        indel_complex_fraction = round(num_indel_complex/total_reads,4) if total_reads > 0 else 0
        indel_other_fraction = round(num_indel_other/total_reads,4) if total_reads > 0 else 0

        indel_ins_nhej_fraction = round(num_ins_nhej/total_reads,4) if total_reads > 0 else 0
        indel_ins_tins_fraction = round(num_ins_tins/total_reads,4) if total_reads > 0 else 0
        indel_ins_nmh_ej_fraction = round(num_ins_nmh_ej/total_reads,4) if total_reads > 0 else 0
        indel_ins_other_fraction = round(num_ins_other/total_reads,4) if total_reads > 0 else 0

        indel_del_nhej_fraction = round(num_del_nhej/total_reads,4) if total_reads > 0 else 0
        indel_del_tmej_fraction = round(num_del_tmej/total_reads,4) if total_reads > 0 else 0
        indel_del_nmh_ej_fraction = round(num_del_nmh_ej/total_reads,4) if total_reads > 0 else 0
        indel_del_other_fraction = round(num_del_other/total_reads,4) if total_reads > 0 else 0

    if len(bnds) > 0:
        #bnd_count = len(bnds[bnds['type']!='REF'])
        bnd_count = len(bnds)

        # DNA damage results
        num_bnd_tmej = sum(bnds['classification'] == 'TMEJ')
        num_bnd_nmh_ej = sum(bnds['classification'] == 'Non-MH EJ')
        num_bnd_other = sum(bnds['classification'] == 'Other')

        bnd_tmej_fraction = round(num_bnd_tmej/len(bnds),4) if len(bnds) > 0 else 0
        bnd_nmh_ej_fraction = round(num_bnd_nmh_ej/len(bnds),4) if len(bnds) > 0 else 0
        bnd_other_fraction = round(num_bnd_other/len(bnds),4) if len(bnds) > 0 else 0
    
    repaired_fraction = round(repaired_reads/total_reads,4) if total_reads > 0 else 0
    control_repaired_fraction = round(control_repaired_reads/control_total_reads,4) if control_total_reads > 0 else 0
    ontarget = ';'.join(input['ontarget']) if isinstance(input['ontarget'], list) else input['ontarget']
    offtargetsites = ';'.join(input['info']) if isinstance(input['info'], list) else input['info']
    
    indel_keys = ';'.join(indels['key'].tolist()) if len(indels) > 0 else '.'
    bnd_keys = ';'.join(bnds['key'].tolist()) if len(bnds) > 0 else '.'

    retained_ref_molecules = sum(refs['counts']) if len(refs) > 0 else 0
    retained_indel_events = len(indels)
    retained_bnd_events = len(bnds)
    # Create the One Line Summary
    output_fields = [
        # Basic interval information
        input['Chromosome'], input['Start'], input['End'], ';'.join([str(x) for x in input['pam_site']]),
        
        # Overall read counts
        total_reads, repaired_reads, repaired_fraction,
        control_total_reads, control_repaired_reads, control_repaired_fraction,
        
        # Variant summary
        indel_count, indel_keys, bnd_count, bnd_keys, offtargetsites, ontarget,
        
        # Overall INDEL classifications (counts and fractions)
        num_indel_nhej, num_indel_tmej, num_indel_nmh_ej, num_indel_other, num_indel_complex,
        indel_nhej_fraction, indel_tmej_fraction, indel_nmh_ej_fraction, indel_other_fraction, indel_complex_fraction,
        
        # Insertion classifications
        num_ins_nhej, num_ins_tins, num_ins_nmh_ej, num_ins_other,
        indel_ins_nhej_fraction, indel_ins_tins_fraction, indel_ins_nmh_ej_fraction, indel_ins_other_fraction,
        
        # Deletion classifications
        num_del_nhej, num_del_tmej, num_del_nmh_ej, num_del_other,
        indel_del_nhej_fraction, indel_del_tmej_fraction, indel_del_nmh_ej_fraction, indel_del_other_fraction,
        
        # BND classifications
        num_bnd_tmej, num_bnd_nmh_ej, num_bnd_other,
        bnd_tmej_fraction, bnd_nmh_ej_fraction, bnd_other_fraction,

        # Explicit region-level denominators.  Legacy total_reads and
        # control_reads above are retained for backward-compatible columns.
        region_metric('sample_window_read_records'),
        region_metric('sample_primary_read_records'),
        region_metric('sample_primary_molecules'),
        region_metric('sample_usable_read_records'),
        region_metric('sample_usable_molecules'),
        total_reads, retained_ref_molecules, repaired_reads,
        retained_indel_events, retained_bnd_events,
        region_metric('control_window_read_records'),
        region_metric('control_primary_read_records'),
        region_metric('control_primary_molecules'),
        region_metric('control_usable_read_records'),
        control_total_reads, control_repaired_reads,
        region_metric('control_interval_start'),
        region_metric('control_interval_end'),
        region_metric('control_flank'),
    ]

    out_string = '\t'.join(str(field) for field in output_fields)
    with open(summary_outfile, 'a') as summary_handle:
        summary_handle.write(out_string + "\n")

def process_time(total_elapsed):
    """
    Format elapsed time into a human-readable string.
    """ 
    if total_elapsed < 60:
        time_str = f"{total_elapsed:.2f} seconds"
    elif total_elapsed < 3600:
        minutes = int(total_elapsed // 60)
        seconds = total_elapsed % 60
        time_str = f"{minutes}m {seconds:.1f}s"
    else:
        hours = int(total_elapsed // 3600)
        minutes = int((total_elapsed % 3600) // 60)
        seconds = total_elapsed % 60
        time_str = f"{hours}h {minutes}m {seconds:.1f}s"
    return time_str

def annotated_vcf_path(outfile):
    if outfile.endswith('.tsv'):
        return outfile[:-4] + '.annotated.vcf.gz'
    if outfile.endswith('.vcf'):
        return outfile + '.gz'
    return outfile + '.annotated.vcf.gz'


def annotate_vcf_with_scars(vcf_file, df_with_scars, chromosome, outfile):
    """
    Annotate VCF file with scar information from the DataFrame.
    """
    # Create lookup dictionary from scarmapper results
    scar_lookup = {}
    for _, row in df_with_scars.iterrows():
        key = f"{row['chrom']}:{row['pos']}:{row['ref']}:{row['alt']}"
        scar_lookup[key] = {
            'classification': row['classification'],
            'mh': '.' if (row['mh'] == '' or row['mh'] is None) else row['mh'],
            'lft_tmplt': '.' if (row['lft_tmplt'] == '' or row['lft_tmplt'] is None) else row['lft_tmplt'],
            'rt_tmplt': '.' if (row['rt_tmplt'] == '' or row['rt_tmplt'] is None) else row['rt_tmplt']
        }

    input_vcf = pysam.VariantFile(vcf_file, 'r')
    input_vcf.header.info.add("DNARECAP_CLASS", number='A', type='String', description="DNA repair classification (NHEJ, TMEJ, etc.)")
    input_vcf.header.info.add("DNARECAP_MH", number='A', type='String', description="Microhomology sequence")
    input_vcf.header.info.add("DNARECAP_LFT_TMPLT", number='A', type='String', description="Left templated insertion")
    input_vcf.header.info.add("DNARECAP_RT_TMPLT", number='A', type='String', description="Right templated insertion")
    
    output_vcf = annotated_vcf_path(outfile)
    vcf_out = pysam.VariantFile(output_vcf, 'wz', header=input_vcf.header)

    for variant in input_vcf:
        classifications = []
        mh_seqs = []
        lft_tmplts = []
        rt_tmplts = []

        for alt in variant.alts or ():
            key = f"{variant.chrom}:{variant.pos}:{variant.ref}:{alt}"
            if key in scar_lookup:
                classifications.append(scar_lookup[key]['classification'])
                mh_seqs.append(scar_lookup[key]['mh'])
                lft_tmplts.append(scar_lookup[key]['lft_tmplt'])
                rt_tmplts.append(scar_lookup[key]['rt_tmplt'])
            else:
                # No scar data found (likely SNP)
                classifications.append('.')
                mh_seqs.append('.')
                lft_tmplts.append('.')
                rt_tmplts.append('.')
        
        # Add annotations
        if any(c != '.' for c in classifications):
            variant.info['DNARECAP_CLASS'] = classifications
            if "TMEJ" in classifications:
                variant.info['DNARECAP_MH'] = mh_seqs
            if "TINS" in classifications:
                if any(lt != '' for lt in lft_tmplts):
                    variant.info['DNARECAP_LFT_TMPLT'] = lft_tmplts
                if any(rt != '' for rt in rt_tmplts):
                    variant.info['DNARECAP_RT_TMPLT'] = rt_tmplts
        
        vcf_out.write(variant)
    input_vcf.close()
    vcf_out.close()

    log.logit(f"Annotated VCF written to {output_vcf}")

def table_delimiter(path):
    return '\t' if str(path).endswith(('.tsv', '.tsv.gz')) else ','


def read_variant_table(path):
    return pd.read_csv(path, sep=table_delimiter(path), keep_default_na=False)


def annotate_csv_with_scars(csv_file, df_with_scars, chromosome, outfile):
    """
    Annotate CSV file with scar information from the DataFrame.
    """
    df_csv = read_variant_table(csv_file)
    # Initialize new columns with default values
    df_csv['classification'] = ''
    df_csv['mh'] = ''
    df_csv['lft_tmplt'] = ''
    df_csv['rt_tmplt'] = ''

    # Create lookup dictionary from scarmapper results
    scar_lookup = {}
    for _, row in df_with_scars.iterrows():
        key = f"{row['chrom']}:{row['pos']}:{row['ref']}:{row['alt']}"
        scar_lookup[key] = {
            'classification': row['classification'],
            'mh': '' if (row['mh'] == '' or row['mh'] is None) else row['mh'],
            'lft_tmplt': '' if (row['lft_tmplt'] == '' or row['lft_tmplt'] is None) else row['lft_tmplt'],
            'rt_tmplt': '' if (row['rt_tmplt'] == '' or row['rt_tmplt'] is None) else row['rt_tmplt']
        }

    # CHROM, POS, REF, ALT can be upper or lower case, so we standardize to lower case for the key
    column_map = {}
    for col in df_csv.columns:
        column_map[col.lower()] = col
    chrom_col = column_map['chrom']
    pos_col = column_map['pos'] 
    ref_col = column_map['ref']
    alt_col = column_map['alt']    

    for idx, row in df_csv.iterrows():
        key = f"{row[chrom_col]}:{row[pos_col]}:{str(row[ref_col])}:{str(row[alt_col])}"
        if key in scar_lookup:
            df_csv.at[idx, 'classification'] = scar_lookup[key]['classification']
            if "TMEJ" in scar_lookup[key]['classification']:
                df_csv.at[idx, 'mh'] = scar_lookup[key]['mh']
            elif "TINS" in scar_lookup[key]['classification']:
                if scar_lookup[key]['lft_tmplt'] != '':
                    df_csv.at[idx, 'lft_tmplt'] = scar_lookup[key]['lft_tmplt']
                if scar_lookup[key]['rt_tmplt'] != '':
                    df_csv.at[idx, 'rt_tmplt'] = scar_lookup[key]['rt_tmplt']

    df_csv.to_csv(outfile, sep=table_delimiter(outfile), index=False)
    log.logit(f"Annotated CSV written to {outfile}")
