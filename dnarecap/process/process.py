from __future__ import division
from clint.textui import indent
from tqdm import tqdm
import pysam
import sys
import multiprocessing as mp
from itertools import starmap
import pandas as pd

import dnarecap.utils.logger as log
import dnarecap.utils.tools as tools
import dnarecap.process.scarmapper as scarmapper
import dnarecap.process.bnds as bnds
import dnarecap.process.indels as indels

# Create different keys based on variant type
def create_variant_key(row):
    if row['type'] == 'BND':
        return f"{row['chrom']}:{row['pos']}:{row['chrom2']}:{row['pos2']}:{row['strands']}:{row['counts']}:{row['control_alt_counts']}:{row['Distance']}:{row['mh_length']}:{row['classification']}"
    elif row['type'] == 'REF':
        return f"{row['chrom']}:{row['pos']}:REF:{row['counts']}:{row['control_alt_counts']}"
    else:  # INDEL types
        return f"{row['chrom']}:{row['pos']}:{row['ref']}:{row['alt']}:{row['counts']}:{row['control_alt_counts']}:{row['Distance']}:{row['mh_length']}:{row['classification']}"

# Adapted from Dr. Dave Spencer
def process_regions(bam_file, fasta, source, chrom, start, end, pam_site,
                    window, distance, skip_bnd, verbose=False):
    """
    Process a BAM file to identify INDELs/BNDs within a specified genomic interval.
    """
    fetch_start = max(0, start - window)
    fetch_end = end + window
    log.logit(f"Processing interval {chrom}:{fetch_start}-{fetch_end}")
    # Open BAM files
    bam_mode = 'rc' if str(bam_file).lower().endswith('.cram') else 'rb'
    bam = pysam.AlignmentFile(bam_file, bam_mode, reference_filename=fasta)
    # Open fasta file
    ref_fasta = pysam.FastaFile(fasta)

    # Define constants
    svDistanceThreshold = 100_000
    maxNM = 5
    minSecMapQual = 10

    # Accumulate records in Python lists and build DataFrames once at the end.
    indel_records = []
    bnd_records = []

    # Grab reference sequence for region +/- svDistanceThreshold
    regionStart = max(start - svDistanceThreshold, 1)
    regionEnd = min(end + svDistanceThreshold, ref_fasta.get_reference_length(chrom))
    regionSeq = ref_fasta.fetch(chrom,regionStart-1,regionEnd)

    sample_metrics = {
        'sample_window_read_records': 0,
        'sample_primary_read_records': 0,
        'sample_usable_read_records': 0,
    }
    sample_primary_names = set()
    sample_usable_names = set()

    with indent(4, quote=" >"):
        for read in tqdm(bam.fetch(chrom, fetch_start, fetch_end)):
            sample_metrics['sample_window_read_records'] += 1
            if not tools._is_primary_read(read):
                continue
            sample_metrics['sample_primary_read_records'] += 1
            sample_primary_names.add(read.query_name)
            cigar = read.cigartuples

            # Quality filter: Get mismatches from NM tag and subtract deleted/skipped bases from cigar and skip if too many mismatches
            if read.has_tag('NM') and int(read.get_tag('NM')) > maxNM:
                if (int(read.get_tag('NM')) - sum([x[1] for x in cigar if x[0] == 2 or x[0]==3])) > maxNM:
                    continue
            sample_metrics['sample_usable_read_records'] += 1
            sample_usable_names.add(read.query_name)
            
            # Define read defaults
            read_strand = "+" if read.is_reverse is False else "-"
            leftSoftClip = 0
            rightSoftClip = 0
            # This is the start of the current read of interest
            read_reference_start = read.reference_start + 1
            read_reference_end = read.reference_end
            read_query_start = 0
            read_query_end = len(read.query_sequence)
            
            cigar, leftSoftClip, rightSoftClip, read_reference_start, read_reference_end = tools.process_soft_clipping(read, cigar, leftSoftClip, rightSoftClip, read_strand, read_reference_start, read_reference_end, regionStart, regionSeq, window, maxNM, svDistanceThreshold, verbose)

            # Adjusted read has to be within distance of the start/end positions to consider
            if read_reference_start - leftSoftClip >= end + distance or read_reference_end + rightSoftClip <= start - distance:
                continue

            # Remove leading or trailing soft clips
            if cigar[0][0] >= 4:
                read_query_start += cigar[0][1]
                del cigar[0]
            
            if cigar[-1][0] >= 4:
                read_query_end -= cigar[-1][1]
                del cigar[-1]

            # There are multiple cigar operations bookened by matches, then process an indel                
            if len(cigar) > 1:
                cigar, read_reference_start, read_reference_end, read_query_start, read_query_end = indels.trim_cigar_ends(cigar, read_reference_start, read_reference_end, read_query_start, read_query_end)
                # Initialize indelinfo and bndinfo
                indelinfo = indels.read_to_indelinfo(read, cigar, regionSeq, regionStart, read_reference_start, read_query_start, verbose)
                indel_records.append(indelinfo)
            # If the read has a supplementary alignment and soft clipping, process as BND
            elif skip_bnd is False and read.has_tag('SA') is True and (leftSoftClip > 0 or rightSoftClip > 0):
                bndinfo = bnds.read_to_bndinfo(read, read_strand, start, end, read_reference_start, read_reference_end, leftSoftClip, rightSoftClip, ref_fasta, maxNM, svDistanceThreshold, minSecMapQual, verbose)
                if bndinfo is not None:
                    bnd_records.append(bndinfo)
                else:
                    if verbose: 
                        log.logit(f"Read {read.query_name} has SA tag but did not meet criteria for BND, skipping")
            # If no indels but read overlaps region, mark as REF, these are reads without indication of "damage"
            # However, we still need to grab the ref and alt sequence for the read, so we can explore the sequence context of the read and see if there are any microhomology or other features that may be relevant to the read
            elif read_reference_start < end and read_reference_end > start:
                indelinfo = {'source':'',
                    'read': read.query_name,
                    'chrom': chrom,
                    'pos': start,
                    'chrom2': read.next_reference_name if read.next_reference_id != -1 else '',
                    'pos2': read.next_reference_start-1 if read.next_reference_id != -1 else pd.NA,
                    'whichread': 'r1' if read.is_read1 else 'r2',
                    'strands': '',
                    'ref':'.',
                    'alt':'.',
                    'type':'REF',
                    'mh':'',
                    'mh_length': 0,
                    'lft_tmplt':'',
                    'rt_tmplt':'',
                    'classification':''}
                indel_records.append(indelinfo)
            else:
                continue

    indels_df = pd.DataFrame.from_records(indel_records, columns=[
        'read', 'chrom', 'pos', 'strands', 'ref', 'alt', 'type', 'mh',
    ])
    bnds_df = pd.DataFrame(bnd_records)

    log.logit(f"Summarizing INDELs from reads")
    if verbose: log.logit(f"Total reads processed INDELs in region: {len(indels_df)}")
    # Getting unique indels and their counts
    # Sorting and ONLY keeping the first occurrence of each read
    indels_df = indels_df.sort_values(by=['read','chrom','pos','strands','ref','alt','type','mh'],key=lambda col: col != '',ascending=False).groupby('read').first().reset_index()
    # Count how many times each UNIQUE INDEL occurs
    indels_df = indels_df.groupby(['read','chrom','pos','strands','ref','alt','type','mh'],dropna=False).size().reset_index(name='counts')
    # Sorting by chrom, pos for easier viewing
    indels_df = indels_df.sort_values(by=['chrom','pos']).reset_index()

    # Ensure 'pos' is of integer type
    indels_df['pos'] = indels_df['pos'].astype(pd.Int64Dtype())
    # Adding distance from cut site
    indels_df['Positions'] = [pam_site] * len(indels_df)
    indels_df['Distance'] = [
        min(min(abs(pos - anchor), abs(pos + len(ref) - 1 - anchor)) for anchor in pam_site)
        if pd.notna(pos) else pd.NA
        for pos, ref in zip(indels_df['pos'], indels_df['ref'])
    ]
    indels_df['source'] = [source] * len(indels_df)

    # For consistency with BNDs, add chrom2 and pos2 columns with empty values (These are removed in the sorting step, but we need them for the final output)
    indels_df['chrom2'] = ''
    indels_df['pos2'] = pd.NA
    
    if len(bnds_df) > 0:
        log.logit(f"Summarizing BNDs from reads")
        # Getting unique bnds and their counts
        # Sorting and ONLY keeping the first occurrence of each read
        bnds_df = bnds_df.sort_values(by=['read','chrom','pos','chrom2','pos2','strands','type','mh'],key=lambda col: col != '',ascending=False).groupby('read').first().reset_index()
        # Count how many times each UNIQUE INDEL occurs
        bnd_columns = [
            'read', 'chrom', 'pos', 'chrom2', 'pos2', 'strands', 'type', 'mh',
        ]
        bnd_columns.extend(
            column for column in ('primary_clip_side', 'primary_boundary')
            if column in bnds_df.columns
        )
        bnds_df = bnds_df.groupby(bnd_columns, dropna=False).size().reset_index(name='counts')
        # Sorting by chrom, pos for easier viewing
        bnds_df = bnds_df.sort_values(by=['chrom','pos']).reset_index()
    
        # Ensure 'pos' is of integer type
        bnds_df['pos'] = bnds_df['pos'].astype(pd.Int64Dtype())
        bnds_df['pos2'] = bnds_df['pos2'].astype(pd.Int64Dtype())
        # Adding distance from cut site
        bnds_df['Positions'] = [pam_site] * len(bnds_df)
        bnds_df['Distance'] = bnds_df.apply(lambda r: min([abs(r['pos'] - x) for x in r['Positions']] + [abs(r['pos'] - x) for x in r['Positions']] ) if r['pos'] is not pd.NA else pd.NA,axis=1)
        bnds_df['source'] = [source] * len(bnds_df)

        # bndinfo needs to add ref, alt, lft_tmplt, rt_tmplt for consistency
        bnds_df['ref'] = '-'
        bnds_df['alt'] = '-'
        bnds_df['lft_tmplt'] = ''
        bnds_df['rt_tmplt'] = ''
        bnds_df['lft_tmplt_pos'] = ''
        bnds_df['rt_tmplt_pos'] = ''

    # Close BAM and fasta files
    bam.close()
    ref_fasta.close()

    combined = pd.concat([indels_df, bnds_df], ignore_index=True, sort=False)

    sample_metrics['sample_primary_molecules'] = len(sample_primary_names)
    sample_metrics['sample_usable_molecules'] = len(sample_usable_names)
    for metric, value in sample_metrics.items():
        combined[metric] = value

    log.logit(f"Found {len(combined[combined['type'] == 'REF'])} REF calls")
    log.logit(f"Found {len(combined[combined['type'] == 'INDEL'])} INDELs")
    log.logit(f"Found {len(combined[combined['type'] == 'BND'])} BNDs")
    combined.attrs['sample_metrics'] = sample_metrics
    return combined

def process_breaks(bam_file, control_bam_file, merged_df, fasta, window,
                   control_batch_size, bnd_partner_slop,
                   distance,
                   minreads, maxcontrol, skip_control, bnd_threshold,
                   skip_bnd, threads, verbose, outfile):
    regions = list(merged_df.itertuples(index=False))
    sources = [
        ';'.join(row.guide_name) if isinstance(row.guide_name, list) else row.guide_name
        for row in regions
    ]
    sample_args = [
        (bam_file, fasta, source, row.Chromosome, row.Start, row.End, row.pam_site,
         window, distance, skip_bnd, verbose)
        for row, source in zip(regions, sources)
    ]
    if threads == 1:
        results = list(starmap(process_regions, sample_args))
    else:
        with mp.Pool(processes=threads) as pool:
            results = pool.starmap(process_regions, sample_args)

    region_metrics_by_source = {
        source: result.attrs['sample_metrics'].copy()
        for source, result in zip(sources, results)
    }
    if not skip_control and control_bam_file is not None:
        control_args = (
            (calls, control_bam_file, fasta, row.Chromosome, row.Start, row.End,
             window, bnd_threshold, verbose, control_batch_size, bnd_partner_slop)
            for row, calls in zip(regions, results)
        )
        if threads == 1:
            results = list(starmap(tools.add_normal_counts, control_args))
        else:
            with mp.Pool(processes=threads) as pool:
                results = pool.starmap(tools.add_normal_counts, control_args)
        for source, result in zip(sources, results):
            region_metrics_by_source[source].update(result.attrs['control_metrics'])
    else:
        log.logit("Skipping control counts because --skip_control is set or the control file is absent")

    breaks = pd.concat(results, ignore_index=True)
    for column in ('control_alt_counts', *tools.CONTROL_METRIC_COLUMNS):
        if column not in breaks.columns:
            breaks[column] = 0

    log.logit(f"Applying filters: minreads={minreads}, maxcontrol={maxcontrol}, distance={distance}")
    # Apply filters step by step (preserve REF calls with ref=='.')
    breaks = breaks[(breaks['counts'] >= minreads) | (breaks['ref']=='.')]
    if verbose: 
        log.logit(f"After minreads filter: {len(breaks)} variants remain")
        log.logit(f"Breakdown by type: {breaks['type'].value_counts().to_dict()}")
    breaks = breaks[(breaks['control_alt_counts'] <= maxcontrol) | (breaks['ref']=='.')]
    if verbose:
        log.logit(f"After maxcontrol filter: {len(breaks)} variants remain")
        log.logit(f"Breakdown by type: {breaks['type'].value_counts().to_dict()}")
    breaks = breaks[(breaks['Distance'] <= distance) | (breaks['ref']=='.')]
    if verbose:
        log.logit(f"After distance filter: {len(breaks)} variants remain")
        log.logit(f"Breakdown by type: {breaks['type'].value_counts().to_dict()}")
    breaks = breaks[~breaks['alt'].astype('string').str.contains('N', na=False)]

    breaks = scarmapper.run_scarmapper(breaks, fasta)
    
    # Add MH Length
    breaks['mh_length'] = breaks['mh'].apply(lambda x: len(x) if x != '' else 0)
    
    # Create Key
    breaks['key'] = [create_variant_key(row) for _, row in breaks.iterrows()]

    log.logit(f"Found {len(breaks[(breaks['type'] == 'REF')])} REF calls after filtering")
    log.logit(f"Found {len(breaks[(breaks['type'] == 'INDEL')])} INDELs after filtering")
    log.logit(f"Found {len(breaks[(breaks['type'] == 'BND')])} BNDs after filtering")

    for column in (
        'sample_window_read_records', 'sample_primary_read_records',
        'sample_primary_molecules', 'sample_usable_read_records',
        'sample_usable_molecules',
    ):
        if column not in breaks.columns:
            breaks[column] = pd.NA

    breaks_out = breaks[['read','source','chrom','pos','ref','alt','chrom2','pos2','strands','type','indel_type','counts','control_total_counts','control_alt_counts',
                         'sample_window_read_records','sample_primary_read_records','sample_primary_molecules','sample_usable_read_records','sample_usable_molecules',
                         'control_window_read_records','control_primary_read_records','control_primary_molecules','control_usable_read_records','control_usable_molecules','control_alt_molecule_count','control_interval_start','control_interval_end','control_flank',
                         'Distance','classification','mh','mh_length','lft_tmplt','rt_tmplt','lft_tmplt_pos','rt_tmplt_pos','key']]

    log.logit(f"Writing final INDELs/BNDs to {outfile}")
    breaks_out.to_csv(outfile, sep='\t', index=False)

    # The final filters can remove every event in a guide.  Keep its pre-filter
    # region denominators attached for summary reporting even in that case.
    breaks.attrs['region_metrics_by_source'] = region_metrics_by_source
    return breaks

def _allele_counts(variant, sample_index, allele_index):
    if sample_index is None:
        return 0, 0
    depths = variant.samples[sample_index].get('AD') or ()
    total = sum(depth for depth in depths if depth is not None)
    alternate = (depths[allele_index] or 0) if allele_index < len(depths) else 0
    return alternate, total


def process_vcf(vcf_file, sample_name, has_control, control_sample_name, fasta, chromosome, minreads, maxcontrol, ignore_filters, threads, verbose, outfile):
    log.logit(f"Reading VCF file {vcf_file}")
    # Read in VCF file
    input_vcf = pysam.VariantFile(vcf_file)
    if chromosome is not None and chromosome not in input_vcf.header.contigs:
        raise ValueError(f"Chromosome {chromosome} is absent from the VCF header.")
    variants = input_vcf.fetch(chromosome) if chromosome is not None and input_vcf.index is not None else (
        variant for variant in input_vcf if chromosome is None or variant.chrom == chromosome
    )

    num_samples = len(input_vcf.header.samples)

    # There are 3 possibilities:
    # 1. Sample VCF - If it is just sample, we can either filter for PASS (if --ignore_filters is not set) and skip checking if the variant is in the control sample column
    # 2. Normal + Sample VCF - We can filter for PASS (if --ignore_filters is not set) and we WON'T check if the variant is in the control sample column because this is normal, so it is possible for somatic variants to be in the normal sample
    # 3. Control + Sample VCF - We can filter for PASS (if --ignore_filters is not set) and we will check if the variant is in the control sample column, but we will only use the control sample column for control counts if the --has_control flag is set, otherwise we will assume all samples are case samples and there are no control counts

    # There are 2 results, either:
    # 1) The VCF has a control sample column, in which case we need to check that the --has_control flag is set and then we will use the control sample column for control counts
    # 2) The VCF does not have a control sample column, in which case we need to check that the --has_control flag is not set and then we will assume all samples are case samples and there are no control counts
    if has_control and num_samples < 2:
        log.logit(f"ERROR: VCF file {vcf_file} does not have a control sample column, but --has_control flag is set. Please check your VCF file and try again.", color = "red")
        sys.exit(1)

    sample_names = list(input_vcf.header.samples)

    # If --has_control flag is set but --control_sample_name is not provided, we will use the first sample in the VCF file as the control sample
    if has_control and control_sample_name is None:
        log.logit(f"WARNING: --has_control flag is set but --control_sample_name is not provided. We will use the first sample in the VCF file as the control sample.", color = "yellow")
        control_sample_index = 0
    # If --has_control flag is set and --control_sample_name is provided, we need to find the index of the control sample column
    if has_control and control_sample_name is not None:
        if control_sample_name not in input_vcf.header.samples:
            log.logit(f"ERROR: Control sample name {control_sample_name} not found in VCF file {vcf_file}. Please check your VCF file and try again.", color = "red")
            sys.exit(1)
        control_sample_index = sample_names.index(control_sample_name)
    # If --has_control flag is not set, we will assume all samples are case samples and there are no control counts, so we will set control_sample_index to None
    if not has_control:
        control_sample_index = None

    if sample_name is None:
        candidates = [name for i, name in enumerate(sample_names) if i != control_sample_index]
        if len(candidates) == 1:
            sample_name = candidates[0]
        elif candidates:
            raise ValueError(f"Select a sample with -s. Available samples: {', '.join(candidates)}.")
        elif minreads > 0:
            raise ValueError("This VCF has no sample columns. Use -m 0 to annotate without read counts.")
    if sample_name is not None and sample_name not in sample_names:
        raise ValueError(f"Sample {sample_name} is absent from the VCF header.")
    sample_index = sample_names.index(sample_name) if sample_name is not None else None
    if sample_index is not None and sample_index == control_sample_index:
        raise ValueError("Select different sample and control columns.")

    variant_records = []

    log.logit(f"Processing VCF file {vcf_file} for sample {sample_name} with control sample {control_sample_name if has_control else 'N/A'}")
    for variant in variants:
        if not ignore_filters and 'PASS' not in variant.filter.keys():
            continue
        for allele_index, alt in enumerate(variant.alts or (), start=1):
            if not set(variant.ref + alt) <= set('ACGTNacgtn') or (len(variant.ref) == len(alt) == 1):
                continue

            sample_alt_counts, sample_total_counts = _allele_counts(
                variant, sample_index, allele_index
            )
            control_alt_counts, control_total_counts = _allele_counts(
                variant, control_sample_index, allele_index
            )

            if minreads is not None and sample_alt_counts < minreads:
                continue
            if maxcontrol is not None and control_alt_counts > maxcontrol:
                continue

            variant_data = {
                'variant': f"{variant.chrom}:{variant.pos}:{variant.ref}:{alt}",
                'source': 'VCF',
                'chrom': variant.chrom,
                'pos': variant.pos,
                'ref': variant.ref,
                'alt': alt,
                'type': 'INDEL',
                'indel_type': '',
                'sample_alt_counts': sample_alt_counts,
                'sample_total_counts': sample_total_counts,
                'control_alt_counts': control_alt_counts,
                'control_total_counts': control_total_counts,
                'classification': '',
                'mh': '',
                'mh_length': 0,
                'lft_tmplt': '',
                'rt_tmplt': '',
                'lft_tmplt_pos': '',
                'rt_tmplt_pos': ''
            }

            variant_records.append(variant_data)
    input_vcf.close()

    variants_df = pd.DataFrame.from_records(variant_records, columns=[
        'variant', 'source', 'chrom', 'pos', 'ref', 'alt', 'type', 'indel_type',
        'sample_alt_counts', 'sample_total_counts', 'control_alt_counts',
        'control_total_counts', 'classification', 'mh', 'mh_length', 'lft_tmplt',
        'rt_tmplt', 'lft_tmplt_pos', 'rt_tmplt_pos',
    ])
    
    log.logit(f"Annotating variants with microhomology and classification using ScarMapper")
    df_with_scars = scarmapper.run_scarmapper(variants_df, fasta)
    df_with_scars['mh_length'] = df_with_scars['mh'].apply(lambda x: len(x) if x != '' else 0)
    df_with_scars['key'] = df_with_scars['variant'] + ':' + df_with_scars['classification']
    df_with_scars.to_csv(outfile, sep='\t', index=False)
    
    log.logit(f"Annotating original VCF file {vcf_file} with microhomology and classification information from ScarMapper")
    tools.annotate_vcf_with_scars(vcf_file, df_with_scars, chromosome, outfile)

    return df_with_scars

def process_csv(csv_file, fasta, chromosome, threads, verbose, outfile):
    log.logit(f"Reading variant table {csv_file}")
    df = tools.read_variant_table(csv_file)
    # Check if required columns are present
    required_columns = {'chrom', 'pos', 'ref', 'alt'}
    # Normalize column names to lowercase for case-insensitive comparison
    df.columns = df.columns.str.lower()
    available_columns = set(df.columns.str.lower())
    if not required_columns.issubset(available_columns):
        missing_columns = required_columns - available_columns
        log.logit(f"ERROR: CSV file {csv_file} is missing required columns. Missing columns: {missing_columns}. Required columns are: {required_columns}. Please check your CSV file and try again.", color = "red")
        sys.exit(1)

    # Filter by chromosome if specified
    if chromosome is not None:
        df = df[df['chrom'] == chromosome]

    # Identify the type of variant (REF or INDEL) based on the ref and alt columns, if type column is not already present
    if 'type' not in df.columns:
        df['type'] = [tools.classify_variant_type(ref, alt) for ref, alt in zip(df['ref'], df['alt'])]

    log.logit(f"Annotating variants with microhomology and classification using ScarMapper")
    if threads == 1 or df.empty:
        df_with_scars = scarmapper.run_scarmapper(df, fasta)
    else:
        with mp.Pool(processes=threads) as pool:
            results = pool.starmap(scarmapper.run_scarmapper, [
                (group, fasta) for _, group in df.groupby('chrom', sort=False)
            ])
        df_with_scars = pd.concat(results, ignore_index=True)
    df_with_scars['mh_length'] = df_with_scars['mh'].apply(
        lambda value: len(value) if pd.notna(value) else 0
    )

    log.logit(f"Annotating original CSV file {csv_file} with microhomology and classification information from ScarMapper")
    tools.annotate_csv_with_scars(csv_file, df_with_scars, chromosome, outfile)

    return df_with_scars
