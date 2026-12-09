"""
DNA-RECAP: DNA Repair Event Classification and Analysis Pipeline
A tool for analyzing and classifying DNA repair outcomes from CIBAR-seq data.
Can also be used to add repair event classification to VCF files.
"""

import signal
import time
from pathlib import Path
import click
from clint.textui import puts, colored

from dnarecap.version import __version__

CONTEXT_SETTINGS = dict(help_option_names=['-h', '--help'])

@click.group(context_settings=CONTEXT_SETTINGS)
@click.version_option(version=__version__)
def cli():
    """Classify DNA repair events from sequence variants or CIBAR-seq alignments."""
    # to make this script/module behave nicely with unix pipes
    # http://newbebweb.blogspot.com/2012/02/python-head-ioerror-errno-32-broken.html
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)

@cli.group('process', short_help="Annotate variants and analyze CIBAR-seq breaks")
def process():
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)

@process.command('breaks', short_help="Process INDELs/BNDs from CIBAR-seq data")
@click.option('--bam_file', '-b', type=click.Path(exists=True), required=True, help="Experimental BAM/CRAM file")
@click.option('--control_bam_file', '-cb', type=click.Path(exists=True), required=True, help="Control BAM/CRAM file")
@click.option('--input_file', '-i', type=click.Path(exists=True), required=True, help="Input file with off-target coordinates")
# These are the options for the indels command
@click.option('--fasta', '-f', type=click.Path(exists=True), required=True, help="Reference fasta file")
@click.option('--window', '-w', type=click.IntRange(min=0), default=500, show_default=True, help="Shared slack in bp: merges nearby guide sites and symmetrically fetches both experimental and control reads as [merged Start-window, merged End+window).")
@click.option('--control-batch-size', type=click.IntRange(min=1), default=2000, show_default=True, help="Maximum read-variant pairs retained for one control realignment batch.")
@click.option('--bnd-partner-slop', type=click.IntRange(min=0), default=50, show_default=True, help="Maximum bp difference between a control SA breakpoint and the reported BND partner breakpoint.")
@click.option('--distance', '-d', type=int, default=25, show_default=True, help="Window size around off-target site to identify mutations")
@click.option('--minreads', '-m', type=int, default=1, show_default=True, help="Minimum supporting reads to report an indel/bnd event.")
@click.option('--chromosome', '-c', type=str, default=None, help="Chromosome to process.")
@click.option('--maxcontrol', '-x', type=int, default=0, show_default=True, help="Maximum supporting reads to to report an indel/bnd event.")
@click.option('--skip_control', '-s', is_flag=True, show_default=True, default=False, help="Skip control BAM file processing. If set, will not process the control BAM file and will not report control read counts.")
@click.option('--bnd_threshold', type=int, default=4, show_default=True, help="Minimum evidence score to report a BND event in the control file.")
@click.option('--skip_bnd', is_flag=True, show_default=True, default=False, help="Skip BND processing. If set, will not process BND events and will not report BND counts.")
@click.option('--threads', '-t', type=click.IntRange(min=1), default=1, show_default=True, help="Number of threads/cores to use for multiprocessing.")
@click.option('--verbose', '-v', is_flag=True, show_default=True, default=False, help="Print verbose output")
@click.option('--outfile', '-o', type=click.Path(), required=True, default=None, help="Output file")
def process_indels(bam_file, control_bam_file, input_file, fasta, window,
                   control_batch_size, bnd_partner_slop,
                   distance,
                   minreads, chromosome, maxcontrol, skip_control,
                   bnd_threshold, skip_bnd, threads, verbose, outfile):
    """Process INDELs and BNDs from CIBAR-seq data."""
    from dnarecap.process import process
    import dnarecap.utils.tools as tools
    start_time = time.time()
    puts(colored.green("Processing INDELs/BNDs from CIBAR-seq data..."))
    try:
        merged_df = tools.process_input_file(input_file, window, chromosome, verbose)
    except (KeyError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    break_results = process.process_breaks(
        bam_file, control_bam_file, merged_df, fasta, window,
        control_batch_size, bnd_partner_slop,
        distance, minreads,
        maxcontrol, skip_control, bnd_threshold, skip_bnd, threads,
        verbose, outfile,
    )
    outfile_summary = str(Path(outfile).with_suffix('.summary.tsv'))
    header_columns = [
        'chrom', 'start', 'end', 'pam_positions',
        'total_reads', 'repaired_reads', 'repaired_fraction',
        'control_reads', 'control_repaired_reads', 'control_repaired_fraction',
        'indel_count', 'indel_info', 'bnd_count', 'bnd_info', 'target_info', 'is_target',
        'num_indel_nhej', 'num_indel_tmej', 'num_indel_nmh_ej', 'num_indel_other', 'num_indel_complex',
        'indel_nhej_fraction', 'indel_tmej_fraction', 'indel_nmh_ej_fraction', 'indel_other_fraction', 'indel_complex_fraction',
        'num_ins_nhej', 'num_ins_tins', 'num_ins_nmh_ej', 'num_ins_other',
        'indel_ins_nhej_fraction', 'indel_ins_tins_fraction', 'indel_ins_nmh_ej_fraction', 'indel_ins_other_fraction',
        'num_del_nhej', 'num_del_tmej', 'num_del_nmh_ej', 'num_del_other',
        'indel_del_nhej_fraction', 'indel_del_tmej_fraction', 'indel_del_nmh_ej_fraction', 'indel_del_other_fraction',
        'num_bnd_tmej', 'num_bnd_nmh_ej', 'num_bnd_other',
        'bnd_tmej_fraction', 'bnd_nmh_ej_fraction', 'bnd_other_fraction',
        'sample_window_read_records', 'sample_primary_read_records',
        'sample_primary_molecules', 'sample_usable_read_records',
        'sample_usable_molecules',
        'retained_molecules', 'retained_ref_molecules',
        'retained_repaired_molecules',
        'retained_indel_events', 'retained_bnd_events',
        'control_window_read_records', 'control_primary_read_records',
        'control_primary_molecules',
        'control_usable_read_records',
        'control_usable_molecules', 'control_alt_molecules',
        'control_interval_start', 'control_interval_end', 'control_flank',
    ]
    with open(outfile_summary, 'w') as f:
        f.write('\t'.join(header_columns) + '\n')
    region_metrics_by_source = break_results.attrs.get('region_metrics_by_source', {})
    call_indices_by_source = break_results.groupby('source', sort=False).indices
    for index, row in merged_df.iterrows():
        source = ';'.join(row['guide_name']) if isinstance(row['guide_name'], list) else row['guide_name']
        tools.summarise_repaired_reads(
            break_results.iloc[call_indices_by_source.get(source, [])],
            outfile_summary, row,
            region_metrics=region_metrics_by_source.get(source),
        )
    puts(colored.green("Finished processing INDELs/BNDs."))
    total_elapsed = tools.process_time(time.time() - start_time)
    puts(colored.green(f"Total time elapsed: {total_elapsed}."))

@process.command('vcf', short_help="Adds Repair Event Classification to VCF files")
@click.option('--vcf_file', '-i', type=click.Path(exists=True), required=True, help="Input VCF file")
@click.option('--sample_name', '-s', type=str, required=False, help="Sample name to add to the output VCF file. If not provided, will use the sample name from the input VCF file.")
@click.option('--has_control', '-n', is_flag=True, show_default=True, default=False, help="Whether the VCF file has a control sample. If not provided, will assume the VCF file does not have a control sample.")
@click.option('--control_sample_name', '-cs', type=str, required=False, help="Control sample name to use for control counts if --has_control flag is set. If not provided, but --has_control flag is set, will use the first sample in the VCF file as the control sample.")
@click.option('--fasta', '-f', type=click.Path(exists=True), required=True, help="Reference fasta file")
@click.option('--chromosome', '-c', type=str, default=None, help="Chromosome to process.")
@click.option('--minreads', '-m', type=int, default=1, show_default=True, help="Minimum supporting reads to report an indel/bnd event.")
@click.option('--maxcontrol', '-x', type=int, default=0, show_default=True, help="Maximum supporting reads to to report an indel/bnd event.")
@click.option('--ignore_filters', '-p', type=bool, is_flag=True, show_default=True, default=False, help="By default, only variants that pass all filters (i.e. FILTER column is 'PASS') will be processed. Set this flag to ignore filters and process all variants.")
@click.option('--threads', '-t', type=click.IntRange(min=1), default=1, show_default=True, help="Number of threads/cores to use for multiprocessing.")
@click.option('--verbose', '-v', is_flag=True, show_default=True, default=False, help="Print verbose output")
@click.option('--outfile', '-o', type=click.Path(), required=True, default=None, help="Output TSV path; also creates an annotated VCF.gz")
def process_vcf(vcf_file, sample_name, has_control, control_sample_name, fasta, chromosome, minreads, maxcontrol, ignore_filters, threads, verbose, outfile):
    """
    Process VCF files to add Repair Event Classification
    """
    from dnarecap.process import process
    import dnarecap.utils.tools as tools
    start_time = time.time()
    puts(colored.green("Processing VCF file to add Repair Event Classification..."))
    if Path(outfile).resolve() == Path(vcf_file).resolve():
        raise click.ClickException("Choose an output path different from the input VCF.")
    annotated_vcf = Path(tools.annotated_vcf_path(outfile))
    if annotated_vcf.resolve() == Path(vcf_file).resolve():
        raise click.ClickException("Choose an output prefix different from the input VCF.")
    try:
        process.process_vcf(vcf_file, sample_name, has_control, control_sample_name, fasta, chromosome, minreads, maxcontrol, ignore_filters, threads, verbose, outfile)
    except (KeyError, ValueError) as exc:
        raise click.ClickException(str(exc)) from exc
    
    puts(colored.green("Finished processing VCF file."))
    total_elapsed = tools.process_time(time.time() - start_time)
    puts(colored.green(f"Total time elapsed: {total_elapsed}."))

@process.command('csv', short_help="Adds Repair Event Classification to CSV files that contain variant information (e.g. CHROM, POS, REF, ALT)")
@click.option('--csv_file', '-i', type=click.Path(exists=True), required=True, help="Input CSV/TSV file")
@click.option('--fasta', '-f', type=click.Path(exists=True), required=True, help="Reference fasta file")
@click.option('--chromosome', '-c', type=str, default=None, help="Chromosome to process.")
@click.option('--threads', '-t', type=click.IntRange(min=1), default=1, show_default=True, help="Number of threads/cores to use for multiprocessing.")
@click.option('--verbose', '-v', is_flag=True, show_default=True, default=False, help="Print verbose output")
@click.option('--outfile', '-o', type=click.Path(), required=True, default=None, help="Output CSV or TSV path")
def process_csv(csv_file, fasta, chromosome, threads, verbose, outfile):
    """
    Process CSV files to add Repair Event Classification
    """
    from dnarecap.process import process
    import dnarecap.utils.tools as tools
    start_time = time.time()
    puts(colored.green("Processing CSV file to add Repair Event Classification..."))
    if Path(outfile).resolve() == Path(csv_file).resolve():
        raise click.ClickException("Choose an output path different from the input table.")
    process.process_csv(csv_file, fasta, chromosome, threads, verbose, outfile)
    
    puts(colored.green("Finished processing CSV file."))
    total_elapsed = tools.process_time(time.time() - start_time)
    puts(colored.green(f"Total time elapsed: {total_elapsed}."))
