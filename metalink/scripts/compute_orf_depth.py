#!/usr/bin/env python3
"""Compute per-ORF mean depth from a sorted BAM and ORF coordinates.

The script accepts either a Metalink ORF_loci table (ORF_name/start/end/strand)
or a virus Virus_annotation_results.tsv table and writes a three-column table:

    qaccver  ORFLen  Avg_fold

Avg_fold is the sum of per-base depths inside the ORF divided by ORF length.
With zero read thresholds, `samtools bedcov` is used directly. Otherwise,
`coverm filter` is streamed through `samtools view` and depths are accumulated
without an intermediate BAM. A .bai index is created automatically if missing
for the bedcov path.
"""

import argparse
import fcntl
import os
import re
import subprocess
import sys
import tempfile

import numpy as np


CIGAR_RE = re.compile(r'(\d+)([MIDNSHP=X])')
BEDCOV_EXCLUDED_FLAGS = 0x704


def parse_coordinates(start, end):
    try:
        start = int(start)
        end = int(end)
    except (TypeError, ValueError):
        return None
    if start < 1 or end < start:
        return None
    return start, end


def warn_invalid_coordinates(invalid):
    if invalid:
        preview = ', '.join(invalid[:5])
        suffix = ', ...' if len(invalid) > 5 else ''
        print(
            f'Skipped {len(invalid)} ORFs with invalid coordinates: {preview}{suffix}',
            file=sys.stderr
        )


def parse_orf_loci(path):
    """Parse ORF_loci format: ORF_name, start, end, strand (tab-delimited)."""
    records = []
    invalid = []
    with open(path) as fh:
        header = fh.readline()
        if not header.startswith('ORF_name'):
            fh.seek(0)
        for line in fh:
            line = line.rstrip('\n')
            if not line:
                continue
            parts = line.split('\t')
            orf_name = parts[0]
            if len(parts) < 4:
                invalid.append(orf_name)
                continue
            coordinates = parse_coordinates(parts[1], parts[2])
            if coordinates is None:
                invalid.append(orf_name)
                continue
            start, end = coordinates
            strand = parts[3]
            records.append((orf_name, start, end, strand))
    warn_invalid_coordinates(invalid)
    return records


def parse_virus_annotation(path, contig_from_genome=False):
    """Parse ORFs using coordinates local to each final viral scaffold.

    VS2 ORFs are predicted on extracted fragments and are already local.
    geNomad provirus ORFs use parent-contig coordinates and need conversion.
    """
    records = []
    invalid = []
    with open(path) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        idx = {name: i for i, name in enumerate(header)}
        required = ['viral genome', 'protein', 'scaffold', 'ORF start', 'ORF end', 'ORF strand']
        for col in required:
            if col not in idx:
                raise ValueError(f"Virus annotation file missing required column: {col}")
        for line_number, line in enumerate(fh, 2):
            line = line.rstrip('\n')
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) != len(header):
                raise ValueError(
                    f'{path}:{line_number}: expected {len(header)} tab-separated columns, '
                    f'found {len(parts)}'
                )
            genome = parts[idx['viral genome']]
            protein = parts[idx['protein']]
            orf_suffix = protein.split('---', 1)[1] if '---' in protein else protein
            orf_name = f'{genome}---{orf_suffix}'
            scaffold = parts[idx['scaffold']]
            if contig_from_genome:
                scaffold_suffix = scaffold.split('---', 1)[1] if '---' in scaffold else scaffold
                scaffold = f'{genome}---{scaffold_suffix}'
            coordinates = parse_coordinates(parts[idx['ORF start']], parts[idx['ORF end']])
            if coordinates is None:
                invalid.append(orf_name)
                continue
            start, end = coordinates
            provirus = re.search(r'\|provirus_(\d+)_(\d+)$', scaffold)
            if provirus:
                region_start, region_end = map(int, provirus.groups())
                if region_start < 1 or region_end < region_start:
                    raise ValueError(f'Invalid viral region coordinates: {scaffold}')
                offset = region_start - 1
                start, end = start - offset, end - offset
                if start < 1 or end < start:
                    raise ValueError(
                        f'ORF coordinates outside viral region: {orf_name} {start}-{end}'
                    )
            strand = parts[idx['ORF strand']]
            records.append((orf_name, scaffold, start, end, strand))
    warn_invalid_coordinates(invalid)
    return records


def orf_name_to_contig(orf_name):
    """Extract contig name from ORF name by removing the trailing _N suffix."""
    m = re.match(r'^(.+)_\d+$', orf_name)
    return m.group(1) if m else orf_name


def read_stderr(handle):
    handle.seek(0)
    return handle.read().decode(errors='replace').strip()


def stop_process(process):
    if process.poll() is None:
        process.terminate()
    process.wait()


def add_alignment(depth, position, cigar):
    if cigar == '*':
        return
    offset = 0
    max_end = depth.size - 1
    for match in CIGAR_RE.finditer(cigar):
        if match.start() != offset:
            raise ValueError(f'Invalid CIGAR: {cigar}')
        length = int(match.group(1))
        operation = match.group(2)
        offset = match.end()
        if operation in 'MDN=X':
            block_end = min(position + length, max_end)
            if position < block_end:
                depth[position] += 1
                depth[block_end] -= 1
            position += length
    if offset != len(cigar):
        raise ValueError(f'Invalid CIGAR: {cigar}')


def finish_contig(records, depth, depth_sums):
    if not records or depth is None:
        return
    np.cumsum(depth[:-1], out=depth[:-1])
    np.cumsum(depth[:-1], out=depth[:-1])
    for start, end, orf_name in records:
        depth_sum = int(depth[end - 1])
        if start > 1:
            depth_sum -= int(depth[start - 2])
        depth_sums[orf_name] = depth_sum


def accumulate_stream(lines, records):
    grouped = {}
    depth_sums = {record[3]: 0 for record in records}
    for contig, start, end, orf_name, strand in records:
        grouped.setdefault(contig, []).append((start, end, orf_name))

    current_contig = None
    current_records = None
    depth = None
    completed = set()

    for line_number, line in enumerate(lines, 1):
        if not line or line.startswith('@'):
            continue
        fields = line.rstrip('\n').split('\t', 10)
        if len(fields) < 6:
            raise ValueError(f'Invalid SAM record at streamed line {line_number}')
        if int(fields[1]) & BEDCOV_EXCLUDED_FLAGS:
            continue
        contig = fields[2]
        if contig == '*':
            continue
        if contig != current_contig:
            finish_contig(current_records, depth, depth_sums)
            if current_contig is not None:
                completed.add(current_contig)
            if contig in completed:
                raise RuntimeError(f'Filtered BAM records are not grouped by reference: {contig}')
            current_contig = contig
            current_records = grouped.get(contig)
            if current_records:
                max_end = max(record[1] for record in current_records)
                depth = np.zeros(max_end + 1, dtype=np.int64)
            else:
                depth = None
        if depth is not None:
            add_alignment(depth, int(fields[3]) - 1, fields[5])

    finish_contig(current_records, depth, depth_sums)
    return depth_sums


def compute_filtered_depth(args, records):
    filter_command = [
        'coverm', 'filter',
        '--bam-files', args.bam,
        '--output-bam-files', '-',
        '--min-read-percent-identity', str(args.min_read_percent_identity),
        '--min-read-aligned-length', str(args.min_read_aligned_length),
        '--threads', str(args.threads),
    ]
    with tempfile.TemporaryFile() as filter_stderr, tempfile.TemporaryFile() as view_stderr:
        filter_process = subprocess.Popen(
            filter_command, stdout=subprocess.PIPE, stderr=filter_stderr
        )
        try:
            view_process = subprocess.Popen(
                ['samtools', 'view', '-'],
                stdin=filter_process.stdout,
                stdout=subprocess.PIPE,
                stderr=view_stderr,
                text=True,
            )
        except Exception:
            stop_process(filter_process)
            raise
        filter_process.stdout.close()
        try:
            depth_sums = accumulate_stream(view_process.stdout, records)
        except Exception:
            stop_process(view_process)
            stop_process(filter_process)
            raise
        finally:
            view_process.stdout.close()
        view_status = view_process.wait()
        filter_status = filter_process.wait()
        filter_detail = read_stderr(filter_stderr)
        view_detail = read_stderr(view_stderr)

    if filter_status or view_status:
        details = []
        if filter_status:
            details.append(f'coverm filter failed ({filter_status}): {filter_detail}')
        if view_status:
            details.append(f'samtools view failed ({view_status}): {view_detail}')
        raise RuntimeError('\n'.join(details))
    if filter_detail:
        print(filter_detail, file=sys.stderr)
    if view_detail:
        print(view_detail, file=sys.stderr)
    return depth_sums


def compute_bedcov_depth(bam_path, records):
    depth_sums = {}
    with tempfile.NamedTemporaryFile(mode='w', suffix='.bed', delete=False) as bed:
        for contig, start, end, orf_name, strand in records:
            bed.write(f'{contig}\t{start - 1}\t{end}\t{orf_name}\t0\t{strand}\n')
        bed_path = bed.name

    try:
        with open(bam_path, 'rb') as bam_lock:
            fcntl.flock(bam_lock, fcntl.LOCK_EX)
            if not os.path.exists(bam_path + '.bai'):
                subprocess.run(['samtools', 'index', bam_path], check=True)
            fcntl.flock(bam_lock, fcntl.LOCK_UN)

        try:
            result = subprocess.run(
                ['samtools', 'bedcov', bed_path, bam_path],
                capture_output=True, text=True, check=True
            )
        except subprocess.CalledProcessError as exc:
            detail = (exc.stderr or '').strip()
            raise RuntimeError(f'samtools bedcov failed: {detail}') from exc
    finally:
        os.unlink(bed_path)

    for line in result.stdout.strip().split('\n'):
        if not line:
            continue
        parts = line.split('\t')
        if len(parts) < 7:
            continue
        depth_sums[parts[3]] = int(parts[6])
    return depth_sums


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--bam', required=True, help='Sorted BAM file')
    ap.add_argument('--orf-loci', required=True,
                    help='ORF_loci file or Virus_annotation_results.tsv')
    ap.add_argument('--out', required=True, help='Output TSV: qaccver, ORFLen, Avg_fold')
    ap.add_argument('--input-format', choices=['orf_loci', 'virus_annotation'],
                    default='orf_loci')
    ap.add_argument('--min-read-percent-identity', type=float, default=0,
                    help='Exclude reads below this overall percent identity; 0 disables it')
    ap.add_argument('--min-read-aligned-length', type=int, default=0,
                    help='Exclude reads below this aligned length; 0 disables it')
    ap.add_argument('--threads', type=int, default=1,
                    help='Threads for CoverM output compression in the filtered path')
    ap.add_argument('--contig-prefix', default='',
                    help='Prefix stripped from ORF contig names to match BAM contig names '
                         '(e.g. "SAMPLE---" for host contigs whose BAM lacks the prefix)')
    ap.add_argument('--contig-separator', default='',
                    help='Keep only the text after this separator in ORF contig names '
                         '(e.g. "---" maps genome---contig to the BAM contig name)')
    ap.add_argument('--viral-contig-from-genome', action='store_true',
                    help='Map viral scaffolds to viral_genome---contig for project-level BAMs')
    ap.add_argument('--skip-missing-contigs', action='store_true',
                    help='Skip ORFs on contigs absent from the BAM (for masked project references)')
    args = ap.parse_args()

    if not 0 <= args.min_read_percent_identity <= 100:
        ap.error('--min-read-percent-identity must be between 0 and 100')
    if args.min_read_aligned_length < 0:
        ap.error('--min-read-aligned-length must be non-negative')
    if args.threads < 1:
        ap.error('--threads must be at least 1')

    if args.input_format == 'orf_loci':
        raw = parse_orf_loci(args.orf_loci)
        records = []
        for orf_name, start, end, strand in raw:
            contig = orf_name_to_contig(orf_name)
            records.append((contig, start, end, orf_name, strand))
    else:
        raw = parse_virus_annotation(args.orf_loci, args.viral_contig_from_genome)
        records = [(scaffold, start, end, orf_name, strand)
                   for orf_name, scaffold, start, end, strand in raw]

    if args.contig_prefix:
        prefix = args.contig_prefix
        records = [
            (contig[len(prefix):] if contig.startswith(prefix) else contig,
             start, end, orf_name, strand)
            for contig, start, end, orf_name, strand in records
        ]

    if args.contig_separator:
        separator = args.contig_separator
        records = [
            (contig.rsplit(separator, 1)[-1], start, end, orf_name, strand)
            for contig, start, end, orf_name, strand in records
        ]

    header = subprocess.run(
        ['samtools', 'view', '-H', args.bam],
        capture_output=True, text=True, check=True
    ).stdout
    bam_contigs = {
        line.split('\t')[1][3:]
        for line in header.splitlines()
        if line.startswith('@SQ\t')
    }
    missing_contigs = sorted({record[0] for record in records} - bam_contigs)
    if args.skip_missing_contigs:
        total = len(records)
        records = [record for record in records if record[0] in bam_contigs]
        skipped = total - len(records)
        if skipped:
            print(f'Skipped {skipped} ORFs on contigs absent from the BAM', file=sys.stderr)
    elif missing_contigs:
        preview = ', '.join(missing_contigs[:5])
        suffix = ', ...' if len(missing_contigs) > 5 else ''
        raise ValueError(
            f'ORF contigs absent from the BAM header: {preview}{suffix}. '
            'Use --skip-missing-contigs to omit them explicitly.'
        )

    if not records:
        with open(args.out, 'w') as out:
            out.write('qaccver\tORFLen\tAvg_fold\n')
        return

    if args.min_read_percent_identity == 0 and args.min_read_aligned_length == 0:
        depth_sums = compute_bedcov_depth(args.bam, records)
    else:
        depth_sums = compute_filtered_depth(args, records)

    with open(args.out, 'w') as out:
        out.write('qaccver\tORFLen\tAvg_fold\n')
        for contig, start, end, orf_name, strand in records:
            orf_len = end - start + 1
            avg = depth_sums.get(orf_name, 0) / orf_len if orf_len > 0 else 0.0
            out.write(f'{orf_name}\t{orf_len}\t{avg:.6f}\n')


if __name__ == '__main__':
    main()
