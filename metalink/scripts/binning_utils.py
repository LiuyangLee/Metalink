#!/usr/bin/env python3

import argparse
import csv
import gzip
import re
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

FASTA_EXTENSIONS = {'.fa', '.fasta', '.fna'}


def open_text(path, mode='rt'):
    return gzip.open(path, mode) if str(path).endswith('.gz') else open(path, mode)


def read_depth(path):
    with open(path, newline='') as handle:
        reader = csv.reader(handle, delimiter='\t')
        header = next(reader)
        if len(header) < 5 or header[:3] != ['contigName', 'contigLen', 'totalAvgDepth']:
            raise ValueError('Invalid MetaBAT depth header in {}'.format(path))
        samples = header[3::2]
        rows = list(reader)
    return samples, rows


def selected_depth_columns(samples, requested):
    if requested is None:
        return list(range(len(samples)))
    candidates = (requested, requested + '.bam')
    matches = [i for i, sample in enumerate(samples) if sample in candidates]
    if len(matches) != 1:
        raise ValueError('Sample {!r} is not a unique depth column; available: {}'.format(
            requested, ','.join(samples)))
    return matches


def clean_sample_name(sample):
    return sample[:-4] if sample.endswith('.bam') else sample


def depth_merge(args):
    merged_samples = []
    merged_rows = None
    lengths = None
    per_sample_rows = []
    for depth_path in args.depth:
        samples, rows = read_depth(depth_path)
        if len(samples) != 1:
            raise ValueError('Independent depth file must contain exactly one sample: {}'.format(depth_path))
        current_lengths = [row[1] for row in rows]
        if merged_rows is None:
            merged_rows = [[row[0]] for row in rows]
            lengths = current_lengths
        elif [row[0] for row in rows] != [row[0] for row in merged_rows] or current_lengths != lengths:
            raise ValueError('Contig order/length mismatch while merging {}'.format(depth_path))
        merged_samples.append(samples[0])
        per_sample_rows.append(rows)
    if not merged_rows:
        raise ValueError('At least one independent depth file is required')
    if args.samples:
        prefixes = tuple(sample + '---' for sample in args.samples)
        indices = [i for i, row in enumerate(merged_rows) if row[0].startswith(prefixes)]
        if not indices:
            raise ValueError('No contigs match the requested coassembly samples')
        merged_rows = [merged_rows[i] for i in indices]
        lengths = [lengths[i] for i in indices]
        per_sample_rows = [[rows[i] for i in indices] for rows in per_sample_rows]
    with open(args.output, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['contigName', 'contigLen', 'totalAvgDepth'] +
                        [column for sample in merged_samples for column in (sample, sample + '-var')])
        for i, row in enumerate(merged_rows):
            values = [float(rows[i][3]) for rows in per_sample_rows]
            output = [row[0], lengths[i], '{:.6g}'.format(sum(values))]
            for sample_rows in per_sample_rows:
                output.extend((
                    '{:.6g}'.format(float(sample_rows[i][3])),
                    '{:.6g}'.format(float(sample_rows[i][4]))
                ))
            writer.writerow(output)


def aemb_depth(args):
    depths = {}
    with open(args.aemb) as handle:
        for line in handle:
            if line.strip():
                contig, value = line.split()[:2]
                depths[contig] = float(value)
    rows = []
    name = None
    length = 0

    def write_contig():
        if name is not None and length >= args.min_length:
            value = depths.get(name, 0.0)
            rows.append((name, length, value))

    with open_text(args.fasta) as handle:
        for line in handle:
            if line.startswith('>'):
                write_contig()
                name = line[1:].split()[0]
                length = 0
            else:
                length += len(line.strip())
    write_contig()
    with open(args.output, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['contigName', 'contigLen', 'totalAvgDepth', args.sample, args.sample + '-var'])
        for contig, contig_length, value in rows:
            writer.writerow([contig, contig_length, '{:.6g}'.format(value),
                             '{:.6g}'.format(value), '0'])


def concat_fasta(args):
    if len(args.fasta) != len(args.samples):
        raise ValueError('--fasta and --samples must contain the same number of items')
    with open(args.output, 'w') as target:
        for fasta, sample in zip(args.fasta, args.samples):
            with open_text(fasta) as source:
                for line in source:
                    if line.startswith('>'):
                        target.write('>{}---{}'.format(sample, line[1:]))
                    else:
                        target.write(line)


def depth_format(args):
    samples, rows = read_depth(args.depth)
    selected = selected_depth_columns(samples, args.sample)
    selected_samples = [clean_sample_name(samples[i]) for i in selected]

    if args.format == 'concoct':
        depth = {row[0]: [row[3 + 2 * i] for i in selected] for row in rows}
        with open(args.bed) as bed, open(args.output, 'w', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
            writer.writerow(['contig'] + ['cov_mean_sample_' + sample for sample in selected_samples])
            for line in bed:
                fields = line.rstrip('\n').split('\t')
                writer.writerow([fields[3]] + depth.get(fields[0], ['0'] * len(selected)))
        return

    if args.format == 'maxbin2' and args.output_dir:
        output_dir = Path(args.output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)
        abundance_paths = []
        for column, sample in zip(selected, selected_samples):
            destination = output_dir / (sample + '.tsv')
            with open(destination, 'w', newline='') as handle:
                writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
                for row in rows:
                    writer.writerow([row[0], row[3 + 2 * column]])
            abundance_paths.append(str(destination.resolve()))
        if args.abund_list:
            with open(args.abund_list, 'w') as handle:
                handle.write('\n'.join(abundance_paths) + '\n')
        return

    with open(args.output, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        if args.format == 'vamb':
            writer.writerow(['contigname'] + selected_samples)
        elif args.format == 'metabinner':
            writer.writerow(['contigName', 'totalAvgDepth'] if len(selected) == 1
                            else ['contigName'] + selected_samples)
        for row in rows:
            if args.format == 'metabinner' and float(row[1]) <= args.min_length:
                continue
            writer.writerow([row[0]] + [row[3 + 2 * i] for i in selected])


def is_fasta(path):
    return path.suffix in FASTA_EXTENSIONS or path.name.endswith(('.fa.gz', '.fasta.gz', '.fna.gz'))


def normalized_contig_id(header, strip_prefix=None):
    fields = header.split()
    if not fields:
        raise ValueError('Empty FASTA header')
    contig = fields[0]
    if strip_prefix and contig.startswith(strip_prefix):
        contig = contig[len(strip_prefix):]
    if not contig:
        raise ValueError('Empty contig ID after FASTA header normalization')
    return contig


def write_normalized_fasta(source, destination, strip_prefix=None):
    contigs = []
    seen = set()
    with open_text(source) as handle, open(destination, 'w') as target:
        for line in handle:
            if line.startswith('>'):
                contig = normalized_contig_id(line[1:], strip_prefix)
                if contig in seen:
                    raise ValueError('Duplicate contig ID {!r} after normalization in {}'.format(
                        contig, source))
                seen.add(contig)
                contigs.append(contig)
                line = '>' + contig + '\n'
            target.write(line)
    return contigs


def normalize(args):
    input_dir = Path(args.input_dir)
    files = sorted(
        path for path in input_dir.glob(args.pattern)
        if path.is_file() and is_fasta(path)
        and 'unbinned' not in path.name.lower()
    )
    bins_dir = Path(args.bins_dir)
    if bins_dir.exists():
        shutil.rmtree(bins_dir)
    bins_dir.mkdir(parents=True)
    rows = []
    source_rows = []
    for path in files:
        name = '{}.{}'.format(args.tool, len(source_rows) + 1)
        destination = bins_dir / (name + '.fa')
        contigs = write_normalized_fasta(path, destination, args.strip_prefix)
        if not contigs:
            destination.unlink()
            continue
        rows.extend((contig, name) for contig in contigs)
        source_rows.append((name, str(path), len(contigs), path.stat().st_size))
    with open(args.contig2bin, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerows(rows)
    metadata = bins_dir.parent / 'source_bins.tsv'
    with open(metadata, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['bin', 'source', 'contigs', 'bytes'])
        writer.writerows(source_rows)
    print('Normalized {} {} bins into {}'.format(len(source_rows), args.tool, bins_dir))


def preflight(args):
    counts = {'contigs': 0, 'gt1500': 0, 'ge1500': 0, 'ge2000': 0, 'ge2500': 0,
              'max_length': 0, 'bases_gt1500': 0}
    name = None
    length = 0

    def record_contig():
        if name is None:
            return
        counts['contigs'] += 1
        counts['gt1500'] += length > 1500
        counts['ge1500'] += length >= 1500
        counts['ge2000'] += length >= 2000
        counts['ge2500'] += length >= 2500
        counts['max_length'] = max(counts['max_length'], length)
        counts['bases_gt1500'] += length if length > 1500 else 0

    with open_text(args.fasta) as handle:
        for line in handle:
            if line.startswith('>'):
                record_contig()
                name = line[1:].split()[0]
                length = 0
            elif name is not None:
                length += len(line.strip())
    record_contig()
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=['fasta'] + list(counts),
                                delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerow({'fasta': str(args.fasta), **counts})


def read_preflight(path):
    with open(path, newline='') as handle:
        row = next(csv.DictReader(handle, delimiter='\t'))
    for key in ('contigs', 'gt1500', 'ge1500', 'ge2000', 'ge2500',
                'max_length', 'bases_gt1500'):
        row[key] = int(row[key])
    return row


def write_binner_status(args, status, reason, exit_code, stats):
    fields = ['tool', 'sample', 'group', 'status', 'reason', 'contigs',
              'eligible_contigs', 'exit_code', 'log']
    path = Path(args.status)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerow({
            'tool': args.tool, 'sample': args.sample, 'group': args.group or '',
            'status': status, 'reason': reason,
            'contigs': stats['contigs'], 'eligible_contigs': stats['gt1500'],
            'exit_code': exit_code, 'log': str(args.log),
        })


def log_outcome(args, status, reason):
    message = '[{}] tool={} sample={}{}\n{}\nstatus={}\nlog={}'.format(
        status, args.tool, args.sample,
        ' group={}'.format(args.group) if args.group else '', reason, status, args.log)
    log_path = Path(args.log)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open('a') as handle:
        handle.write(message + '\n')


def empty_binner_outputs(args):
    if not args.bins_dir or not args.contig2bin:
        return
    bins_dir = Path(args.bins_dir)
    if bins_dir.exists():
        shutil.rmtree(bins_dir)
    bins_dir.mkdir(parents=True)
    contig2bin = Path(args.contig2bin)
    contig2bin.parent.mkdir(parents=True, exist_ok=True)
    contig2bin.write_text('')
    with (bins_dir.parent / 'source_bins.tsv').open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['bin', 'source', 'contigs', 'bytes'])


def native_bin_files(args):
    input_dir = Path(args.input_dir)
    return sorted(path for path in input_dir.glob(args.pattern)
                  if path.is_file() and is_fasta(path)
                  and 'unbinned' not in path.name.lower())


def normalize_binner_outputs(args):
    normalize(SimpleNamespace(
        input_dir=args.input_dir, pattern=args.pattern, tool=args.tool,
        bins_dir=args.bins_dir, contig2bin=args.contig2bin,
        strip_prefix=args.strip_prefix))
    with (Path(args.bins_dir).parent / 'source_bins.tsv').open(newline='') as handle:
        return sum(1 for _ in csv.DictReader(handle, delimiter='\t'))


def step_option(steps, names, default):
    pattern = r'(?:^|\s)(?:{})(?:=|\s+)([^\s]+)'.format(
        '|'.join(re.escape(name) for name in names))
    for step in steps:
        match = re.search(pattern, step)
        if match:
            return match.group(1)
    return default


def preflight_failure(args, stats):
    if stats['gt1500'] < 4:
        return ('skipped_insufficient_contigs',
                'Only {} contigs are longer than 1500 bp; at least 4 are required for binning.'.format(
                    stats['gt1500']))
    tool = args.tool.split('-', 1)[-1]
    if tool == 'semibin2':
        must_link = int(step_option(args.step, ('--ml-threshold',), 4000))
        if stats['ge1500'] < 4:
            return ('skipped_insufficient_contigs',
                    'Only {} contigs meet the SemiBin2 1500-bp threshold; at least 4 are required.'.format(
                        stats['ge1500']))
        if stats['max_length'] < must_link:
            return ('skipped_insufficient_contigs',
                    'Longest contig is {} bp; SemiBin2 requires at least {} bp to generate must-link pairs.'.format(
                        stats['max_length'], must_link))
    if tool == 'metadecoder':
        minimum = int(step_option(args.step, ('--min_sequence_length',), 2000))
        available = stats.get('ge{}'.format(minimum), stats['max_length'] >= minimum)
        if not available:
            return ('skipped_insufficient_contigs',
                    'No contigs meet the MetaDecoder {}-bp threshold.'.format(minimum))
    return None


def known_binner_failure(tool, log_text):
    tool = tool.split('-', 1)[-1]
    patterns = {
        'maxbin2': [
            ('dataset cannot be binned', 'MaxBin2 found insufficient marker genes.'),
            ('did not produce a single bin', 'MaxBin2 did not produce any bins.'),
        ],
        'comebin': [
            ('no usable marker seed set could be generated',
             'COMEBin could not generate a usable marker seed set.'),
        ],
        'metadecoder': [
            ('max() arg is an empty sequence',
             'MetaDecoder could not generate a usable marker seed cluster.'),
        ],
        'metabinner': [
            ('Something went wrong with running split_hhbins.py',
             'MetaBinner did not generate candidate bins from the available marker seeds.'),
        ],
        'semibin2': [
            ('no must-link pairs can be generated',
             'SemiBin2 could not generate must-link pairs from the input contigs.'),
            ('Only one data point', 'SemiBin2 has insufficient training sequences.'),
        ],
    }
    for pattern, reason in patterns.get(tool, []):
        if pattern in log_text:
            return reason
    return None


def read_log_tail(path, limit=1024 * 1024):
    with open(path, 'rb') as handle:
        handle.seek(0, 2)
        size = handle.tell()
        handle.seek(max(0, size - limit))
        return handle.read().decode(errors='replace')


def run_binner(args):
    stats = read_preflight(args.preflight)
    Path(args.log).parent.mkdir(parents=True, exist_ok=True)
    Path(args.log).touch()
    failure = preflight_failure(args, stats)
    if failure:
        status, reason = failure
        empty_binner_outputs(args)
        write_binner_status(args, status, reason, 0, stats)
        log_outcome(args, status, reason)
        return 0

    exit_code = 0
    with open(args.log, 'a') as log_handle:
        for step in args.step:
            log_handle.write('[binner command] {}\n'.format(step))
            log_handle.flush()
            command = (['conda', 'run', '-n', args.tool_env, 'bash', '-c', step]
                       if args.tool_env else step)
            result = subprocess.run(command, shell=not args.tool_env, cwd=args.cwd,
                                    stdout=log_handle, stderr=subprocess.STDOUT)
            if result.returncode:
                exit_code = result.returncode
                break
    if exit_code:
        reason = known_binner_failure(args.tool, read_log_tail(args.log))
        if reason and not native_bin_files(args):
            status = ('skipped_insufficient_contigs'
                      if args.tool.endswith('semibin2') and 'must-link' in reason
                      else 'skipped_insufficient_markers')
            empty_binner_outputs(args)
            write_binner_status(args, status, reason, exit_code, stats)
            log_outcome(args, status, reason)
            return 0
        reason = 'Unrecognized binner failure; inspect the original tool log.'
        write_binner_status(args, 'failed', reason, exit_code, stats)
        log_outcome(args, 'failed', reason)
        return exit_code if exit_code > 0 else 1

    log_text = read_log_tail(args.log)
    if args.tool.endswith('maxbin2') and re.search(r'(?m)^Cannot run ', log_text):
        reason = 'MaxBin2 dependency check failed; inspect the original tool log.'
        write_binner_status(args, 'failed', reason, 1, stats)
        log_outcome(args, 'failed', reason)
        return 1
    count = (len(native_bin_files(args)) if args.no_normalize
             else normalize_binner_outputs(args))
    if count:
        status, reason = 'completed', 'Normalized {} candidate bins.'.format(count)
    else:
        reason = known_binner_failure(args.tool, log_text)
        if reason:
            status = 'skipped_insufficient_markers'
        else:
            status = 'no_bins'
            reason = 'The binner completed without producing usable candidate bins.'
        empty_binner_outputs(args)
    write_binner_status(args, status, reason, 0, stats)
    log_outcome(args, status, reason)
    return 0


def parse_args():
    parser = argparse.ArgumentParser(description='Metalink binning input/output adapters')
    subparsers = parser.add_subparsers(dest='command', required=True)

    depth = subparsers.add_parser('depth-format')
    depth.add_argument('--format', choices=('maxbin2', 'metabinner', 'vamb', 'concoct'), required=True)
    depth.add_argument('--depth', required=True)
    depth.add_argument('--output')
    depth.add_argument('--output-dir')
    depth.add_argument('--abund-list')
    depth.add_argument('--sample')
    depth.add_argument('--bed')
    depth.add_argument('--min-length', type=int, default=1000)
    depth.set_defaults(func=depth_format)

    merge = subparsers.add_parser('depth-merge')
    merge.add_argument('--depth', required=True, nargs='+')
    merge.add_argument('--samples', nargs='+')
    merge.add_argument('--output', required=True)
    merge.set_defaults(func=depth_merge)

    aemb = subparsers.add_parser('aemb-depth')
    aemb.add_argument('--fasta', required=True)
    aemb.add_argument('--aemb', required=True)
    aemb.add_argument('--sample', required=True)
    aemb.add_argument('--output', required=True)
    aemb.add_argument('--min-length', type=int, default=0)
    aemb.set_defaults(func=aemb_depth)

    concat = subparsers.add_parser('concat-fasta')
    concat.add_argument('--fasta', required=True, nargs='+')
    concat.add_argument('--samples', required=True, nargs='+')
    concat.add_argument('--output', required=True)
    concat.set_defaults(func=concat_fasta)

    norm = subparsers.add_parser('normalize')
    norm.add_argument('--input-dir', required=True)
    norm.add_argument('--pattern', default='*')
    norm.add_argument('--tool', required=True)
    norm.add_argument('--bins-dir', required=True)
    norm.add_argument('--contig2bin', required=True)
    norm.add_argument('--strip-prefix')
    norm.set_defaults(func=normalize)

    preflight_parser = subparsers.add_parser('preflight')
    preflight_parser.add_argument('--fasta', required=True)
    preflight_parser.add_argument('--output', required=True)
    preflight_parser.set_defaults(func=preflight)

    run = subparsers.add_parser('run-binner')
    run.add_argument('--tool', required=True)
    run.add_argument('--sample', required=True)
    run.add_argument('--group')
    run.add_argument('--preflight', required=True)
    run.add_argument('--status', required=True)
    run.add_argument('--log', required=True)
    run.add_argument('--input-dir', required=True)
    run.add_argument('--pattern', default='*')
    run.add_argument('--bins-dir')
    run.add_argument('--contig2bin')
    run.add_argument('--strip-prefix')
    run.add_argument('--cwd')
    run.add_argument('--tool-env')
    run.add_argument('--no-normalize', action='store_true')
    run.add_argument('--step', action='append', required=True)
    run.set_defaults(func=run_binner)
    return parser.parse_args()


def main():
    args = parse_args()
    if args.command == 'depth-format':
        if args.format == 'concoct' and not args.bed:
            raise SystemExit('--bed is required for CONCOCT coverage conversion')
        if not args.output and not (args.format == 'maxbin2' and args.output_dir):
            raise SystemExit('--output is required (or use maxbin2 --output-dir)')
        if args.format == 'maxbin2' and args.output_dir and args.sample:
            raise SystemExit('Do not combine maxbin2 --output-dir with --sample')
    return args.func(args)


if __name__ == '__main__':
    sys.exit(main())
