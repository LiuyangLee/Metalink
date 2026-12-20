#!/usr/bin/env python3
"""Quantify PMR MAG, contig, and ORF mean depths from strobealign AEMB tables."""

import argparse
import csv
import gzip
import math
import os
import re
import sys
from collections import defaultdict

from compute_orf_depth import orf_name_to_contig, parse_virus_annotation


def open_text(path, mode='rt'):
    return gzip.open(path, mode) if str(path).endswith('.gz') else open(path, mode)


def read_orf_loci(path):
    records = []
    with open_text(path) as handle:
        header = handle.readline()
        if not header.startswith('ORF_name'):
            handle.seek(0)
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 4:
                continue
            try:
                start, end = int(fields[1]), int(fields[2])
            except ValueError:
                continue
            if start < 1 or end < start:
                continue
            records.append((fields[0], start, end, fields[3]))
    return records


def fasta_lengths(path):
    records = []
    name = None
    length = 0
    seen = set()
    with open_text(path) as handle:
        for line in handle:
            if line.startswith('>'):
                if name is not None:
                    records.append((name, length))
                name = line[1:].split()[0]
                if name in seen:
                    raise ValueError('Duplicate FASTA identifier: {}'.format(name))
                seen.add(name)
                length = 0
            elif name is not None:
                length += len(line.strip())
    if name is not None:
        records.append((name, length))
    return records


def read_aemb(path):
    values = {}
    with open(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            fields = line.split()
            if len(fields) < 2:
                raise ValueError('Invalid AEMB row at {}:{}'.format(path, line_number))
            if fields[0] in values:
                raise ValueError('Duplicate AEMB identifier: {}'.format(fields[0]))
            value = float(fields[1])
            if not math.isfinite(value) or value < 0:
                raise ValueError('Invalid AEMB abundance at {}:{}'.format(path, line_number))
            values[fields[0]] = value
    return values


def write_depth(args):
    records = fasta_lengths(args.fasta)
    values = read_aemb(args.aemb)
    genomes = defaultdict(lambda: [0.0, 0])
    with open(args.contig_output, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['Contig', args.sample + ' Mean'])
        for contig, length in records:
            value = values.get(contig, 0.0)
            writer.writerow([contig, '{:.6f}'.format(value)])
            if '---' not in contig:
                raise ValueError('Cannot infer MAG from contig identifier: {}'.format(contig))
            genome = contig.rsplit('---', 1)[0]
            genomes[genome][0] += value * length
            genomes[genome][1] += length
    with open(args.mag_output, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['Genome', args.sample + ' Mean'])
        for genome, (bases, length) in genomes.items():
            writer.writerow([genome, '{:.6f}'.format(bases / length if length else 0.0)])


def add_orf_record(grouped, seen, excluded, contig, start, end, orf_name, source):
    if orf_name in excluded:
        return
    if orf_name in seen:
        raise ValueError('Duplicate ORF identifier: {}'.format(orf_name))
    seen.add(orf_name)
    grouped[contig].append((start, end, orf_name, source))


def build_orf_reference(args):
    excluded = set()
    if args.excluded_orfs:
        with open(args.excluded_orfs) as handle:
            excluded = {line.strip() for line in handle if line.strip()}

    grouped = defaultdict(list)
    seen = set()
    for path in args.orf_loci or []:
        for orf_name, start, end, strand in read_orf_loci(path):
            add_orf_record(
                grouped, seen, excluded, orf_name_to_contig(orf_name),
                start, end, orf_name, 'mMAG'
            )
    for path in args.virus_annotation or []:
        for orf_name, scaffold, start, end, strand in parse_virus_annotation(
                path, contig_from_genome=True):
            region = re.search(r'\|(?:provirus|vs2region)_(\d+)_(\d+)$', scaffold)
            if region:
                region_start, region_end = map(int, region.groups())
                if region_start < 1 or region_end < region_start:
                    raise ValueError('Invalid viral region coordinates: {}'.format(scaffold))
                offset = region_start - 1
                start, end = start - offset, end - offset
                if start < 1 or end < start:
                    raise ValueError(
                        'ORF coordinates outside viral region: {} {}-{}'.format(
                            orf_name, start, end
                        )
                    )
            add_orf_record(
                grouped, seen, excluded, scaffold,
                start, end, orf_name, 'vMAG'
            )

    metadata = []
    seen_contigs = set()
    with open_text(args.fasta) as source, open(args.output, 'w') as target:
        name = None
        sequence = []

        def write_orfs():
            if name not in grouped:
                return
            seen_contigs.add(name)
            sequence_text = ''.join(sequence)
            for start, end, orf_name, source_name in grouped[name]:
                if end > len(sequence_text):
                    raise ValueError(
                        'ORF coordinates exceed contig length: {} {}-{} (length {})'.format(
                            name, start, end, len(sequence_text)
                        )
                    )
                orf_sequence = sequence_text[start - 1:end]
                target.write('>{}\n{}\n'.format(orf_name, orf_sequence))
                metadata.append((orf_name, len(orf_sequence), source_name))

        for line in source:
            if line.startswith('>'):
                write_orfs()
                name = line[1:].split()[0]
                sequence = []
            elif name is not None:
                sequence.append(line.strip())
        write_orfs()

    with open(args.metadata, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['qaccver', 'ORFLen', 'Source'])
        writer.writerows(metadata)
    absent_contigs = set(grouped) - seen_contigs
    if absent_contigs:
        print(
            'Reference selection: retained {} ORFs on {} reference contigs.'.format(
                len(metadata), len(seen_contigs)
            ), file=sys.stderr
        )
        for source_name, dereplicator in (('mMAG', 'dRep'), ('vMAG', 'vClust')):
            source_contigs = {
                contig for contig in absent_contigs
                if any(record[3] == source_name for record in grouped[contig])
            }
            if not source_contigs:
                continue
            skipped_orfs = sum(
                record[3] == source_name
                for contig in source_contigs for record in grouped[contig]
            )
            print(
                '{}: skipped {} ORFs on {} contigs absent from the final '
                'quality-filtered/dereplicated reference (quality gate/{}).'.format(
                    source_name, skipped_orfs, len(source_contigs), dereplicator
                ), file=sys.stderr
            )
            for contig in sorted(source_contigs):
                print('Skipped {} contig ID: {}'.format(source_name, contig), file=sys.stderr)
        print(
            'If unexpected, compare the contig IDs embedded in ORF identifiers '
            'with FASTA identifiers and inspect quality-gate outputs under {}.'.format(
                os.path.dirname(args.fasta)
            ), file=sys.stderr
        )


def write_orf_table(path, records, values, selected=None):
    with open(path, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['qaccver', 'ORFLen', 'Avg_fold'])
        for orf_name, length, source in records:
            if selected is not None and source != selected:
                continue
            writer.writerow([orf_name, length, '{:.6f}'.format(values.get(orf_name, 0.0))])


def write_orf_depth(args):
    lengths = fasta_lengths(args.fasta)
    with open(args.metadata, newline='') as handle:
        metadata = {
            row['qaccver']: row
            for row in csv.DictReader(handle, delimiter='\t')
        }
    records = []
    for orf_name, length in lengths:
        if orf_name not in metadata:
            raise ValueError('ORF missing from metadata: {}'.format(orf_name))
        if int(metadata[orf_name]['ORFLen']) != length:
            raise ValueError('ORF length mismatch: {}'.format(orf_name))
        records.append((orf_name, length, metadata[orf_name]['Source']))
    values = read_aemb(args.aemb)
    write_orf_table(args.output, records, values)
    if args.host_output:
        write_orf_table(args.host_output, records, values, 'mMAG')
    if args.virus_output:
        write_orf_table(args.virus_output, records, values, 'vMAG')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest='command', required=True)

    depth = subparsers.add_parser('depth')
    depth.add_argument('--fasta', required=True)
    depth.add_argument('--aemb', required=True)
    depth.add_argument('--sample', required=True)
    depth.add_argument('--contig-output', required=True)
    depth.add_argument('--mag-output', required=True)
    depth.set_defaults(func=write_depth)

    reference = subparsers.add_parser('orf-reference')
    reference.add_argument('--fasta', required=True)
    reference.add_argument('--orf-loci', nargs='*', default=[])
    reference.add_argument('--virus-annotation', nargs='*', default=[])
    reference.add_argument('--excluded-orfs', default='')
    reference.add_argument('--output', required=True)
    reference.add_argument('--metadata', required=True)
    reference.set_defaults(func=build_orf_reference)

    orf_depth = subparsers.add_parser('orf-depth')
    orf_depth.add_argument('--fasta', required=True)
    orf_depth.add_argument('--aemb', required=True)
    orf_depth.add_argument('--metadata', required=True)
    orf_depth.add_argument('--output', required=True)
    orf_depth.add_argument('--host-output', default='')
    orf_depth.add_argument('--virus-output', default='')
    orf_depth.set_defaults(func=write_orf_depth)

    args = parser.parse_args()
    args.func(args)


if __name__ == '__main__':
    main()
