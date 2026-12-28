#!/usr/bin/env python3

import argparse
import csv
import os
import re
import shutil


def parse_args():
    parser = argparse.ArgumentParser(
        description='Gather high-quality bins from a CheckM2 quality_report.tsv file.'
    )
    parser.add_argument('sample')
    parser.add_argument('quality_report')
    parser.add_argument('bins_dir')
    parser.add_argument('genome_dir')
    parser.add_argument('genome_renamed_dir')
    parser.add_argument('csv_out')
    parser.add_argument('report_out')
    parser.add_argument('min_completeness', type=float)
    parser.add_argument('max_contamination', type=float)
    parser.add_argument('min_quality_score', type=float)
    parser.add_argument('selection_csv', nargs='?', default=None)
    parser.add_argument('--no-add-name', action='store_true')
    parser.add_argument('--gunc-report', default=None,
                        help='Optional GUNC maxCSS_level.tsv report used to exclude chimeric bins.')
    parser.add_argument('--gunc-enable', default='True',
                        help='Whether to apply GUNC filtering (True/False).')
    return parser.parse_args()


def load_gunc_exclusions(path, enable):
    if not enable or not path or not os.path.isfile(path):
        return set()
    excluded = set()
    with open(path, newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        for row in reader:
            if str(row.get('pass.GUNC', '')).strip().lower() == 'false':
                excluded.add(row['genome'])
    return excluded


def selected_from_csv(path, sample, add_name):
    selected = []
    with open(path, newline='') as handle:
        for row in csv.DictReader(handle):
            genome = row['genome']
            prefix = sample + '_' if add_name else ''
            suffix = '.fa'
            if not genome.startswith(prefix) or not genome.endswith(suffix):
                raise ValueError('Unexpected genome ID in selection table: {}'.format(genome))
            selected.append(genome[len(prefix):-len(suffix)])
    return selected


def main():
    args = parse_args()
    add_name = not args.no_add_name
    if not os.path.isdir(args.bins_dir):
        raise SystemExit('Bins directory not found: {}'.format(args.bins_dir))

    with open(args.quality_report, newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fieldnames = reader.fieldnames or []
        required = {
            'Name', 'Completeness', 'Contamination', 'Contig_N50', 'Genome_Size'
        }
        missing = required.difference(fieldnames)
        if missing:
            raise SystemExit('Missing CheckM2 columns: {}'.format(','.join(sorted(missing))))
        rows = {row['Name']: row for row in reader}

    if args.selection_csv:
        selected = selected_from_csv(args.selection_csv, args.sample, add_name)
    else:
        selected = []
        for name, row in rows.items():
            completeness = float(row['Completeness'])
            contamination = float(row['Contamination'])
            score = completeness - 5 * contamination
            if (completeness >= args.min_completeness and
                    contamination <= args.max_contamination and
                    score >= args.min_quality_score):
                selected.append(name)

    gunc_excluded = load_gunc_exclusions(args.gunc_report, str(args.gunc_enable).lower() == 'true')
    if gunc_excluded:
        before = len(selected)
        selected = [name for name in selected if name not in gunc_excluded]
        print('Excluded {} bin(s) marked as chimeric by GUNC'.format(before - len(selected)))

    missing_bins = [name for name in selected if name not in rows]
    if missing_bins:
        raise SystemExit('CheckM2 report is missing selected bins: {}'.format(','.join(missing_bins)))

    print('Found {} bins passed the quality selection'.format(len(selected)))
    os.makedirs(args.genome_dir, exist_ok=True)
    os.makedirs(args.genome_renamed_dir, exist_ok=True)
    os.makedirs(os.path.dirname(args.csv_out), exist_ok=True)
    os.makedirs(os.path.dirname(args.report_out), exist_ok=True)

    prefix = args.sample + '_' if add_name else ''
    for name in selected:
        src = os.path.join(args.bins_dir, name + '.fa')
        if not os.path.isfile(src):
            raise SystemExit('Bin FASTA not found: {}'.format(src))
        shutil.copy2(src, os.path.join(args.genome_dir, prefix + name + '.fa'))
        with open(src) as fin, open(
                os.path.join(args.genome_renamed_dir, prefix + name + '.fna'), 'w') as fout:
            for line in fin:
                if line.startswith('>'):
                    fout.write(re.sub(r'^>', '>' + prefix + name + '---', line, count=1))
                else:
                    fout.write(line)

    with open(args.csv_out, 'w', newline='') as handle:
        writer = csv.writer(handle, lineterminator='\n')
        writer.writerow([
            'genome', 'completeness', 'contamination', 'strain_heterogeneity',
            'length', 'N50', 'QS'
        ])
        for name in selected:
            row = rows[name]
            completeness = float(row['Completeness'])
            contamination = float(row['Contamination'])
            writer.writerow([
                prefix + name + '.fa',
                '{:.2f}'.format(completeness),
                '{:.2f}'.format(contamination),
                '0.00',
                int(float(row['Genome_Size'])),
                int(float(row['Contig_N50'])),
                '{:.2f}'.format(completeness - 5 * contamination),
            ])

    with open(args.report_out, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for name in selected:
            row = dict(rows[name])
            row['Name'] = prefix + name
            writer.writerow(row)

    print('CSV summary written to', args.csv_out)
    print('Renamed CheckM2 report written to', args.report_out)


if __name__ == '__main__':
    main()
