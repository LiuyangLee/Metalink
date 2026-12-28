#!/usr/bin/env python3

import argparse
import csv
import os
import re
import shutil


def parse_args():
    parser = argparse.ArgumentParser(
        description='Gather high-quality bins from a CheckM Chdb.tsv file.'
    )
    parser.add_argument('sample')
    parser.add_argument('chdb_file')
    parser.add_argument('bins_dir')
    parser.add_argument('genome_dir')
    parser.add_argument('genome_renamed_dir')
    parser.add_argument('csv_out')
    parser.add_argument('min_completeness', type=float)
    parser.add_argument('max_contamination', type=float)
    parser.add_argument('min_quality_score', type=float)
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


def main():
    args = parse_args()
    if not os.path.isdir(args.bins_dir):
        raise SystemExit('Bins directory not found: {}'.format(args.bins_dir))

    with open(args.chdb_file, newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        required = {
            'Bin Id', 'Completeness', 'Contamination', 'Strain heterogeneity',
            'Genome size (bp)', 'N50 (scaffolds)'
        }
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise SystemExit('Missing CheckM columns: {}'.format(','.join(sorted(missing))))
        rows = list(reader)

    selected = []
    for row in rows:
        completeness = float(row['Completeness'])
        contamination = float(row['Contamination'])
        score = completeness - 5 * contamination
        if (completeness >= args.min_completeness and
                contamination <= args.max_contamination and
                score >= args.min_quality_score):
            selected.append(row['Bin Id'])

    gunc_excluded = load_gunc_exclusions(args.gunc_report, str(args.gunc_enable).lower() == 'true')
    if gunc_excluded:
        before = len(selected)
        selected = [name for name in selected if name not in gunc_excluded]
        print('Excluded {} bin(s) marked as chimeric by GUNC'.format(before - len(selected)))

    print('Found {} bins passed Com>={}, Con<={}, QS>={}'.format(
        len(selected), args.min_completeness, args.max_contamination, args.min_quality_score
    ))
    os.makedirs(args.genome_dir, exist_ok=True)
    os.makedirs(args.genome_renamed_dir, exist_ok=True)
    os.makedirs(os.path.dirname(args.csv_out), exist_ok=True)

    prefix = '' if args.no_add_name else args.sample + '_'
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
        for row in rows:
            name = row['Bin Id']
            if name not in selected:
                continue
            completeness = float(row['Completeness'])
            contamination = float(row['Contamination'])
            writer.writerow([
                prefix + name + '.fa',
                '{:.2f}'.format(completeness),
                '{:.2f}'.format(contamination),
                '{:.2f}'.format(float(row['Strain heterogeneity'])),
                int(float(row['Genome size (bp)'])),
                int(float(row['N50 (scaffolds)'])),
                '{:.2f}'.format(completeness - 5 * contamination),
            ])

    print('CSV summary written to', args.csv_out)


if __name__ == '__main__':
    main()
