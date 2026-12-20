#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function

import argparse
import os
import sys


def _fmt_num(x):
    if isinstance(x, float) and x.is_integer():
        return str(int(x))
    return str(x)


def _has_fasta(path):
    return any(
        os.path.isfile(os.path.join(path, name)) and name.lower().endswith(('.fa', '.fasta', '.fna'))
        and 'unbinned' not in name.lower()
        for name in os.listdir(path)
    )


def build_refinement_cmd(bin_dirs, out_path, threads, memory_gb,
                         min_completeness, max_contamination,
                         dir_script_py, quality_method, checkm2_env,
                         checkm2_db, checkm2_threads,
                         extra_args=None, bin_labels=None):
    flag_map = {'metabat2': '-A', 'maxbin2': '-B', 'concoct': '-C'}
    label_flag_map = {'-A': '--bins1-label', '-B': '--bins2-label', '-C': '--bins3-label'}
    bin_labels = bin_labels or {}
    available = []

    for tool, path in bin_dirs.items():
        if path and os.path.isdir(path) and _has_fasta(path):
            available.append((flag_map[tool], path, bin_labels.get(tool) or tool))

    if not available:
        placeholder = os.path.join(out_path, 'this_is_not_the_bin_you_are_looking_for')
        return "mkdir -p '{0}'".format(placeholder)

    cmd_parts = ['bash', os.path.join(dir_script_py, 'bin_refinement.sh')]
    cmd_parts += ['-o', out_path, '-t', threads, '-m', str(memory_gb)]
    for flag, path, label in available:
        cmd_parts += [flag, path, label_flag_map[flag], label]

    cmd_parts += [
        '-c', _fmt_num(min_completeness),
        '-x', _fmt_num(max_contamination),
        '--quality-method', quality_method,
        '--checkm2-env', checkm2_env,
        '--checkm2-db', checkm2_db,
        '--checkm2-threads', str(checkm2_threads),
    ]
    if extra_args:
        cmd_parts += [arg for arg in extra_args.split() if arg]

    return ' '.join("'{0}'".format(p) if ' ' in p else p for p in cmd_parts)


def main():
    parser = argparse.ArgumentParser(
        description='MetaWRAP bin refinement with selectable MAG quality assessment'
    )
    parser.add_argument('metabat2')
    parser.add_argument('maxbin2')
    parser.add_argument('concoct')
    parser.add_argument('out_path')
    parser.add_argument('threads')
    parser.add_argument('dir_script_py')
    parser.add_argument('--memory-gb', type=float, default=64)
    parser.add_argument('--min-completeness', type=float, default=50)
    parser.add_argument('--max-contamination', type=float, default=10)
    parser.add_argument('--quality-method', choices=('checkm2', 'checkm_checkm2'), default='checkm2')
    parser.add_argument('--checkm2-env', required=True)
    parser.add_argument('--checkm2-db', required=True)
    parser.add_argument('--checkm2-threads', type=int, default=8)
    parser.add_argument('--bin-set-labels', nargs=3, default=None,
                        help='Labels for up to three binning configurations')
    parser.add_argument('--extra-args', default='')
    args = parser.parse_args()

    bin_dirs = {
        'metabat2': args.metabat2 if args.metabat2 != 'None' else None,
        'maxbin2': args.maxbin2 if args.maxbin2 != 'None' else None,
        'concoct': args.concoct if args.concoct != 'None' else None,
    }
    cmd = build_refinement_cmd(
        bin_dirs=bin_dirs,
        out_path=args.out_path,
        threads=args.threads,
        memory_gb=args.memory_gb,
        min_completeness=args.min_completeness,
        max_contamination=args.max_contamination,
        dir_script_py=args.dir_script_py,
        quality_method=args.quality_method,
        checkm2_env=args.checkm2_env,
        checkm2_db=args.checkm2_db,
        checkm2_threads=args.checkm2_threads,
        extra_args=args.extra_args,
        bin_labels=dict(zip(('metabat2', 'maxbin2', 'concoct'), args.bin_set_labels or [])),
    )

    print('[CMD] {0}'.format(cmd), file=sys.stderr)
    ret = os.system(cmd)
    if ret != 0:
        print('[ERROR] Command failed with exit code {0}'.format(ret), file=sys.stderr)
        sys.exit(1)
    print('[OK] Command completed successfully', file=sys.stderr)


if __name__ == '__main__':
    main()
