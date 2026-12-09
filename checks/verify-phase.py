#!/usr/bin/env python3
"""Regenerate the certified phase cover."""

import argparse
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import shlex
import subprocess
import sys

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
MESH = 128
CENTRAL_LINES = {(1, -5, -4), (2, -3, -1)}


def write_grid(out, degree, base):
    scalar = base['scalar']
    centers = base['center_parameters'](degree, 16)
    turns = 2 * arb.pi()
    cells = [scalar(Fraction(2 * i + 1, 2 * MESH)) + arb(0, scalar(Fraction(1, 2 * MESH)))
             for i in range(MESH)]
    print(MESH, degree, base['SCALE'], file=out)
    for i, a in enumerate(cells):
        for j in range(i, MESH):
            records = base['templates'](a, cells[j], centers, turns)
            print(i, j, len(records), file=out)
            for record in records:
                print(*record, file=out)


def refine_lines(lines, degree, refine, probes, depth, report, trim=False):
    open_lines = []
    with report.open('x') as out:
        for line in lines:
            count, open_interval = refine['cover'](line, degree, probes, depth, trim)
            verdict = 'remaining' if open_interval else 'certified'
            coordinates = [] if open_interval is None else [x for point in open_interval for x in point]
            print(verdict, *line, count, *coordinates, file=out, flush=True)
            if open_interval:
                open_lines.append(line)
    print(f'{report.name}: {len(lines)} pairs checked, {len(open_lines)} remain', flush=True)
    return open_lines


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('proof_dir', type=Path, help='directory containing phase-grid and source checks')
    parser.add_argument('output', type=Path, help='new report directory')
    parser.add_argument('--degree', type=int, choices=(8192, 16384, 32768), default=8192)
    parser.add_argument('--cxx', default='c++', help='C++ compiler and optional SDK flags')
    args = parser.parse_args()
    if not __debug__:
        parser.error('run with Python assertions enabled')
    ctx.prec = 128
    phase_grid = args.proof_dir / 'phase-grid'
    base = run_path(str(phase_grid / 'certify-templates.py'))
    refine = run_path(str(phase_grid / 'refine-lines.py'))
    reciprocal = refine['reciprocal']
    args.output.mkdir()
    binary = args.output.resolve() / 'verify-lines'
    subprocess.run(shlex.split(args.cxx) + ['-O3', '-std=c++20', '-Wall', '-Wextra', '-Werror',
                                           str(HERE / 'verify-lines.cpp'), '-o', str(binary)], check=True)
    subprocess.run([sys.executable, '-B', args.proof_dir / 'verify-sharper-short-relations.py'], check=True)
    missing = args.output / 'grid-remaining.txt'
    coarse = args.output / 'grid.log'
    with coarse.open('x') as report, subprocess.Popen([binary, missing], stdin=subprocess.PIPE, stdout=report,
                                                      text=True) as process:
        with process.stdin as target:
            write_grid(target, args.degree, base)
        if process.wait():
            raise RuntimeError('integer grid checker failed')
    print(coarse.read_text(), end='', flush=True)
    lines = {tuple(map(int, row.split()[:3])) for row in missing.read_text().splitlines()}
    lines = sorted({min(line, reciprocal(line)) for line in lines})
    lines = refine_lines(lines, args.degree, refine, 16, 10, args.output / 'refine-16.log')
    lines = refine_lines(lines, args.degree, refine, 128, 12, args.output / 'refine-128.log')
    if not set(lines) <= CENTRAL_LINES:
        raise RuntimeError(f'unexpected remaining relations: {lines}')
    subprocess.run([sys.executable, '-B', HERE / 'verify-central-endpoints.py', '--degree', str(args.degree),
                    '--origin-script', args.proof_dir / 'verify-shifted-origin-lines.py'], check=True)
    lines = refine_lines(lines, args.degree, refine, 128, 12, args.output / 'refine-trimmed.log', trim=True)
    if lines:
        raise RuntimeError(f'uncovered lines after endpoint checks: {lines}')
    print(f'Every primitive tetranomial is excluded for all dyadic d >= {args.degree}.', flush=True)


if __name__ == '__main__':
    main()
