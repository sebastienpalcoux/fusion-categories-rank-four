#!/usr/bin/env python3
"""Replay the quadratic and quartic arithmetic in the sphericality proof.

The two arithmetic programs are self-contained. They import neither the
bounded fusion-ring census nor the pivotal classification certificates.
This runner records their checked outputs without changing either program.
"""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import platform
import runpy
import sys
import time


ROOT = Path(__file__).resolve().parent


def require(test, message):
    if not test:
        raise RuntimeError(message)


def write(path, report):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(report, indent=2) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=ROOT / 'results.json')
    args = parser.parse_args()
    started = time.monotonic()
    report = {
        'all_checks_passed': False,
        'status': 'running',
        'python': platform.python_version(),
        'optimized': bool(sys.flags.optimize),
        'scope': 'Exact finite arithmetic in the sphericality proof; '
                 'categorical reductions are proved in the manuscript.',
    }
    write(args.output, report)
    try:
        require(sys.version_info >= (3, 10), 'Python 3.10 or later is required')
        report['source_sha256'] = {
            name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
            for name in ('quadratic_descent.py', 'quartic_descent.py')
        }

        print('Quadratic sphericality arithmetic', flush=True)
        quadratic = runpy.run_path(str(ROOT / 'quadratic_descent.py'))
        quadratic['main']()  # Checks the complete expected output explicitly.
        initial, signed, triples = quadratic['search']()
        report['quadratic'] = {
            'signed_dimension_candidates': len(initial),
            'signed_profiles': len(signed),
            'dimension_tuples': len(triples),
            'initial': initial,
            'signed': signed,
            'remaining': triples,
        }
        require((len(initial), len(signed), len(triples)) == (7, 4, 1),
                'Quadratic stage counts differ')
        write(args.output, report)

        print('\nQuartic sphericality arithmetic', flush=True)
        quartic = runpy.run_path(str(ROOT / 'quartic_descent.py'))
        profiles = quartic['count']()
        # count() checks these two intermediate totals internally, before
        # returning the complete list of surviving minimum candidates.
        checked_counts = {'ratio_polynomials': 131, 'norm_and_moment_tuples': 433}
        minimum = min(Fraction(row['trace_q_squared']) for row in profiles)
        require(len(profiles) == 6, 'Quartic profile count differs')
        require(minimum == Fraction(69, 109), 'Quartic trace minimum differs')
        require(minimum > Fraction(5, 8), 'Quartic signed Fourier obstruction failed')
        report['quartic'] = {
            **checked_counts,
            'q_minimum_candidates': len(profiles),
            'positive_square_resultant_required': True,
            'minimum_trace_q_squared': str(minimum),
            'trace_q_squared_upper_bound': str(Fraction(5, 8)),
            'strict_gap': str(minimum - Fraction(5, 8)),
            'profiles': profiles,
        }
        report.update({'all_checks_passed': True, 'status': 'passed'})
    except Exception as exc:
        report.update({'all_checks_passed': False, 'status': 'failed',
                       'error': str(exc)})
        raise
    finally:
        report['seconds'] = round(time.monotonic() - started, 3)
        write(args.output, report)
    print('\nPASS: quadratic 7 -> 4 -> 1; quartic 131 -> 433 -> 6.')
    print('Quartic minimum Tr(q^2)=69/109 exceeds 5/8 by 7/872.')
    print('Report:', args.output)


if __name__ == '__main__':
    main()
