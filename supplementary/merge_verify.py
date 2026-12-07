#!/usr/bin/env python3
"""Audit the finite-data decisions made when merging the two author revisions.

Run from the package root:
    python3 supplementary/merge_verify.py

The supplied classification filters/certificates are unchanged. This script
checks the duality breakdown, identifies the exceptional non-self-dual central
exclusion S(2), and recomputes the arithmetic stage both with all characters and
with the Frobenius-Perron character alone. It also independently recomputes the
self-dual classification with the published-family filter moved earlier, as
proposed in Arnaud's draft. The output states both orders separately.

This checks finite calculations and their reconciliation, not the theoretical
proof of sphericality, existence of categorifications, or all theorem citations.
"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import sys
import time

STAGES = [
    'rank_two', 'formal_codegree_dnumber', 'spherical_arithmetic',
    'published_rank_four_families', 'central_induction',
]
EXPECTED_REMAINING = [
    (8883, 94), (7207, 94), (709, 51), (122, 43), (68, 7), (9, 6),
]


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def read_json(path):
    return json.loads(path.read_text())


def read_jsonl(path):
    return [json.loads(line) for line in path.read_text().splitlines() if line]


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_report(path, report):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(report, indent=2) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1],
                        help='Package root containing supplementary/.')
    parser.add_argument('--output', type=Path,
                        help='JSON report; default supplementary/validation/merge-verification.json.')
    parser.add_argument('--skip-alternate-order', action='store_true',
                        help='Skip the independent early-family self-dual recomputation.')
    args = parser.parse_args()
    root = args.root.resolve()
    supplementary = root / 'supplementary'
    output = args.output or supplementary / 'validation/merge-verification.json'
    started = time.monotonic()
    report = {'all_checks_passed': False, 'status': 'running',
              'scope': 'Finite-data reconciliation of the two author revisions; not a proof-assistant certification.'}
    write_report(output, report)
    try:
        software = supplementary / 'classification/software'
        sys.path.insert(0, str(software))
        from rings import Characters, canonical, dual, ns_tensor
        from literature import rank_two, small_families, check_small_families
        from spherical import arithmetic_failure, check_sphere
        from induction import pseudo_certificate, check_pseudo
        import rapid

        census_path = supplementary / 'census/data/rings.jsonl'
        ledger_path = supplementary / 'classification/results/certificates.jsonl'
        manifest = read_json(supplementary / 'census/data/manifest.json')
        summary = read_json(supplementary / 'classification/results/summary.json')
        rows = read_jsonl(census_path)
        ledger = read_jsonl(ledger_path)
        census_hash = sha256(census_path)
        require(census_hash == manifest['sha256']['rings.jsonl'],
                'Census hash differs from the supplied manifest.')
        require(len(rows) == len(ledger) == manifest['number_of_rings'] == summary['census_count'] == 8977,
                'Census and ledger coverage differ.')
        require([r['id'] for r in rows] == [r['id'] for r in ledger],
                'Census and ledger identifiers/order differ.')
        require(len({r['id'] for r in rows}) == len(rows), 'Duplicate census identifiers.')
        for row, record in zip(rows, ledger):
            require(all(row[key] == record[key] for key in ('id', 'tag', 'parameters')),
                    'Ledger record does not identify the corresponding census ring.')
            actual_tag = 'S' if dual(row['tensor']) == [0, 1, 2, 3] else 'N'
            require(row['tag'] == actual_tag, 'Duality tag disagrees with fusion data.')
        report['input_sha256'] = {'census': census_hash, 'certificate_ledger': sha256(ledger_path)}
        report['manifest_type_counts'] = manifest['type_counts']
        require(Counter(r['tag'] for r in rows) == Counter(manifest['type_counts']),
                'Manifest duality counts disagree with fusion data.')

        active = {r['id'] for r in rows}
        by_id = {r['id']: r for r in rows}
        breakdown = []
        for step, stage in enumerate(['census'] + STAGES):
            removed = [] if step == 0 else [r for r in ledger if r['stage'] == stage]
            if step:
                require(all(r['id'] in active for r in removed), 'Repeated exclusion across stages.')
                active.difference_update(r['id'] for r in removed)
            counts = Counter(by_id[i]['tag'] for i in active)
            excluded = Counter(r['tag'] for r in removed)
            require((counts['S'], counts['N']) == EXPECTED_REMAINING[step],
                    'Displayed duality breakdown differs at ' + stage)
            breakdown.append({'stage': stage,
                              'excluded': {'S': excluded['S'], 'N': excluded['N'], 'total': len(removed)},
                              'remaining': {'S': counts['S'], 'N': counts['N'], 'total': len(active)}})
            if step:
                item = summary['stages'][step - 1]
                require(item['filter'] == stage and item['excluded'] == len(removed)
                        and item['remaining'] == len(active), 'Summary totals disagree at ' + stage)
        require(active == {r['id'] for r in ledger if r['stage'] == 'model'}, 'Model endpoint differs.')
        report['duality_breakdown'] = breakdown
        # Verify the actual displayed table, not only the expected totals.
        manuscript_path = root / 'manuscript.tex'
        manuscript = manuscript_path.read_text()
        table_label = manuscript.find(r'\label{tab:duality-stages}')
        require(table_label >= 0, 'The merged manuscript has no duality table label.')
        table_start = manuscript.rfind(r'\begin{table}', 0, table_label)
        require(table_start >= 0, 'Cannot locate the displayed duality table.')
        table_source = manuscript[table_start:table_label]
        displayed = re.findall(
            r'^\s*([^\n&]+?)\s*&\s*\$(\d+)\$\s*&\s*\$(\d+)\$\s*&\s*\$(\d+)\$\s*\\\\\s*$',
            table_source, re.MULTILINE)
        require(len(displayed) == len(breakdown), 'Wrong number of displayed duality rows.')
        table_names = ['Complete census', 'Rank-two subrings',
                       'Formal-codegree $d$-numbers', 'Spherical arithmetic',
                       'Published family restrictions', 'Central induction']
        for entry, name, counts in zip(displayed, table_names, breakdown):
            require(entry[0] == name, 'Displayed duality stages are mislabeled or reordered.')
            actual = tuple(map(int, entry[1:]))
            expected = tuple(counts['remaining'][key] for key in ('S', 'N', 'total'))
            require(actual == expected, 'Displayed duality counts differ at ' + name)
        report['displayed_duality_table'] = {
            'checked_against_individual_ledger_records': True,
            'manuscript_sha256': sha256(manuscript_path),
            'rows': [{'stage': entry[0], 'S': int(entry[1]), 'N': int(entry[2]),
                      'total': int(entry[3])} for entry in displayed],
        }
        print('Duality table: 8883+94 -> 7207+94 -> 709+51 -> 122+43 -> 68+7 -> 9+6.', flush=True)

        nonself_central = [r for r in ledger if r['tag'] == 'N' and r['stage'] == 'central_induction']
        require(len(nonself_central) == 1 and nonself_central[0]['id'] == 2,
                'The unique non-self-dual central exclusion is not census ID 2.')
        s2_row = by_id[2]
        require(s2_row['parameters'] == [0, 0, 0, 1, 2, 2]
                and s2_row['tensor'] == ns_tensor((0, 0, 0, 1, 2, 2)), 'ID 2 is not S(2).')
        check_sphere(s2_row['tensor'], nonself_central[0]['certificate'])
        require(breakdown[-1]['excluded'] == {'S': 59, 'N': 1, 'total': 60},
                'Central exclusions do not split as 59 self-dual plus S(2).')
        report['S2'] = {'id': 2, 'parameters': s2_row['parameters'], 'tag': 'N',
                        'certificate_replayed': True, 'unique_nonselfdual_central_exclusion': True}
        print('S(2): exact certificate replayed; central exclusions split as 59 self-dual and 1 non-self-dual.', flush=True)

        early_stages = {'rank_two', 'formal_codegree_dnumber'}
        arithmetic_input = [by_id[r['id']] for r in ledger if r['stage'] not in early_stages]
        require(len(arithmetic_input) == 760, 'Wrong input to spherical-arithmetic comparison.')
        analyses = {}
        fp_survivors, all_survivors = set(), set()
        for row in arithmetic_input:
            a = Characters(row['tensor'])
            analyses[row['id']] = a
            fp = a.fp()[0]
            if arithmetic_failure(a, fp) is None:
                fp_survivors.add(row['id'])
            if any(arithmetic_failure(a, factor) is None for factor, multiplicity in a.components):
                all_survivors.add(row['id'])
        expected_arithmetic = {r['id'] for r in ledger if r['stage'] in
                               ('published_rank_four_families', 'central_induction', 'model')}
        require(fp_survivors == all_survivors == expected_arithmetic,
                'FP-only, all-character, and supplied arithmetic survivors differ.')
        require(len(fp_survivors) == 165, 'Wrong arithmetic endpoint count.')
        report['pseudo_unitary_arithmetic'] = {
            'input_count': len(arithmetic_input),
            'fp_character_survivors': len(fp_survivors),
            'all_character_survivors': len(all_survivors),
            'survivor_sets_equal': True,
            'survivor_ids': sorted(fp_survivors),
        }
        print('Arithmetic: fresh FP-only and all-character checks agree on exactly 165 survivors of 760.', flush=True)

        if not args.skip_alternate_order:
            remaining = [r for r in rows if r['tag'] == 'S']
            alternate = [{'stage': 'census', 'excluded': 0, 'remaining': len(remaining)}]
            for name, function in [('rank_two', rank_two),
                                   ('published_rank_four_families', small_families),
                                   ('formal_codegree_dnumber', rapid.dnumber)]:
                survivors, excluded = [], []
                for row in remaining:
                    certificate = function(row['tensor'])
                    if certificate is None:
                        survivors.append(row)
                    else:
                        excluded.append(row['id'])
                        if name == 'published_rank_four_families':
                            require(certificate['kind'] == 'EIP', 'Self-dual family exclusion is not EIP.')
                            check_small_families(row['tensor'], certificate)
                remaining = survivors
                alternate.append({'stage': name, 'excluded': len(excluded),
                                  'remaining': len(remaining), 'excluded_ids': excluded})
                print('Alternate self-dual order: ' + name + ': excluded ' + str(len(excluded)) +
                      '; remaining ' + str(len(remaining)) + '.', flush=True)
            survivors, excluded = [], []
            for row in remaining:
                a = analyses.get(row['id'])
                if a is None:
                    a = Characters(row['tensor'])
                    analyses[row['id']] = a
                if arithmetic_failure(a, a.fp()[0]) is None:
                    survivors.append(row)
                else:
                    excluded.append(row['id'])
            remaining = survivors
            expected_central = {r['id'] for r in ledger if r['tag'] == 'S'
                                and r['stage'] in ('central_induction', 'model')}
            require({r['id'] for r in remaining} == expected_central,
                    'Early-family order changes the self-dual central input.')
            alternate.append({'stage': 'spherical_arithmetic_FP', 'excluded': len(excluded),
                              'remaining': len(remaining), 'excluded_ids': excluded})
            print('Alternate self-dual order: spherical arithmetic: excluded ' + str(len(excluded)) +
                  '; remaining ' + str(len(remaining)) + '.', flush=True)
            survivors, excluded = [], []
            for row in remaining:
                a = analyses[row['id']]
                certificate = pseudo_certificate(row['tensor'], a)
                if certificate is None:
                    survivors.append(row)
                else:
                    check_pseudo(row['tensor'], certificate, a)
                    excluded.append(row['id'])
            expected_models = {r['id'] for r in ledger if r['tag'] == 'S' and r['stage'] == 'model'}
            require({r['id'] for r in survivors} == expected_models,
                    'Early-family order changes the final nine self-dual rings.')
            require(len(remaining) == 68 and len(excluded) == 59 and len(survivors) == 9,
                    'Self-dual central counts are not 68 -> 9.')
            alternate.append({'stage': 'central_induction', 'excluded': len(excluded),
                              'remaining': len(survivors), 'excluded_ids': excluded})
            report['alternate_selfdual_order'] = {
                'recomputed': True,
                'stages': alternate,
                'central_input_same_as_supplied_order': True,
                'survivor_ids': sorted(expected_models),
                'survivor_sets_equal': True,
            }
            route_start = manuscript.find(r'\label{eq:selfdual-route}')
            require(route_start >= 0, 'The self-dual proof route is absent from the manuscript.')
            route_end = manuscript.find(r'\end{equation}', route_start)
            require(route_end > route_start, 'Cannot locate the end of the self-dual proof route.')
            route_text = manuscript[route_start + len(r'\label{eq:selfdual-route}'):route_end]
            displayed_route = list(map(int, re.findall(r'\d+', route_text)))
            computed_route = [stage['remaining'] for stage in alternate]
            require(displayed_route == computed_route,
                    'The displayed self-dual route does not match its fresh computation.')
            report['alternate_selfdual_order']['displayed_route_checked'] = displayed_route
            print('Alternate self-dual order: central induction: excluded 59; remaining 9; endpoint unchanged.', flush=True)
        else:
            report['alternate_selfdual_order'] = {'recomputed': False, 'reason': 'Explicitly skipped by command-line option.'}
        report.update({'all_checks_passed': True, 'status': 'passed'})
    except Exception as exc:
        report.update({'status': 'failed', 'error': str(exc)})
        raise
    finally:
        report['seconds'] = round(time.monotonic() - started, 6)
        write_report(output, report)
    print('PASS: merge-specific finite-data verification.', flush=True)


if __name__ == '__main__':
    main()
