#!/usr/bin/env python3
"""Aggregate scored allele-fit evidence; never used by the production caller."""
import argparse
import collections
import hashlib
import json
import statistics
from pathlib import Path


def quantile(values, fraction):
    if not values:
        return None
    ordered = sorted(values)
    return ordered[int((len(ordered) - 1) * fraction)]


def audit(path):
    raw = path.read_bytes()
    report = json.loads(raw)
    groups = collections.defaultdict(list)
    events = nulls = nulls_with_calls = failures = 0
    for result in report['results']:
        status = result['status']
        if status.get('status') != 'evaluated':
            failures += 1
            continue
        if 'event' not in result['case']['kind']:
            nulls += 1
            nulls_with_calls += bool(status.get('extra_calls'))
            continue
        events += 1
        matched = status.get('matched_call')
        extras = set(status.get('extra_calls', []))
        for index, call in enumerate(result['calls']):
            if index == matched:
                label = ('matched_unknown' if 'length' in status.get('match_class', '').lower()
                         else 'matched_resolved')
            elif index in extras:
                label = 'extra'
            else:
                continue
            fit = call.get('alt_fit')
            key = (label, call['kind'], fit['method'] if fit else 'UNTESTED')
            groups[key].append(fit)
    strata = []
    for (outcome, kind, method), values in sorted(groups.items()):
        fits = [value for value in values if value is not None]
        support = [value['fragments'] for value in fits]
        penalties = [value['penalty'] for value in fits]
        strata.append(dict(outcome=outcome, kind=kind, method=method, calls=len(values),
                           support_quartiles=[quantile(support, .25),
                                              statistics.median(support) if support else None,
                                              quantile(support, .75)],
                           penalty_median=statistics.median(penalties) if penalties else None))
    return dict(report_sha256=hashlib.sha256(raw).hexdigest(), events=events, nulls=nulls,
                nulls_with_scored_calls=nulls_with_calls, unevaluated=failures, strata=strata,
                caveat='Penalties are method-specific; support deduplicates fragments and penalties may count read ends. No threshold is calibrated.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('report', type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.report), indent=2))
