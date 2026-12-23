"""Scheduling eligibility only; neither a geometric verdict nor a proof check.

The consumer still authenticates input, code, chart and saved coverage after
the supervisor takes its consistent snapshot. Depth 20 is a producer wakeup
throttle, not a restriction on which saved charts the finisher can consume.
"""
import json


MAX_TERMINAL_CELLS = 16
MAX_TERMINAL_LIFTS = 6


def sphere_lifts(plan):
    return sum(step['op'] == 'three_spheres'
               for step in plan['schedule']['witness']['steps'])


def completion_eligible(plan, last, size):
    """Use precisely the existing finisher's structural acceptance conditions."""
    return (0 < last['cells'] <= MAX_TERMINAL_CELLS
            and not last.get('untested_children')
            and len(set(plan['disk_vertices'])) == size
            and not plan['extension']
            and bool(plan['schedule']['complete'])
            and sphere_lifts(plan) <= MAX_TERMINAL_LIFTS)


def eligible_charts(directory, size):
    """Read atomic ledgers for a cheap preflight or the finisher's own check.

    A preflight may race an advancing producer. It authorizes no conclusion;
    the finisher must call this again after the consistent snapshot.
    """
    charts = []
    for ledger in (*directory.glob('focus/chart*/run.json'),
                   *directory.glob('equations/charts/*/run.json')):
        chart = ledger.parent
        run = json.loads(ledger.read_bytes())
        if not run.get('history'):
            continue
        last = run['history'][-1]
        # Avoid reading an irrelevant plan, as the previous implementation did.
        if not 0 < last['cells'] <= MAX_TERMINAL_CELLS or last.get('untested_children'):
            continue
        plan = json.loads((chart/'plan.json').read_bytes())
        if completion_eligible(plan, last, size):
            charts.append((last['cells'], -last['depth'], sphere_lifts(plan), chart))
    return [row[-1] for row in sorted(charts)]
