"""Give D1 through D106 one turn each in the public SRP enumerator."""
from decagon_catalog import CASES, SOURCE_SHA256, verify
from run_pass81 import ENGINE, main


if __name__ == '__main__':
    raise SystemExit(main(cases=CASES, batch_name='decagons',
                          identity=dict(collection='decagons', source_sha256=SOURCE_SHA256),
                          verify_inputs=verify, description=__doc__, solver=ENGINE/'batch/resolve.py',
                          result_name='listing-result.json'))
