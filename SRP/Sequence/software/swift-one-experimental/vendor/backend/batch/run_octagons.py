"""Give O1 through O472 one turn each in the public SRP enumerator."""
from octagon_catalog import CASES, SOURCE_SHA256, verify
from run_pass81 import ENGINE, main


if __name__ == '__main__':
    raise SystemExit(main(cases=CASES, batch_name='octagons',
                          identity=dict(collection='octagons', source_sha256=SOURCE_SHA256),
                          verify_inputs=verify, description=__doc__, solver=ENGINE/'batch/resolve.py',
                          result_name='listing-result.json'))
