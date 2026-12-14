"""Independent generation or quick certificate replay of d=12 with R and Z."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import finish12
import run as growth

DEFAULT = Path(__file__).resolve().parents[4]/"output/z-universal/strict/growth"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Write a fresh independent run to this directory")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        folder = args.output or Path(tmp)
        growth.run(folder, 500000, 0, only=12)
        if args.output:
            finish12.run(folder, False)
        else:
            # The regenerated positive maps have to agree before reading
            # any witnesses. Each is then checked on its own sphere.
            for name in ("positive.jsonl", "types12.jsonl", "verdicts12.jsonl"):
                data = (DEFAULT/name).read_bytes()
                if name == "positive.jsonl":
                    if (folder/name).read_bytes() != data:
                        raise ValueError("candidate list changed")
                else:
                    (folder/name).write_bytes(data)
            finish12.run(folder, True)


if __name__ == "__main__":
    main()
