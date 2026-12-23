"""Find a disk with two fold closures and finite whole-body extension from a face list."""
import argparse
from collections import Counter
import json
from pathlib import Path

from fold_patch import discover, edge
from plan_extension import plan


def star_unions(faces, limit):
    """Generate unions of entire vertex stars up to the supplied face budget."""
    stars = {}
    for i, face in enumerate(faces):
        for v in face:
            stars[v] = stars.get(v, 0) | (1 << i)
    unions = {0}
    for star in set(stars.values()):
        unions.update({s | star for s in unions if (s | star).bit_count() <= limit})
    return sorted(unions - {0}, key=lambda s: (s.bit_count(), s))


def balanced_disk(patch):
    """Count and topology select which patches to try. Neither proves rigidity."""
    degrees = Counter(edge(a, b) for f in patch for a, b in zip(f, f[1:] + f[:1]))
    vertices = set().union(*patch)
    constraints = sum(3 * len(f) - 6 for f in patch) - sum(n == 2 for n in degrees.values())
    if 3 * len(vertices) - 6 != constraints or len(vertices) - len(degrees) + len(patch) != 1:
        return False
    incident = {}
    for side, usage in degrees.items():
        if usage == 1:
            a, b = side
            incident.setdefault(a, set()).add(b)
            incident.setdefault(b, set()).add(a)
        elif usage != 2:
            return False
    if not incident or any(len(nb) != 2 for nb in incident.values()):
        return False
    reached = set()
    todo = [next(iter(incident))]
    while todo:
        v = todo.pop()
        if v not in reached:
            reached.add(v)
            todo.extend(incident[v] - reached)
    # In a valid spherical face complex a single simple boundary bounds two disks.
    return reached == incident.keys()


def propose(faces, max_faces):
    for mask in star_unions(faces, max_faces):
        ids = [i for i in range(len(faces)) if mask & (1 << i)]
        patch = [faces[i] for i in ids]
        if not balanced_disk(patch):
            continue
        fold = next(discover(patch), None)
        if fold is None:
            continue
        extension = plan(faces, ids)
        if extension["missing"]:
            continue
        return dict(status="planned", seed_faces=ids, fold=fold, extension=extension,
                    global_search_complete=False)
    return dict(status="no plan within these rules and budget", global_search_complete=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--input", type=Path, help="Cyclic faces of a combinatorial sphere")
    source.add_argument("--case", help="Case label in the project's pass-81 census, e.g. C49")
    parser.add_argument("--max-faces", type=int, default=17)
    args = parser.parse_args()
    if args.case:
        census = Path(__file__).resolve().parents[1] / "srp-census-realizer-v12/inputs/pass81-candidates.jsonl"
        rows = census.read_text().splitlines()
        if not args.case.startswith("C") or not args.case[1:].isdigit() or not 1 <= int(args.case[1:]) <= len(rows):
            parser.error("case label outside the pass-81 census")
        data = json.loads(rows[int(args.case[1:]) - 1])
    else:
        data = json.loads(args.input.read_text())
    faces = data["faces"] if isinstance(data, dict) else data
    print(json.dumps(propose(faces, args.max_faces), indent=2))


if __name__ == "__main__":
    main()
