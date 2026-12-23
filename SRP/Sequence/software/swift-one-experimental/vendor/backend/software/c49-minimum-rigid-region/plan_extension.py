"""Plan finite extensions of a placed face patch using only unit edges and regular faces."""
import argparse
import json
from pathlib import Path


def make_plan(faces, initial):
    placed = set(initial)
    vertices = set().union(*map(set, faces))
    edges = {tuple(sorted(e)) for face in faces for e in zip(face, face[1:] + face[:1])}
    steps = []
    while placed != vertices:
        step = None
        for i, face in enumerate(faces):
            if set(face) <= placed:
                continue
            for j in range(len(face)):
                cycle = face[j:] + face[:j]
                if set(cycle[:3]) <= placed:
                    step = ("panel", i, cycle)
                    break
            if step:
                break
        if step:
            placed.update(step[2])
        else:
            for v in sorted(vertices - placed):
                neighbors = sorted(u for u in placed if tuple(sorted((u, v))) in edges)
                if len(neighbors) >= 3:
                    step = ("unit", v, neighbors[:3])
                    placed.add(v)
                    break
        if step is None:
            break
        steps.append(step)
    return steps, sorted(vertices - placed)


def plan(faces, seed_faces):
    initial = set().union(*(faces[i] for i in seed_faces))
    steps, missing = make_plan(faces, initial)
    vertices = set().union(*faces)
    sphere_count = sum(op == "unit" for op, _, _ in steps)
    return dict(seed_faces=list(seed_faces), initial_vertices=len(initial), total_vertices=len(vertices),
                reached_vertices=len(vertices) - len(missing), missing=missing, steps=steps,
                binary_lifts=sphere_count, extension_bound=None if missing else 2**sphere_count,
                scope="Per fixed proper seed placement; counts are upper bounds, not realizations.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--seed-faces", required=True, help="Comma-separated zero-based face indices")
    args = parser.parse_args()
    body = json.loads(args.input.read_text())
    faces = body["faces"] if isinstance(body, dict) else body
    indices = list(map(int, args.seed_faces.split(",")))
    if not indices or any(i < 0 or i >= len(faces) for i in indices):
        parser.error("seed face index outside input face list")
    print(json.dumps(plan(faces, indices), indent=2))


if __name__ == "__main__":
    main()
