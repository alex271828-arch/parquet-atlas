"""An interval certificate of strict visibility for narrow kernels."""

from flint import arb
import geometry as G


def strict(faces, points, balls):
    # Called only after a proof of embedding. Try projections from the
    # centroid with decreasing margins before exact halfspace intersection.
    volume = sum(
        G.det(balls[f[0]], balls[f[j]], balls[f[j + 1]])
        for f in faces
        for j in range(1, len(f) - 1)
    )
    sign = G._ball_sign(volume)
    if sign:
        planes = [(G.scale(G._vector_normal(balls, *f[:3]), sign), balls[f[0]]) for f in faces]
        floating = [(tuple(map(float, n)), tuple(map(float, b))) for n, b in planes]
        for inset in (0.01, 0.001, 0.0001, 0.00001):
            trial = [float(sum(axis) / len(balls)) for axis in zip(*balls)]
            for _ in range(48):
                for n, b in floating:
                    excess = sum(a * (t - c) for a, t, c in zip(n, trial, b)) + inset
                    norm = sum(a * a for a in n)
                    if excess > 0 and norm > 0:
                        trial = [t - a * (excess / norm) for t, a in zip(trial, n)]
                candidate = tuple(map(arb, trial))
                if all(G.dot(n, G.sub(candidate, b)) < 0 for n, b in planes):
                    return True
    return exact(faces, points, balls)


exact = G._closed_kernel
