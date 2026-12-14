"""Validate supplied parquet face words and spherical links at the seed."""
from parquet_layer_belts import layer_spokes
from parquet_layer_links import angle
from parquet_trivalent_survey import FACES, relabel


class InfeasibleBelt(ValueError):
    """The corner states are well formed but contradict a geometric constraint."""


MIXED_WORDS = {relabel(word, i, sign) for word in FACES
               for i in range(len(word)) for sign in (-1, 1)}


def _labels(word, minimum, name):
    if not isinstance(word, (list, tuple)) or len(word) < minimum:
        raise ValueError(f"{name} needs at least {minimum} sector labels")
    if any(type(label) is not int or label < 3 for label in word):
        raise ValueError(f"{name} requires integer sector labels of at least 3")


def validate_word(word):
    """Accept exactly the constant and mixed face words in Pryakhin's catalogue."""
    _labels(word, 3, "A face word")
    if len(word) == word[0] and all(label == word[0] for label in word):
        return
    if tuple(word) not in MIXED_WORDS:
        raise ValueError("The supplied face word is outside the parquet catalogue")


def validate_corners(face, belt):
    """Check the input and strict spherical inequalities without propagating folds."""
    validate_word(face)
    if not isinstance(belt, (list, tuple)) or len(belt) != len(face):
        raise ValueError("Supply one corner state per seed vertex")
    for i, state in enumerate(belt):
        _labels(state, 2, f"Corner state {i}")
    for i, (seed_label, state) in enumerate(zip(face, belt)):
        angles = [angle(n) for n in (seed_label, *state)]
        perimeter = sum(angles)
        if perimeter >= 2:
            raise InfeasibleBelt(f"Seed vertex {i} has nonpositive angular defect")
        if 2 * max(angles) >= perimeter:
            raise InfeasibleBelt(f"Strict spherical polygon inequality fails at seed vertex {i}")


def validate_belt(face, belt):
    """Validate the corners and, where trivalent anchors suffice, their folds."""
    validate_corners(face, belt)
    degrees = {len(state) + 1 for state in belt}
    if 3 in degrees and degrees <= {3, 4}:
        try:
            layer_spokes(tuple(face), tuple(map(tuple, belt)))
        except ValueError as error:
            raise InfeasibleBelt(str(error)) from error
