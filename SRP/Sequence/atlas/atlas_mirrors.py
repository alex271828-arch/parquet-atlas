"""Identify mirror partners among the realizations stored in the Atlas."""
import numpy as np

from srp_piece_match import PieceMatcher


def add_mirror_identifiers(atlas):
    """Complete reciprocal mirror_identifier fields using face-preserving fits.

    A reflection followed by a proper rigid motion covers all improper rigid
    motions. An achiral realization matches itself. A chiral realization with
    no partner in the catalogue remains a singleton.
    """
    matcher = PieceMatcher(atlas)
    records = {}
    pairs = {}
    for shape in atlas["shapes"]:
        for record in shape["realizations"]:
            identifier = record["identifier"]
            if identifier in records:
                raise ValueError(f"Duplicate Atlas identifier {identifier}")
            records[identifier] = record
            points = np.array(record["exact_coordinate_display"]["numeric_vertices"], dtype=float)
            points[:, 0] *= -1
            matches = matcher.match_piece(shape["faces"], points)["atlas_ids"]
            if len(matches) > 1:
                raise ValueError(f"Reflection of {identifier} matches multiple realizations: {matches}")
            partner = matches[0] if matches else None
            if (partner == identifier) != (not record["symmetry"]["chiral"]):
                raise ValueError(f"Reflection of {identifier} disagrees with its geometric chirality")
            if record.get("mirror_identifier") and record["mirror_identifier"] != partner:
                raise ValueError(f"Recorded mirror partner of {identifier} disagrees with the geometry")
            if partner and partner != identifier:
                pairs[identifier] = partner

    for identifier, partner in pairs.items():
        if pairs.get(partner) != identifier:
            raise ValueError(f"Mirror match between {identifier} and {partner} is not reciprocal")
    for identifier, partner in pairs.items():
        records[identifier]["mirror_identifier"] = partner
    atlas.setdefault("provenance", {})["mirror_identification"] = (
        "Each unit-edge realization was reflected and numerically compared with Atlas realizations "
        "under face-preserving relabellings and proper rigid motions. Distinct mirror partners "
        "carry reciprocal mirror_identifier fields."
    )
