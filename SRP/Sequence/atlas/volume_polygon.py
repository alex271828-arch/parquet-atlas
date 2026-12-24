"""Unit-edge volumes of the Atlas's regular-ring constructions."""
import sympy as sp


def polygon_volume(shape, record, body):
    """Return the volume in the printed ring constants, or None for other sources.

    The apothem is R*q, so the two regular n-gonal bases have area n*R*q/2
    apiece. In an antiprism the halfway section is a regular 2n-gon with
    circumradius R*cos(pi/(2*n)). Its area is n*R*(1+q)/4. Applying the
    prismoid formula at height h gives the expression below.

    For a prism the height is one. Replacing a square by four triangles
    adds or removes a unit-base pyramid of height sqrt(2)/2.
    """
    if shape.get("source_kind") != "polygon_construction":
        return None
    n = shape["marked_size"]
    names = {c["name"] for c in body["constants"]}
    if not {"q", "R"} <= names:
        raise ValueError("Missing polygon ring constants")
    q, radius = sp.symbols("q R")
    if "h" in names:
        if shape["augmented_sides"]:
            raise ValueError("Unexpected augmented antiprism")
        return n * radius * sp.Symbol("h") * (1 + 2*q) / 6
    inward = set(record["inward_sides"])
    outward = set(record["outward_sides"])
    if inward & outward or inward | outward != set(shape["augmented_sides"]):
        raise ValueError("The prism's augmented sides must partition into inward and outward tips")
    return n*radius*q/2 + (len(outward)-len(inward))*sp.sqrt(2)/6
