"""Regenerate exact cubic invariants used by both prime classifiers."""
import json
import math
from pathlib import Path


def limbs(number, width, suffix=""):
    if number <= 0:
        raise ValueError("a limb array requires a positive integer")
    mask = (1 << width) - 1
    parts = []
    while number:
        parts.append(str(number & mask) + suffix)
        number >>= width
    return "{" + ",".join(reversed(parts)) + "}"


def headers(field):
    _, b, c, d = field["cubic_polynomial_desc"]
    p = b*b - 3*c
    q = -2*b**3 + 9*b*c - 27*d
    numerator, denominator = q*q - 2*p**3, p**3
    common = math.gcd(numerator, denominator)
    values = [("disc", -field["field_discriminant"]), ("td", denominator//common),
              ("tn", abs(numerator)//common), ("absQ", abs(q))]
    scalar = "#pragma once\n"
    for name, value in values:
        scalar += "constexpr uint64_t " + name + "[]=" + limbs(value, 64, "ULL") + ";\n"
    scalar += "constexpr int tn_sign=" + ("1" if numerator > 0 else "-1") + ";\n"
    vector = "constexpr int pp[]=" + limbs(p, 26) + ",qq[]=" + limbs(abs(q), 26) + ";\n"
    return {"curve_constants.h": scalar, "vector_consts.h": vector}
