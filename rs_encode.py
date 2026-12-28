"""Systematic Reed-Solomon encoding over GF(2^8)/0x11D, and error injection.

Polynomials are lists with the LOWEST power first, so p[i] is the coefficient of x^i.
"""

from gf256 import EXP, NEC, mul, poly_mul


def generator_poly(nec=NEC):
    """g(x) = (x + alpha^0)(x + alpha^1) ... (x + alpha^(nec-1))."""
    g = [1]
    for j in range(nec):
        g = poly_mul(g, [EXP[j], 1])       # x - alpha^j equals x + alpha^j here
    return g


# ---------- i. Shift the message: M(x) x^nec ----------
def shift_message(message, nec=NEC):
    """message has the highest power first: [2, 1] means 2x + 1."""
    return [0] * nec + list(reversed(message))


# ---------- ii. Remainder and systematic codeword ----------
def remainder(dividend, g):
    """Long division by g(x), which is monic, so each quotient term is the leading coefficient."""
    rem = list(dividend)
    deg_g = len(g) - 1
    for top in range(len(rem) - 1, deg_g - 1, -1):
        q = rem[top]
        for i, coeff in enumerate(g):
            rem[top - deg_g + i] ^= mul(q, coeff)
    return rem[:deg_g]


def encode(message, nec=NEC):
    """C(x) = M(x) x^nec + R(x)."""
    if len(message) + nec > 255:
        raise ValueError("a codeword can have at most 255 symbols")
    shifted = shift_message(message, nec)
    R = remainder(shifted, generator_poly(nec))
    return R + shifted[nec:]               # the low nec coefficients of M(x) x^nec are zero


# ---------- iii. Choose the errors to inject ----------
def error_poly(n, errors):
    """errors maps position to value: {2: 0x04, 5: 0x1F} means E(x) = 0x1F x^5 + 0x04 x^2."""
    E = [0] * n
    for position, magnitude in errors.items():
        E[position] = magnitude
    return E
