"""GF(2^8)/0x11D arithmetic and polynomial helpers shared by the encoder and decoder.

Polynomials are lists with the LOWEST power first, so p[i] is the coefficient of x^i.
"""

PRIM = 0x11D  # x^8 + x^4 + x^3 + x^2 + 1
NEC = 4       # number of EC symbols, so the roots of g(x) are alpha^0 .. alpha^3

# ---------- GF(2^8) arithmetic ----------
# EXP[i] = alpha^i and LOG[alpha^i] = i. EXP is doubled so mul() needs no "mod 255".
EXP = [0] * 510
LOG = [0] * 256
value = 1
for i in range(255):
    EXP[i] = EXP[i + 255] = value
    LOG[value] = i
    value <<= 1            # multiply by alpha = 2
    if value & 0x100:      # degree reached 8, so reduce by P(x)
        value ^= PRIM


def mul(a, b):
    if a == 0 or b == 0:
        return 0
    return EXP[LOG[a] + LOG[b]]


def inv(a):
    if a == 0:
        raise ZeroDivisionError("0 has no inverse in GF(2^8)")
    return EXP[255 - LOG[a]]


def div(a, b):
    return mul(a, inv(b))


def poly_eval(p, x):
    """Evaluate p(x) by Horner's method. Addition is XOR."""
    result = 0
    for coeff in reversed(p):
        result = mul(result, x) ^ coeff
    return result


def poly_add(p, q):
    """Add two polynomials of the same length. Subtraction is the same operation."""
    return [a ^ b for a, b in zip(p, q, strict=True)]


def poly_mul(p, q):
    result = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            result[i + j] ^= mul(a, b)
    return result


def show(p):
    return "[" + ", ".join(f"0x{c:02X}" for c in p) + "]"
