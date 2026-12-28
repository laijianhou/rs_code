"""Question 8, parts i-iii: systematic RS encoding over GF(2^8)/0x11D, then one symbol error.

Polynomials are lists with the LOWEST power first, so p[i] is the coefficient of x^i.
"""

from gf256 import EXP, NEC, mul, poly_add, poly_mul, show


def generator_poly():
    """g(x) = (x + alpha^0)(x + alpha^1)(x + alpha^2)(x + alpha^3)."""
    g = [1]
    for j in range(NEC):
        g = poly_mul(g, [EXP[j], 1])       # x - alpha^j equals x + alpha^j here
    return g


# ---------- i. Shift the message: M(x) x^4 ----------
def shift_message(message):
    """message is in the question's order, highest power first: (2, 1) means 2x + 1."""
    return [0] * NEC + list(reversed(message))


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


def encode(message):
    """C(x) = M(x) x^4 + R(x)."""
    shifted = shift_message(message)
    R = remainder(shifted, generator_poly())
    return R + shifted[NEC:]               # the low 4 coefficients of M(x) x^4 are zero


# ---------- iii. Inject one symbol error ----------
def single_error(n, position, value):
    """E(x) = value * x^position, as a list of n coefficients."""
    E = [0] * n
    E[position] = value
    return E


if __name__ == "__main__":
    message = [0x02, 0x01]                 # M(x) = 2x + 1
    g = generator_poly()
    shifted = shift_message(message)
    R = remainder(shifted, g)
    C = encode(message)

    print("(polynomials are listed from x^0 upwards)")
    print("g(x)            =", show(g))
    print("\ni.   M(x) x^4   =", show(shifted))
    print("\nii.  R(x)       =", show(R))
    print("     C(x)       =", show(C))
    print("     C(x) mod g =", show(remainder(C, g)), "(all zero, so C(x) is a valid codeword)")

    E = single_error(len(C), position=2, value=0x04)
    r = poly_add(C, E)
    print("\niii. E(x)       =", show(E))
    print("     r(x)       =", show(r))

    # Any number of flipped bits inside one byte still changes only one coefficient.
    print("\n     Error at x^2   bits flipped   symbols changed")
    for value in (0x04, 0x3C, 0xFF):
        burst = poly_add(C, single_error(len(C), 2, value))
        changed = sum(a != b for a, b in zip(C, burst))
        print(f"     0x{value:02X}           {value.bit_count()}              {changed}")
