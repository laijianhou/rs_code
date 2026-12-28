"""Question 8, parts iv-vii: decode one symbol error in an RS code over GF(2^8)/0x11D.

Polynomials are lists with the LOWEST power first, so p[i] is the coefficient of x^i.
"""

from gf256 import EXP, LOG, NEC, div, inv, mul, poly_add, poly_eval, poly_mul, show
from rs_encode import encode

# ---------- iv. Syndromes: S_j = r(alpha^j) ----------
def syndromes(r):
    return [poly_eval(r, EXP[j]) for j in range(NEC)]


# ---------- v. Error locator: Lambda(x) = 1 + Lambda_1 x ----------
def error_locator(S):
    """For one error S_j = Y1 * X1^j, so S_1 = Lambda_1 * S_0."""
    if S[0] == 0:
        raise ValueError("not a single-symbol error")
    L1 = div(S[1], S[0])
    # Every later syndrome must follow the same ratio, or there is more than one error.
    if any(S[j + 1] != mul(L1, S[j]) for j in range(NEC - 1)):
        raise ValueError("not a single-symbol error")
    return [1, L1]


# ---------- vi. Chien search ----------
def chien_search(Lam, n):
    """Try x = alpha^(-i) for each position i. A root means the error is at x^i."""
    for i in range(n):
        root = inv(EXP[i])
        if poly_eval(Lam, root) == 0:
            return root, inv(root), i      # root, X1, position
    raise ValueError("error locator has no root inside the codeword")


# ---------- vii. Forney algorithm ----------
def forney(S, Lam, X1):
    omega = poly_mul(S, Lam)[:NEC]         # S(x) Lambda(x) mod x^4
    # Formal derivative: i * Lam[i] is Lam[i] for odd i and 0 for even i (characteristic 2).
    dLam = [Lam[i] if i % 2 else 0 for i in range(1, len(Lam))]
    X1_inv = inv(X1)
    Y1 = div(mul(X1, poly_eval(omega, X1_inv)), poly_eval(dLam, X1_inv))
    return omega, dLam, Y1


if __name__ == "__main__":
    C = encode([0x02, 0x01])               # the codeword from parts i-ii
    E = [0, 0, 0x02, 0, 0, 0]              # E(x) = 2x^2
    r = poly_add(C, E)

    print("(polynomials are listed from x^0 upwards)")
    print("C(x)            =", show(C))
    print("r(x)            =", show(r))

    S = syndromes(r)
    print("\niv.  S0..S3     =", show(S))
    print("     E(alpha^j) =", show(syndromes(E)))

    Lam = error_locator(S)
    print("\nv.   Lambda(x)  =", show(Lam))

    root, X1, pos = chien_search(Lam, len(r))
    print(f"\nvi.  root       = 0x{root:02X} = alpha^{LOG[root]}")
    print(f"     X1         = 0x{X1:02X} = alpha^{LOG[X1]}, so the error is at x^{pos}")

    omega, dLam, Y1 = forney(S, Lam, X1)
    print("\nvii. Omega(x)   =", show(omega))
    print("     Lambda'(x) =", show(dLam))
    print(f"     Y1         = 0x{Y1:02X}, so E(x) = {Y1}x^{pos}")

    corrected = r.copy()
    corrected[pos] ^= Y1
    print("\nCorrected r(x)  =", show(corrected))
    print("Matches C(x)?    ", corrected == C)
