"""Reed-Solomon decoding over GF(2^8)/0x11D: Berlekamp-Massey, Chien search and Forney.

Corrects up to nec // 2 symbol errors, using only the received polynomial r(x).
Polynomials are lists with the LOWEST power first, so p[i] is the coefficient of x^i.
"""

from gf256 import EXP, NEC, div, inv, mul, poly_eval, poly_mul


class DecodingError(ValueError):
    """The received word has more errors than the code can correct."""


# ---------- iv. Syndromes: S_j = r(alpha^j) ----------
def syndromes(r, nec=NEC):
    return [poly_eval(r, EXP[j]) for j in range(nec)]


# ---------- v. Error locator Lambda(x) by Berlekamp-Massey ----------
def berlekamp_massey(S):
    """Find the shortest recurrence S_j = Lambda_1 S_(j-1) + ... + Lambda_L S_(j-L).

    Returns Lambda(x), its length L (the number of errors) and a log of the steps.
    """
    Lam, L = [1], 0                        # current recurrence and its length
    old, old_d, shift = [1], 1, 1          # Lambda(x) and d from before L last grew
    steps = []
    for j in range(len(S)):
        # Discrepancy: the difference between S_j and what the recurrence predicts.
        d = S[j]
        for i in range(1, min(L, len(Lam) - 1) + 1):
            d ^= mul(Lam[i], S[j - i])

        if d == 0:                         # the prediction is right, so keep Lambda(x)
            shift += 1
        else:                              # Lambda(x) - (d / old_d) x^shift old(x)
            fix = [0] * shift + [mul(div(d, old_d), c) for c in old]
            size = max(len(Lam), len(fix))
            new = [a ^ b for a, b in zip(Lam + [0] * (size - len(Lam)),
                                         fix + [0] * (size - len(fix)))]
            if 2 * L <= j:                 # the recurrence is too short, so L must grow
                old, old_d, shift = Lam, d, 1
                L = j + 1 - L
            else:
                shift += 1
            Lam = new
        while Lam[-1] == 0:                # drop zero leading coefficients
            Lam = Lam[:-1]
        steps.append((j, S[j], d, L, Lam))
    return Lam, L, steps


# ---------- vi. Chien search ----------
def chien_search(Lam, n):
    """Try x = alpha^(-i) for each position i. A root means there is an error at x^i."""
    return [i for i in range(n) if poly_eval(Lam, inv(EXP[i])) == 0]


# ---------- vii. Forney algorithm ----------
def forney(S, Lam, positions):
    """Y_k = X_k Omega(X_k^-1) / Lambda'(X_k^-1), where X_k = alpha^position."""
    omega = poly_mul(S, Lam)[:len(S)]      # S(x) Lambda(x) mod x^nec
    # Formal derivative: i * Lam[i] is Lam[i] for odd i and 0 for even i (characteristic 2).
    dLam = [Lam[i] if i % 2 else 0 for i in range(1, len(Lam))]
    values = []
    for i in positions:
        X, X_inv = EXP[i], inv(EXP[i])
        values.append(div(mul(X, poly_eval(omega, X_inv)), poly_eval(dLam, X_inv)))
    return omega, dLam, values


# ---------- All steps together ----------
def decode(r, nec=NEC):
    """Return the corrected codeword and the errors found, as {position: value}."""
    S = syndromes(r, nec)
    if not any(S):
        return list(r), {}                 # all syndromes are zero: no error detected
    Lam, L, _ = berlekamp_massey(S)
    positions = chien_search(Lam, len(r))
    # A valid Lambda(x) has degree L and L different roots inside the codeword.
    if L > nec // 2 or len(Lam) - 1 != L or len(positions) != L:
        raise DecodingError(f"more than {nec // 2} symbol errors, cannot decode")
    _, _, values = forney(S, Lam, positions)
    corrected = list(r)
    for position, magnitude in zip(positions, values):
        corrected[position] ^= magnitude
    return corrected, dict(zip(positions, values))
