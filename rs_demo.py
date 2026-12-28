"""Encode a message, inject the errors you choose, then decode and print every step.

    python3 rs_demo.py                                  message 02 01, error 02 at x^2
    python3 rs_demo.py --error 2:04                     a different error value
    python3 rs_demo.py --error 2:02 --error 5:1F        two errors
    python3 rs_demo.py --text "Hello" --nec 8 --error 0:FF --error 3:10 --error 9:7A

An error is POSITION:VALUE. The position is the power of x and the value is in hexadecimal.
"""

import argparse

from gf256 import EXP, NEC, inv, poly_add
from rs_decode import DecodingError, berlekamp_massey, chien_search, decode, forney, syndromes
from rs_encode import encode, error_poly, generator_poly, remainder, shift_message


def poly(p):
    """Write a coefficient list as a polynomial, highest power first."""
    terms = []
    for i in range(len(p) - 1, -1, -1):
        if p[i]:
            x = "" if i == 0 else "x" if i == 1 else f"x^{i}"
            terms.append(x if p[i] == 1 and x else f"{p[i]}{x}")
    return " + ".join(terms) or "0"


def hex_bytes(p):
    """Write a codeword as bytes, highest power first."""
    return " ".join(f"{c:02X}" for c in reversed(p))


def parse_error(text):
    try:
        position, magnitude = text.split(":")
        position, magnitude = int(position), int(magnitude, 16)
    except ValueError:
        raise argparse.ArgumentTypeError(f"{text!r} is not POSITION:VALUE, e.g. 2:04") from None
    if position < 0 or not 1 <= magnitude <= 255:
        raise argparse.ArgumentTypeError(f"{text!r}: need position >= 0 and value 01 to FF")
    return position, magnitude


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--message", default="02 01", help='message bytes in hex, e.g. "02 01"')
    source.add_argument("--text", help='message as text, e.g. "Hello"')
    parser.add_argument("--error", action="append", type=parse_error, metavar="POS:VALUE",
                        help="error to inject, can be repeated (default 2:02)")
    parser.add_argument("--no-error", action="store_true", help="send the codeword unchanged")
    parser.add_argument("--nec", type=int, default=NEC,
                        help=f"number of EC symbols, corrects nec // 2 errors (default {NEC})")
    args = parser.parse_args()

    try:
        message = list(args.text.encode() if args.text is not None else bytes.fromhex(args.message))
    except ValueError:
        parser.error('--message must be hex bytes, e.g. "02 01"')
    if not message:
        parser.error("the message is empty")
    if args.nec < 2 or len(message) + args.nec > 255:
        parser.error("need nec >= 2 and at most 255 symbols in total")
    if args.no_error and args.error:
        parser.error("use either --error or --no-error")

    pairs = [] if args.no_error else args.error or [(2, 0x02)]
    errors = dict(pairs)
    if len(errors) != len(pairs):
        parser.error("each position can have only one error")
    n = len(message) + args.nec
    if any(position >= n for position in errors):
        parser.error(f"this codeword has positions 0 to {n - 1}")
    return message, errors, args.nec


def main():
    message, errors, nec = parse_args()

    print(f"RS code over GF(2^8)/0x11D with {nec} EC symbols, corrects up to {nec // 2} errors")
    print("Coefficients are in decimal, bytes are in hexadecimal.\n")
    shifted = shift_message(message, nec)
    C = encode(message, nec)
    E = error_poly(len(C), errors)
    r = poly_add(C, E)
    print("g(x)             =", poly(generator_poly(nec)))
    print(f"i.   M(x) x^{nec}".ljust(16), "=", poly(shifted))
    print("ii.  R(x)        =", poly(remainder(shifted, generator_poly(nec))))
    print("     C(x)        =", poly(C))
    print("     sent        =", hex_bytes(C))
    print("iii. E(x)        =", poly(E))
    print("     r(x)        =", poly(r))
    print("     received    =", hex_bytes(r))

    # From here on, only r(x) is used.
    S = syndromes(r, nec)
    print("\niv.  Syndromes   =", S)
    if not any(S):
        print("     All zero, so no error is detected.")
    else:
        Lam, L, steps = berlekamp_massey(S)
        print("\nv.   Berlekamp-Massey")
        print("      j   S_j     d   L   Lambda(x), lowest power first")
        for j, s, d, length, current in steps:
            print(f"     {j:2d}   {s:3d}   {d:3d}  {length:2d}   {current}")
        print("     Lambda(x)   =", poly(Lam))

        positions = chien_search(Lam, len(r))
        print("\nvi.  Chien search")
        for i in positions:
            print(f"     root {inv(EXP[i])}, X = {EXP[i]} = alpha^{i}, so there is an error at x^{i}")
        if not positions:
            print("     no roots inside the codeword")

    try:
        corrected, found = decode(r, nec)
    except DecodingError as problem:
        print("\nResult: decoding failed,", problem)
        return
    if found:
        omega, dLam, values = forney(S, Lam, positions)
        print("\nvii. Omega(x)    =", poly(omega))
        print("     Lambda'(x)  =", poly(dLam))
        for i, Y in zip(positions, values):
            print(f"     error value at x^{i} is {Y} = 0x{Y:02X}")
        print("     E(x) found  =", poly(error_poly(len(r), found)))

    print("\nCorrected        =", hex_bytes(corrected))
    if corrected == C:
        print("Result: this is the codeword that was sent.")
    else:
        print("Result: this is a valid codeword but NOT the one that was sent, because there were")
        print(f"        more than {nec // 2} errors.")


if __name__ == "__main__":
    main()
