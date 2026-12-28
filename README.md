# Reed–Solomon code over GF(2⁸): worked example

A small Python implementation of a shortened Reed–Solomon code with the same field and generator convention as QR codes. It encodes a 2-byte message, adds an error to one byte, then finds and corrects that error, printing each step so you can compare it with working done by hand.

## Setup

| Parameter | Value |
|---|---|
| Field | GF(2⁸) with $P(x) = x^8 + x^4 + x^3 + x^2 + 1$ (0x11D) |
| Primitive element | $\alpha = 2$ |
| Error-correction symbols | $n_{ec} = 4$ |
| Generator polynomial | $g(x) = (x+1)(x+2)(x+4)(x+8) = x^4 + 15x^3 + 54x^2 + 120x + 64$ |
| Message | $M(x) = 2x + 1$, bytes `02 01` |

## Run it

You need Python 3.10 or later. There is nothing to install.

```bash
python3 rs_encode.py   # parts i-iii
python3 rs_decode.py   # parts iv-vii
```

## Files

| File | Contents |
|---|---|
| `gf256.py` | GF(2⁸) arithmetic and polynomial helpers used by both scripts |
| `rs_encode.py` | Message shift, polynomial division, systematic codeword, error injection |
| `rs_decode.py` | Syndromes, error locator, Chien search, Forney algorithm |

Polynomials are stored as lists with the lowest power first, so `p[2]` is the coefficient of $x^2$. The one exception is the message passed to `encode`, which is written highest power first: `encode([0x02, 0x01])` encodes $2x + 1$.

## Encoding and error injection (parts i–iii)

**i. Shift the message.** Multiplying by $x^4$ makes room for four error-correction symbols:

$$M(x)\,x^4 = 2x^5 + x^4$$

**ii. Divide by g(x).** The remainder fills those four places:

$$R(x) = \text{0xC9}\,x^3 + \text{0x98}\,x^2 + \text{0xC1}\,x + \text{0x93}$$

$$C(x) = 2x^5 + x^4 + \text{0xC9}\,x^3 + \text{0x98}\,x^2 + \text{0xC1}\,x + \text{0x93}$$

The message bytes appear unchanged at the front, which is what makes the code systematic.

**iii. Inject an error.** Adding $E(x) = 4x^2$ changes the $x^2$ coefficient from 0x98 to 0x98 ⊕ 0x04 = 0x9C:

$$r(x) = 2x^5 + x^4 + \text{0xC9}\,x^3 + \text{0x9C}\,x^2 + \text{0xC1}\,x + \text{0x93}$$

A burst of flipped bits inside one byte still counts as one symbol error. The code works on whole bytes, each one a single element of GF(2⁸), so the burst changes one coefficient by one nonzero value $Y_1$. The decoder has one position and one value to find, whether 1 bit or all 8 bits were flipped.

## Decoding (parts iv–vii)

This part uses a different error, $E(x) = 2x^2$, on the same codeword.

| Part | Step | Result |
|---|---|---|
| iv | Syndromes $S_j = r(\alpha^j) = E(\alpha^j)$ | $S = (2, 8, 32, 128)$ |
| v | Error locator, $\Lambda_1 = S_1 / S_0$ | $\Lambda(x) = 1 + 4x$ |
| vi | Chien search, root $\alpha^{-2} = \alpha^{253} = \text{0x47}$ | $X_1 = 4 = \alpha^2$, so the error is at $x^2$ |
| vii | Forney, $\Omega(x) = 2$ and $\Lambda'(x) = 4$ | $Y_1 = \dfrac{4 \cdot 2}{4} = 2$ |

The recovered error is $E(x) = 2x^2$. Adding it to $r(x)$ gives back $C(x)$.

## Limits

The decoder corrects one symbol error. Four error-correction symbols are enough to correct two, but that needs a more general method for finding $\Lambda(x)$, such as the Berlekamp–Massey algorithm. The decoder also expects an error to be present: a codeword with no errors raises `ValueError`. Codewords can be at most 255 bytes long, including the four error-correction symbols.
