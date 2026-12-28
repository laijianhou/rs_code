# Reed–Solomon code over GF(2⁸): encode, inject errors, decode

A small Python implementation of a Reed–Solomon code with the same field and generator convention as QR codes. You choose a message and the errors to inject. The program encodes the message and adds the errors. It then decodes in four steps: syndromes, Berlekamp–Massey for the error locator polynomial $\Lambda(x)$, Chien search for the error positions, and the Forney algorithm for the error values. Every step is printed so you can compare it with working done by hand.

## Run it

You need Python 3.10 or later. There is nothing to install.

```bash
python3 rs_demo.py                              # message 02 01, error 02 at x^2
python3 rs_demo.py --error 2:04                 # a different error value
python3 rs_demo.py --error 2:02 --error 5:1F    # two errors
python3 rs_demo.py --text "Hello" --nec 8 --error 0:FF --error 3:10 --error 9:7A
```

| Option | Meaning |
|---|---|
| `--error POS:VALUE` | Inject an error. `POS` is the power of $x$ and `VALUE` is in hexadecimal. Repeat it for more errors. |
| `--no-error` | Send the codeword unchanged |
| `--message "02 01"` | Message bytes in hexadecimal |
| `--text "Hello"` | Message as text |
| `--nec 8` | Number of error-correction symbols, $n_{ec}$ (default 4) |

The code corrects up to $\lfloor n_{ec}/2 \rfloor$ wrong bytes, so 2 with the default setting.

## Files

| File | Contents |
|---|---|
| `gf256.py` | GF(2⁸) arithmetic and polynomial helpers |
| `rs_encode.py` | Generator polynomial, polynomial division, systematic encoding, error polynomial |
| `rs_decode.py` | Syndromes, Berlekamp–Massey, Chien search, Forney algorithm, and `decode`, which runs them all |
| `rs_demo.py` | The command-line program above |

Polynomials are stored as lists with the lowest power first, so `p[2]` is the coefficient of $x^2$. The one exception is the message passed to `encode`, which is written highest power first: `encode([0x02, 0x01])` encodes $2x + 1$.

You can also use the functions directly:

```python
from rs_encode import encode
from rs_decode import decode

r = encode([0x02, 0x01])
r[2] ^= 0x02              # error at x^2
r[5] ^= 0x1F              # error at x^5
codeword, errors = decode(r)
print(errors)             # {2: 2, 5: 31}
```

## How it works

The field is GF(2⁸) with $P(x) = x^8 + x^4 + x^3 + x^2 + 1$ (0x11D) and primitive element $\alpha = 2$. The generator polynomial is $g(x) = (x-\alpha^0)(x-\alpha^1)\cdots(x-\alpha^{n_{ec}-1})$.

1. **Encode.** Divide $M(x)\,x^{n_{ec}}$ by $g(x)$ and add the remainder: $C(x) = M(x)\,x^{n_{ec}} + R(x)$. The message bytes appear unchanged at the front.
2. **Inject errors.** The received polynomial is $r(x) = C(x) + E(x)$. The decoder only sees $r(x)$.
3. **Syndromes.** $S_j = r(\alpha^j)$ for $j = 0, \dots, n_{ec}-1$. They are all zero when $r(x)$ is a codeword.
4. **Berlekamp–Massey.** Find the shortest recurrence $S_j = \Lambda_1 S_{j-1} + \cdots + \Lambda_L S_{j-L}$ that produces the syndromes. It reads one syndrome at a time, compares it with the prediction, and corrects $\Lambda(x)$ when they differ. The final length $L$ is the number of errors.
5. **Chien search.** Test $x = \alpha^{-i}$ for each position $i$. If $\Lambda(\alpha^{-i}) = 0$, there is an error at $x^i$.
6. **Forney.** With $\Omega(x) = S(x)\Lambda(x) \bmod x^{n_{ec}}$, the error value at position $i$ is $Y = X\,\Omega(X^{-1}) / \Lambda'(X^{-1})$, where $X = \alpha^i$.

## Worked examples

Both examples use the message `02 01`, which gives the codeword `02 01 C9 98 C1 93`.

| | One error | Two errors |
|---|---|---|
| Error injected | $E(x) = 2x^2$ | $E(x) = 31x^5 + 2x^2$ |
| Received bytes | `02 01 C9 9A C1 93` | `1D 01 C9 9A C1 93` |
| Syndromes | $(2, 8, 32, 128)$ | $(29, 207, 229, 5)$ |
| $\Lambda(x)$ | $1 + 4x$ | $1 + 36x + 128x^2$ |
| Error positions | $x^2$ | $x^2$ and $x^5$ |
| $\Omega(x)$ | $2$ | $29 + 60x$ |
| $\Lambda'(x)$ | $4$ | $36$ |
| Error values | $2$ | $2$ and $31$ |

## Limits

With more than $\lfloor n_{ec}/2 \rfloor$ errors, the decoder usually reports that it cannot decode. In rare cases the received word is closer to a different codeword, and the decoder returns that one instead. No decoder can avoid this from $r(x)$ alone. The demo knows what was sent, so it tells you when this happens.

A codeword can be at most 255 bytes long, including the error-correction symbols.
