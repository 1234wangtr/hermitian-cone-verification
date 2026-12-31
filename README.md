# Hermitian Cones and Shared-Check Puncturing of a Binary BCH Code

Verification code and binary generator matrices for the nested codes of length 231 and five related constructions. All computations run locally using only the Python standard library.

## Reproduce the checks

Use Python 3.10 or newer with assertions enabled. From the root of this repository run

```sh
python -B verif/check.py
python -B verif/verify.py
```

Both scripts exit with status zero and print a final `PASS` line on success. Neither command modifies the supplied data. On systems where the Python 3 executable is named `python3`, use that command instead. Both scripts reject optimized mode (`-O` or `-OO`).

### Two principal codes

[check.py](verif/check.py) constructs the extended binary BCH parent, tests its parity moments at exponents 0 through 86, constructs the cone and its sections, and verifies the common parity after shortening ten singletons. It rebuilds both matrices row by row, tests nesting and checks that all 231 columns in each are nonzero and pairwise distinct.

| Binary code | Deleted patterns | Maximum deleted weight | Weight-88 witness | Matrix |
|---|---:|---:|---|---|
| [231, 34, 78] | 1,024 | 10 | A | [G231_34](verif/data/G231_34.txt) |
| [231, 32, 80] | 256 | 8 | C | [G231_32](verif/data/G231_32.txt) |

The moment checks rule out parent words of weight 1 to 87 by the Vandermonde determinant on the support. Enumerating the entire **projection** on the deleted positions bounds the loss for every word. The two witnesses attain the resulting lower bounds, so the distances are exact. This verification does not need to enumerate all 2^34 messages.

### Geometry and all seven codes

[verify.py](verif/verify.py) verifies the local ranks 21 and 7, the affine weight distribution, the product-code rank 143, the 21,760 distinct affine images, the 2,016 admissible sections on the reference cone, all 32 refinements of the chosen section and the three trace witnesses. The proof that the affine images exhaust the minimum supports is in the paper. The 43,868,160 deletion sets count coordinate choices and may give equivalent codes.

The five other matrices have parameters [232, 34, 78], [230, 34, 77], [230, 33, 78], [230, 32, 79] and [229, 33, 77]. Each file in [verif/data](verif/data) has one generator row per line, with the surviving field labels in increasing order from left to right. The field modulus is X^8 + X^4 + X^3 + X^2 + 1 (0x11D). The least significant bit represents the constant term.

To regenerate and **overwrite** the seven matrix files in a working copy, run `python -B verif/verify.py --export`. Run both default commands first if you want to check the distributed files.
