# Elliptic gluing and Prym cover traits

The `elliptic_gluing` and `elliptic_prym_covers` traits describe different
constructions. Both accept short Weierstrass curves over prime fields of
characteristic greater than three. They use the supplied curve's order and trace
metadata for Frobenius calculations; validate those inputs independently when
analyzing new candidate curves.

```sh
dissect-compute-json -t elliptic_gluing -i examples/nist_gluing_curves.json
dissect-compute-json -t elliptic_prym_covers -i examples/nist_gluing_curves.json \
  --params '{"compute_score":0}'
```

The NIST example parameters were transcribed from OpenSSL 3.5.7 explicit curve
parameters. `compute_score:0` constructs the covers without attempting large
genus-two point counts. With the default `compute_score:1`, NIST-sized inputs
retain the exact cover models and return `score_status:resource_limit`.

## Elliptic self-gluing

For `E: y²=x³+ax+b`, `elliptic_gluing` factors the 2-division cubic and the
3-division quartic. A factor of degree one in the latter identifies a rational
cyclic order-three subgroup, whether or not its nonzero points are rational.

When the 2-division cubic is irreducible, Frobenius cyclically permutes the
three nonzero 2-torsion points. Its two nonidentity commuting permutations
give the cyclic self-gluing construction. When `j=0`, those maps are induced
by curve automorphisms and give reducible gluings; otherwise the resulting
principally polarized surface is a smooth genus-two Jacobian. The output fields beginning
`two_cyclic_` describe this construction only; zero does not rule out every
other 2-gluing on a reducible cubic.

The quartic's factor degrees give Frobenius's permutation of the four lines of
`E[3]`. Together with the trace and determinant modulo three, they determine
its conjugacy class, including the scalar-versus-Jordan ambiguity. The trait
enumerates the invertible matrices commuting with that Frobenius matrix and
having determinant `-1` modulo three. These are precisely the rational
anti-isometries of `E[3]` for the Weil pairing.

The trait evaluates the classical modular polynomial `Phi_2(j,j)`. If it is
nonzero, no degree-two self-isogeny can make a counted 3-gluing reducible, so
`smooth_three_self_gluings_certified` equals the anti-isometry count. If it
vanishes, the smooth count is null unless the anti-isometry count is zero:
individual maps need further testing. Counts are maps, not distinct genus-two
isomorphism classes.

| Curve | 2-division degrees | 3-division degrees | Rational 3-kernels | Rational 3-anti-isometries |
| --- | --- | --- | ---: | ---: |
| P-192 | 3 | 4 | 0 | 4 |
| P-224 | 3 | 1+1+1+1 | 4 | 24 |
| P-256 | 3 | 1+3 | 1 | 0 |
| P-384 | 3 | 4 | 0 | 4 |
| P-521 | 3 | 2+2 | 0 | 4 |

These properties alone do not explain which eligible seed candidates were
published. A selected-versus-skipped cross-gluing test takes two curves as
input and is separate from these per-curve self-gluing outputs.

## Genus-three covers and Prym quotients

For each requested nonnegative integer `d`, define

```text
F_d(u) = (u+d)^3 + a(u+d)(u-1)^2 + b(u-1)^3
H_d: v^2 = (t^2-1) F_d(t^2)
D_d: w^2 = u(u-1) F_d(u).
```

When the displayed polynomials are squarefree of degrees eight and five,
respectively, `H_d` has genus three and `D_d` has genus two. The map

```text
x = (t^2+d)/(t^2-1),   y = v/(t^2-1)^2
```

has degree two from `H_d` to `E`. The other involution quotient is `D_d`.
There is a degree-eight isogeny `J(H_d) -> E × J(D_d)`; the genus-two factor
is isogenous to the two-dimensional Prym of the cover. The trait records the
equations and smoothness for every requested `d`. The default range is
`d=0,...,7`; it is a specified model family, not an isomorphism-invariant
property of `E`.

The optional score is the sum of the full `J(H_d)[3]` extension degrees. The
degree-eight isogeny identifies odd-torsion Frobenius modules, so each term is
`lcm(m_E,m_D)`. For a small genus-two quotient, the trait computes its Weil
polynomial exactly and reduces it modulo three. Its factorization gives the
semisimple Frobenius order and a certified upper bound for a possible
unipotent part. If the lower and upper full-cover degrees coincide, that term
is exact. Otherwise its `full_three_torsion_degree` is null and the score is
not reported as exact. Numeric lower and upper bounds are provided when every
cover can be counted. A singular cover or resource limit also leaves the score
null. No point-count-derived score is silently inferred from a characteristic
polynomial with unresolved Jordan blocks.

The existing exact hyperelliptic point counter requires `q² <=
max_point_work` for a genus-two quotient; the default maximum is 2,000,000.
The default field limit is 4,096 elements. These bounds leave all NIST cover
scores uncomputed by this trait. A separate large-field algorithm is needed
to independently verify scores reported elsewhere.

For a small control, `E/F_11: y²=x³-3x+1` and `d=1` give a smooth cover. Direct
counts of `D_1` over `F_11` and `F_121` are 11 and 157, yielding full
3-torsion degrees `m_D=20` and `m_E=8`; the one-cover score is 40.

Background: [Howe, Leprévost, and Poonen](https://math.mit.edu/~poonen/papers/large.pdf)
for level-two gluing; [Kani](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1312.pdf)
for reducibility; and the [eight-cover research record](https://github.com/isogeny-labs/crypto/blob/main/research/nist_cover_separator_20261115/README.md)
for the model family and the reported NIST comparison.
