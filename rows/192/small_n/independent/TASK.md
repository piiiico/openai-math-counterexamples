# Task specification for the independent implementation

This is the specification given to the separate agent that wrote the code in
this directory. It may read `../PROOF.md`, `../certificate.json` and
`../source/`. It must not read `../check.py`, `../test_check.py`,
`../make_certificate.py` or `../output.txt`.

## Goal

Recompute, by routes different from `check.py`, the finite facts (C1), (C2)
and (C3) of `../PROOF.md`, plus an exhaustive table for n <= 5. Use exact
integer or rational arithmetic only. Use C (C11, gcc, no `-march=native`) for
the heavy enumeration. Python 3.13 standard library is fine for light parts.

## T1. Exhaust every Boolean function on n <= 5 variables

For n = 1, ..., 5, scan all 2^(2^n) truth tables (2^32 at n = 5). Compute the
exact integer Walsh spectrum W(S) = 2^n fhat(S), the degree, and
2^n L(f) = sum_i W({i}). Report:

- for each n and each exact degree d: the number of functions and the
  maximum of L, as a reduced fraction;
- for each n: the maximum of L^2/deg over nonconstant f with L > 0, as a
  reduced fraction, and the same maximum restricted to degree >= 2;
- one witness truth table for each of these maxima, in the row-192
  convention: point index t enumerates `itertools.product((-1, 1), repeat=n)`,
  so x_1 is the most significant bit of t and a 1 bit means +1; the mask has
  bit t set iff f(t) = +1;
- the number of functions on 5 variables of degree at most 3, |D(5,3)|.

Before launching the n = 5 scan, time a small slice and extrapolate. The
scan should finish in under 10 minutes of wall time; 12 cores are available.

## T2. D(6,3) explicitly, and A(6,3), A(7,3) without Lemma 7

- Collect D(5,3) from T1, or from a separate enumeration.
- Build D(6,3) explicitly as the pairs of Lemma 6. Check the degree of every
  member by its own 64-point Walsh transform, not through the pairing
  condition. Report |D(6,3)| and A(6,3) = max L over D(6,3).
- Group D(6,3) by its twenty degree-3 coefficients. Compute
  A(7,3) = max over groups of (max (L - E) + max (L + E))/2, where E is the
  mean. This is Lemma 6 applied to 7 variables; do not use Lemma 7.

## T3. Certificates on the full cube, and the assembly

- For every entry (n, d, y, bound) of `../certificate.json`, form
  p(x) = sum_k y_k e_k(x) with e_k(x) = sum over |S| = k of prod_{i in S} x_i,
  evaluated at every point of {-1,1}^n directly from this definition, without
  the Krawtchouk formula. Compute E|s_n - p| exactly and require that it
  equals `bound`. Put B(n,d) = bound for d < n and B(n,n) = M_n = E|s_n|.
- Compute U(n,d) for 1 <= n <= 12 by the recursion in the "Assembly"
  section of `../PROOF.md`, using your own A(7,3) from T2 as X(7,3).
- Report U(n,d) for 2 <= d <= n <= 12. Check U(n,d)^2 <= d for every
  2 <= d <= n <= 11. List the pairs (d, U(12,d)) with U(12,d)^2 > d.

## T4. Canonical results and hash

Build this object and print its SHA-256:

```
{"A63": A(6,3), "A73": A(7,3), "B": [[n,d,B(n,d)], ...],
 "D53": |D(5,3)|, "D63": |D(6,3)|, "R2": [[n, R_n^2], ...],
 "U": [[n,d,U(n,d)], ...], "open12": [[d, U(12,d)], ...]}
```

- `B` and `U` cover 2 <= d <= n <= 12, ordered by n and then d.
- `R2` covers n = 1, ..., 11. R_n^2 is "1" when every U(n,d)^2 <= d for
  2 <= d <= n and the dictator x_n has ratio 1; otherwise report the failure.
- `open12` lists, in increasing d, the d with U(12,d)^2 > d.
- Fractions are strings in lowest terms: "p" when the denominator is 1,
  otherwise "p/q". Counts are JSON integers.
- The bytes hashed are exactly those of Python's
  `json.dumps(obj, sort_keys=True, separators=(",", ":"))`, UTF-8, with no
  trailing newline. Keys therefore appear in the order
  A63, A73, B, D53, D63, R2, U, open12.

## T5. Negative controls

Each control must exit with status 1 and print `RESULT: fails`. Python parts
must also do so under `python3 -O`, so verification logic must not use
`assert`.

- `no-granularity`: skip the floor to the 2^(1-d) grid in the recursion.
- `no-exact-d3`: drop the X(7,3) term.
- `extend-to-n12`: also require U(12,d)^2 <= d for every d.
- `tamper-certificate`: change one y value of the (11,5) entry before
  checking it, so the recomputed value no longer equals `bound`.
- `bucket-key-drop`: in T2, group D(6,3) by only the ten degree-3
  coefficients on the first five variables.

## T6 (optional). Optimality of the certificates

For each entry, exhibit an f : {-1,1}^n -> [-1,1] with fhat(S) = 0 for all
|S| > d and L(f) = bound, using exact rationals (for example a symmetric odd
f found by your own exact LP method). This shows that each bound equals the
optimum of the linear-programming relaxation. It is not needed for
soundness.

## Deliverables in this directory

- source files, and `run.sh`, which builds with gcc and runs everything
  (normal run, then each control with its exit status checked);
- `output.txt`, the deterministic stdout of the normal run (timings go to
  stderr), ending with the canonical SHA-256 and `RESULT: holds`;
- a header comment in each source file saying who wrote it and from what.

Write no other Markdown files. Do not edit files outside this directory.
