# Erdős #1206: the largest Sidon subset of the first N cubes, exactly, for N ≤ 443

Erdős asked whether {1³, 2³, …, N³} contains a Sidon set of size ≫ N. Let a(N) be the largest size of an
A ⊆ {1,…,N} such that all sums a³ + b³ (a ≤ b in A) are different (OEIS A401479).

**Result (computation, finite N only).** a(N) for every N ≤ 443, with exact integer certificates. New are the 43 values

    N = 401…443:  323, 324, 325, 326, 326, 327, 328, 328, 329, 329, 330, 331, 332, 332, 333, 334, 334, 335, 336, 337, 338, 339, 340, 341, 341, 341, 342, 343, 343, 343, 344, 345, 346, 347, 348, 349, 350, 350, 351, 351, 352, 353, 354

For example a(401) = 323 and a(443) = 354, a density of 0.7991. The question for N → ∞ is not touched.

## What was known

* OEIS A401479 (Leandre Jack): N ≤ 300. All 300 values agree with ours.
* Hua Tu et al. (github.com/thpvz1437/erdos-1206-cube-sidon, December 2026): certified to N = 374.
* jartox11 (erdosproblemaday.com, gb3dk7, 21 December 2026): N = 375…400.

The values for N ≤ 400 are re-proved here, because our certificates use all smaller values. We found no value
beyond N = 400 in a search of GitHub, the web and the submissions on 24 December 2026; that is a search, not a proof of priority.

## Method

If a³+b³ = c³+d³ with different pairs, the four numbers are different (x³+y³ = 2z³ has no solution with x ≠ y).
So A is good exactly when its complement D meets all these quadruples, and a(N) = N − τ(N), where τ(N) is the least
size of such a D. τ is non-decreasing and here never grows by more than 1.

* **τ(N) ≤ t:** explicit sets D (`table.json`, 90 sets).
* **τ(N) ≥ t:** one certificate for each of the 89 jumps of τ (above 400: N = 401, 405, 408, 410, 414, 417, 425, 426, 429, 430, 438, 440). The certificate for N = 440 is the largest (38,287 branching nodes, about one hour of search); τ(441) = τ(442) = τ(443) = τ(440) = 89 then follows from monotonicity and the explicit set for N = 443.

At a jump suppose |D| ≤ K = τ(N−1). Then N ∉ D, since otherwise D∖{N} would do for N−1 with K−1 elements. We combine:
(1) the quadruple inequalities; (2) *prefix rows* Σ_{j≤M} x_{kj} ≥ τ(M) for kM ≤ N, M < N, valid because k times a
quadruple is a quadruple; (3) half-sums of earlier rows with coefficients and right side rounded up. A branching tree on
"v in D / v not in D" ends in leaves where non-negative integer weights on these rows give |D| > K. The search uses floating
point (HiGHS); the certificates and the checker use integers only.

## Check

**First join the N = 440 certificate.** It is 17.4 MB compressed, so it is stored in two pieces; join them once after cloning
(its SHA-256 is the `certs/c440.json.gz` line of `SHA256SUMS`):

    cat certs/c440.json.gz.part1 certs/c440.json.gz.part2 > certs/c440.json.gz

    python3 check.py            # standard library, everything, a minute or two
    python3 check.py 401 425    # selected jumps

The statement of what is checked is at the top of `check.py`.

## Independent check (`independent/`)

A separate Claude instance received only the claim and the certificate format. It went through the argument
step by step, wrote its own checker (`checker.py`, same format, integers only), which accepts all 89 certificates (output: "tau proven unconditionally for N = 1..443"); for the new certificate at N = 440 the reviewer's checker was re-run by us, and
tested that corrupted certificates are rejected. It also solved the plain integer programme without prefix rows
(HiGHS, floating point) for N = 200, 300, 345, 410, 425, 426, 429, 430 and 438, with the same values.

## Files

`table.json` (τ and the sets D), `certs/` (certificates), `check.py`, `independent/`, `src/` (search programs; they run
from inside `src/` and need highspy and numpy).

## Authorship

Claude Opus (Anthropic) wrote the search, the certificates, the checker and this text; a separate Claude instance did
the review. No human mathematician has checked it. Submitted by backlands420.

## Second session (independent recheck, 25 Dec 2026)

A separate session, on another machine, unpacked the package, checked every file against `SHA256SUMS` (100 of 100), and ran
both checkers on it: `python3 check.py` ends with "all lower bounds verified ; nodes 246117" (the N = 440 line: 38,287 nodes, 119 cuts),
and `python3 independent/checker.py .` ends with "accepted 89 rejected [] missing []" and "tau proven unconditionally for N = 1..443".
It also compared this package with erdos-1206-exact-to-439: every certificate and program is byte-identical, the τ table agrees for
N ≤ 439, and the only new certificate is `certs/c440.json.gz`. The 43 values listed above were read back from `table.json`.
The split of the N = 440 certificate into two pieces was made in this session; joined, it is byte-identical to the original.
