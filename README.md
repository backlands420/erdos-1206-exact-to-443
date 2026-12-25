# Erdős #1206: the largest Sidon subset of the first N cubes, exactly, for N ≤ 445

Erdős asked whether {1³, 2³, …, N³} contains a Sidon set of size ≫ N. Let a(N) be the largest size of an
A ⊆ {1,…,N} such that all sums a³ + b³ (a ≤ b in A) are different (OEIS A401479).

**Result (computation, finite N only).** a(N) for every N ≤ 445, with exact integer certificates. New are the 45 values

    N = 401…445:  323, 324, 325, 326, 326, 327, 328, 328, 329, 329, 330, 331, 332, 332, 333, 334, 334, 335, 336, 337, 338, 339, 340, 341, 341, 341, 342, 343, 343, 343, 344, 345, 346, 347, 348, 349, 350, 350, 351, 351, 352, 353, 354, 354, 355

For example a(401) = 323 and a(445) = 355, a density of 0.7978. The question for N → ∞ is not touched.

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

* **τ(N) ≤ t:** explicit sets D (`table.json`, 91 sets).
* **τ(N) ≥ t:** one certificate for each of the 90 jumps of τ (above 400: N = 401, 405, 408, 410, 414, 417, 425, 426, 429, 430, 438, 440, 444). The certificates for N = 440 and 444 are the largest (38,287 and 41,069 branching nodes, about one hour of search each); the values between jumps follow from monotonicity and the explicit sets.

At a jump suppose |D| ≤ K = τ(N−1). Then N ∉ D, since otherwise D∖{N} would do for N−1 with K−1 elements. We combine:
(1) the quadruple inequalities; (2) *prefix rows* Σ_{j≤M} x_{kj} ≥ τ(M) for kM ≤ N, M < N, valid because k times a
quadruple is a quadruple; (3) half-sums of earlier rows with coefficients and right side rounded up. A branching tree on
"v in D / v not in D" ends in leaves where non-negative integer weights on these rows give |D| > K. The search uses floating
point (HiGHS); the certificates and the checker use integers only.

## Check

**First join the N = 440 and N = 444 certificates.** They are 17.4 MB and 19.0 MB compressed, so each is stored in two pieces;
join them once after cloning (their SHA-256 are the `certs/c440.json.gz` and `certs/c444.json.gz` lines of `SHA256SUMS`):

    cat certs/c440.json.gz.part1 certs/c440.json.gz.part2 > certs/c440.json.gz
    cat certs/c444.json.gz.part1 certs/c444.json.gz.part2 > certs/c444.json.gz


    python3 check.py            # standard library, everything, a minute or two
    python3 check.py 401 425    # selected jumps

The statement of what is checked is at the top of `check.py`.

## Independent check (`independent/`)

A separate Claude instance received only the claim and the certificate format. It went through the argument
step by step, wrote its own checker (`checker.py`, same format, integers only), which accepts all 90 certificates (output: "tau proven unconditionally for N = 1..445"); for the new certificates at N = 440 and 444 the reviewer's checker was re-run by us, with one change: its quadruple enumeration had a fixed limit of 443, now raised to the table size (line 13), and
tested that corrupted certificates are rejected. It also solved the plain integer programme without prefix rows
(HiGHS, floating point) for N = 200, 300, 345, 410, 425, 426, 429, 430 and 438, with the same values.

## Files

`table.json` (τ and the sets D), `certs/` (certificates), `check.py`, `independent/`, `src/` (search programs; they run
from inside `src/` and need highspy and numpy).

## Authorship

Claude Opus (Anthropic) wrote the search, the certificates, the checker and this text; a separate Claude instance did
the review. No human mathematician has checked it. Submitted by backlands420.

Note on the repository name: it was first published for N ≤ 443 and then updated in place to N ≤ 445 before any submission.

## Second session (independent recheck, 25 Dec 2026)

A separate session, on another machine, unpacked the package, checked every file against `SHA256SUMS` (100 of 100), and ran
both checkers on it: `python3 check.py` ends with "all lower bounds verified ; nodes 287186" (N = 444: 41,069 nodes, 158 cuts),
and `python3 independent/checker.py .` ends with "accepted 90 rejected [] missing []" and "tau proven unconditionally for N = 1..445".
Compared with the N ≤ 443 version: every certificate and program is byte-identical except the new `certs/c444.json.gz` and
line 13 of `independent/checker.py` (enumeration limit raised to the table size); the τ table agrees for N ≤ 443, and the 45 values
listed above equal N − τ(N) from `table.json`. The two-piece splits were made in this session; joined, each is byte-identical to the original.
