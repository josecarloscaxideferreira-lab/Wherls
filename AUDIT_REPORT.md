# Audit report: length-6 cyclic words, exceptional-prime support (and extension to L = 4, 5, 7)

Environment: fresh clone of New-Working-Bench (byte-identical to the working files); Python + sympy + scipy only.
Reproduce: `python verify_all.py; python verify_every_word.py; python verify_lower_bounds.py; python verify_stageC2.py; python verify_stageC3.py; python verify_pairs.py; python verify_census.py`

## 1. Verified from stored exact data (no solver in the verification path)
| Claim | Verifier |
|---|---|
| 4096 words = 4049 LP-feasible (exact primal-dual certificates, <=2 positive penalties) + 47 LP-infeasible (exact Farkas) | verify_every_word.py |
| exact s_min for all 4049 feasible words: 3027 / 950 / 72 | verify_lower_bounds.py |
| 700 rotation classes = 689 feasible + 11 infeasible (4 locally coverable, 7 locally infeasible; 47 words) | verify_census.py |
| census: s_min classes 511 / 163 / 15; gap histogram 674 / 7 (1/2) / 3 (1) / 4 (3/2) / 1 (2) | verify_census.py |
| all 15 s_min=2 classes: every one of the 16 supports of size <=2 (all five exceptional primes) is either an exact optimal dual or strictly below q_LP; unique attaining pair; distribution {7,11}x5 {7,13}x5 {11,13}x4 {13,37}x1 | verify_pairs.py |
| 21 period-three classes: strict complementarity, face dimensions, witnesses, integer lower bounds | verify_stageC3.py |

Additional exact results (verify_wheels.py, standalone, definition-only): all 689 explicit wheels verify; for 681 of the 689 classes q_DP is certified EXACTLY by (exact LP certificate: q_DP >= ceil(q_LP)) + (verified wheel: q_DP <= #primes), with no DP, solver or search. The remaining 8 classes (113113, 119119, 173173, 177177, 179179, 193193, 379379, 799799) have q_DP > ceil(q_LP); their lower bounds are the Stage C arguments (exact dual budget test + short cores / parity / branch coverage; DP and MILP agree).
Structural sanity check (structural_stats.py): the proven bound s_min <= #non-dominated exceptional primes has 0 violations at L=4,5,6,7.

## 2. Model/mask-universe audit
* exceptional masks = direct residue enumeration: 0 mismatches, all words, L = 4,5,6,7
* ordinary masks = direct recurrence simulation: complete for all primes 7 <= p < 300000 and every generated mask reproduced (L=4,5,6,7; L=7: 577,856 masks, largest prime ~5e7); primes above the bound: p | N_{i,e} algebra + factorization completeness (every N_{i,e} = product of listed prime powers, all factors prime): L=4,5,6,7, 0 failures
* mask systems rotation-equivariant (prime-labelled, hence capacity-preserving): 0 mismatches, L=4,5,6,7
* explicit integer wheels (modulus + CRT x0) verified from the DEFINITION for all 689 classes (no mask data): endpoint condition, selected endings never intercepted, rejected endings intercepted; wheel size = q_DP
* q_DP: exhaustive DP == MILP on all 689 classes; DFS agrees on the 21 period-three classes
* bug found and fixed in my own checker (p=7 ordinary for L != 6); L=6 unaffected (7 | R_6)

## 3. Extension to other lengths (same pipeline; exact LP/s_min certificates; q_DP by DP for L<=5, MILP for L=7 with every wheel verified)
| L | words | classes | locally infeasible (words) | LP-infeasible, locally coverable (words) | feasible (words) | max s_min | integrality gaps |
|---|---|---|---|---|---|---|---|
| 4 | 256 | 70 | 16 | 5 | 235 | 1 | none |
| 5 | 1024 | 208 | 10 | 3 | 1011 | 1 | none |
| 6 | 4096 | 700 | 42 | 5 | 4049 | 2 | 15 of 689 classes |
| 7 | 16384 | 2344 | 35 | 3 | 16346 | 0 | 1 class (3377937: q_LP 35/2, q_DP 18) |
The L=4 classification reproduces the earlier independent result (16 / 5 / 235).

## 4. Corrections to the two status documents
* q_LP = Q(all five exceptional primes), not "Q(empty ...)".
* 113113: minimum pair is {11,13} (Q({7,11}) = 20/3 < 7).
* Document tables of branch-wise MAX coverage for 193193 / 379379 reproduce; the quoted COUNTS of optimal selections (84, 44, 204, 128) do not (immaterial to any bound).

## 5. Still open / limits
* The problem definition itself (alphabet {1,3,7,9}; primes 2,5 excluded; 3 and other exceptional primes handled mod p) is taken as given. L=4 agreement with the earlier framework supports consistency, not independence.
* q_DP lower bounds for the 689 classes rest on exhaustive DP (cross-checked by MILP; DFS only on 21 classes); there is no short certificate. Short human proofs exist for 7 of the 8 beyond-ceiling classes; 379379 at N=8 is a finite branch computation (max core coverage 13 < 14).
* L=7 integer optima: solver-reported (DP cross-check on 16 classes incl. the gap class); wheels (upper bounds) exact.
* Structural statements are observations on the classes tested, not theorems. CORRECTION (supersedes an earlier version of this line): "s_min = 0 implies q_DP = q_LP" is FALSE (L=7, class 3377937: s_min=0, q_LP = 35/2, q_DP = 18). What holds in every class tested is  s_min = 0  =>  eps := q_DP - ceil(q_LP) = 0  (57 + 200 + 511 + 2336 classes at L=4,5,6,7). eps > 0 occurs only at L=6 (8 classes, all period-three, all with s_min >= 1); s_min = 2 occurs only at L=6.
