# Results summary (what is proved, what is verified, what is only observed)

All numbers below are regenerated from the stored census/certificate files. Companion: AUDIT_REPORT.md (full log, every correction).

## 0. Setting
Cyclic words d of length L over {1,3,7,9}; events (i,e) = rejected endings (3L of them); for each prime p a *mask* is the set of events intercepted by one admissible residue class (primes p>5 with p∤R=10^L-1 give one mask each; primes dividing R, the "exceptional" primes, give one mask per admissible residue, and at most one mask per prime may be used). q_LP = optimum of the covering LP with one-mask-per-exceptional-prime capacities; q_DP = minimum integer cover = size of a smallest "wheel"; s_min = smallest number of exceptional primes whose capacity constraints are needed to attain q_LP; eps = q_DP - ceil(q_LP). The problem definition itself (alphabet, excluded primes 2 and 5, exceptional primes handled mod p) is taken as given; the only external check is that the L=4 classification (16 locally infeasible / 5 LP-infeasible / 235 feasible words of 256) agrees with an earlier independent analysis.

## 1. Proved (short arguments)
1. Gap identity (weak-duality algebra): for a primal-feasible y and dual-feasible (w,lambda), primal value - dual value = sum_M y_M*slack_M + sum_e w_e*(cov_e - 1) + sum_p lambda_p*(1 - c_p), every term >= 0. Consequently a cover with N masks only uses masks of slack <= N - q_LP in every optimal dual and covers every event with w_e > N - q_LP exactly once.
2. q_DP >= ceil(q_LP); a verified wheel with ceil(q_LP) primes therefore proves q_DP = ceil(q_LP) with no search.
3. Two masks of the same exceptional prime are disjoint (each event has a single residue A_i + e*10^i mod p). Hence within-prime dominance pruning never removes anything.
4. s_min <= number of exceptional primes with a non-dominated mask (a mask contained in an ordinary mask needs no penalty). Checked on all censuses L=4..9 (0 violations).

## 2. Exhaustive censuses (exact LP certificates; wheels verified from the definition)
| L | classes | feasible classes | words: feasible / locally infeasible / LP-infeasible-coverable | s_min over feasible classes | classes with eps>0 | classes with q_DP>q_LP | LP-feasible but integer-infeasible |
|---|---|---|---|---|---|---|---|
| 4 | 70 | 62 | 235 / 16 / 5 | 0:57 1:5 | 0 | 0 | 0 |
| 5 | 208 | 203 | 1011 / 10 / 3 | 0:200 1:3 | 0 | 0 | 0 |
| 6 | 700 | 689 | 4049 / 42 / 5 | 0:511 1:163 2:15 | 8 | 15 | 0 |
| 7 | 2344 | 2336 | 16346 / 35 / 3 | 0:2336 | 0 | 1 | 0 |
| 8 | 8230 | 8223 | 65487 / 40 / 9 | 0:7461 1:754 2:7 3:1 | 0 | 17 | 0 |
| 9 | 29144 | 29135 | 262087 / 54 / 3 | 0:28324 1:811 | 0 | 25 | 0 |
| 10 | 104968 | 104950 | 1048432 / 130 / 14 | 0:94097 1:10644 2:207 3:2 | 51 | 344 | 1 (9999999999) |
Samples only (not censuses): L=12 (700 half-periodic + 3489 random of 1,398,500 classes): 11 classes with eps>0, 3 integer-infeasible (1^12, 7^12, 9^12).
Storage note: for L=6 every certificate is stored (all_certificates.json, lower_bound_certificates.json, explicit_wheels.json, verified by verify_*.py). For L=4,5,7,8,9,10 the LP certificates, s_min lower bounds and wheels were verified inside the generating script (census_general.py), and only the census summaries and the gap-class certificates are stored.

## 3. Computer-assisted proofs with solver-free verifiers
* For 681 of 689 L=6 classes q_DP = ceil(q_LP) is certified by (exact LP dual) + (verified wheel). The same holds for every class at L=4,5,7,8,9.
* For all 70 known gap classes (L=6: 8, L=10: 51, L=12 sample: 11) q_DP is certified exactly by one of: zero-half Chvatal-Gomory cuts; a Farkas multiplier after cuts (exact-once system LP-infeasible); case analysis on the masks of the capacity-binding primes with an exact LP dual (or Farkas) per branch; plus a verified wheel; each level ceil(q_LP) .. q_DP-1 has its own certificate (verify_cg_certs.py, verify_second_level.py, verify_all_gap_classes.py). Level-N certificates exclude covers with exactly N masks.
* What the verifiers do NOT do: re-derive the gap identity (item 1.1) or the model definition.

## 4. Observations (empirical; several earlier ones were FALSIFIED and are listed)
Still standing: eps>0 occurs at L=6, 10, 12 (samples) and nowhere at L=4,5,7,8,9; all 51 L=10 gap classes have s_min = 1 with support {11}, and all 56 failing levels have minimal-core capacity set exactly {11}; L=12 gap classes involve other primes ({7,13}, {7,11,13}, {13,37,101}); doubled words (ww) of the L=6 gap classes are gap classes at L=12 with the same q_LP and q_DP.
New (L=14, tested out of sample, prediction fixed in advance): among half-periodic words (d_i = d_{i+L/2}) the share of LP-feasible classes with eps>0 is high when L/2 is odd (L=6: 8/21, L=10: 49/204, L=14: 803/2337 = 34%) and low when L/2 is even (L=4: 0/6, L=8: 0/69, L=12: 9/700, mostly doubled L=6 words); all 803 L=14 gap classes have s_min = 1; L=18 (random sample of 297 half-periodic classes): 258 (87%) have eps>0, eps up to 7, s_min up to 4; a sample of 2,600 random non-half-periodic L=14 classes contains no gap class (95% upper bound about 0.12%). L=14 values rest on MILP (wheels exact); 39 of 40 randomly sampled eps=1 classes were also certified exactly by solver-free cut proofs.
Falsified (do not use): "s_min = 0 => q_DP = q_LP" (L=7: 3377937); "s_min = 0 => eps = 0" (L=12: 191919191919); "eps>0 only at L=6"; "s_min<=2 always" (L=8: 11111111 has s_min=3); "gaps only in half-periodic words" (L=10: 1173333997, 1193119917; L=12: 177777793193); "gaps exactly when L/2 is odd" (only the frequency form above survives); the L=6 feature rule (<=11 ordinary masks and >=4 large exceptional masks); "no LP-feasible class is integer-infeasible" (false from L=10).

## 5. Open
Why gaps occur at L=6, 10, 12 and not at 4,5,7,8,9; why prime 11 binds at L=10; a census at L>=11; independent review of the model and verifiers; a conceptual (not case-based) proof of the cut/branching certificates' existence.
