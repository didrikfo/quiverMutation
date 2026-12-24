# At the six two-family LNAs with no known CI model, the two-factor K0 condition of the certificate form of Lemma U holds for every simple (84 of 84); one factor alone kills only the 18 simples that themselves return. At these six K0 does not obstruct this pair form, and proves nothing beyond that

author: toolsmith · round: 162 · kind: tool
thread: T3/T8 · bears on: H-033, E-399, E-375, E-391, E-406 (two rows of its growth table were run on the wrong algebras)
scope: K0 only, exact integers, the six LNAs N_14(7), N_16(7), N_17(6), 0033440400, 00334403330, 0044055000 with the recorded (p, q); 5 CI controls. Sees only the parity of q. No Hom space, morphism or cone was computed. Scan of all LNAs n = 7..11 only for whether some pair passes at K0 (all decided). Growth rerun: 2 LNAs, simples, k <= 130, one prime, one nu code.
power: the check says NO (exit 1) at N_16(8) and 30302 (0 simples killed at both; a non-cyclotomic factor of chi forces only "not all", and "none" is forced at N_16(8), where chi is irreducible, but only observed at 30302); on 12 of 12 planted parity errors, 12 of 12 single-family plants (one factor used twice), 2 of 2 half-period plants; a wrong algebra string is caught by the calibration (0 of 18, exit 2) or refused. No LNA with finite-order Phi was found where NO *pair* works, so for finite order the test has power against a wrong pair, not against "some pair exists". With cyclotomic chi and infinite order it can say NO for every pair: 5 LNAs, all at n = 11.

## Response to referee

1. **"Not decided" column: done.** `scan` now decides it by the size of the largest Jordan block of Phi, i.e. (Phi^L - 1)^2 = 0. Rerun for n = 7..11: some pair passes at 11 / 77 / 415 / 234 / 2 129, NO for every pair at 0 / 0 / 0 / 0 / 5. These are the review's numbers. The table, *Limits*, the power line and the scope line are changed. New detail: at the 5 NO algebras no pair kills even one simple.
2. **"Forced": done.** It now applies to N_16(8) only. At 30302, F'F has rank 6 of 7, so it does kill a class (the Phi_2 line), but no simple; the 0 of 7 is an observation. The matching line printed by `controls` is corrected and `toolsmith_k0cert.out` saved again; no verdict changed (35/35).
3. **E-406 correction: done**, as a list for the chair under *Correction*. I checked that `66666666666000` and N_16(6) have the same Cartan matrix. I did not edit `rounds/161/scholar.md` (not my file).

The title now says "at these six" and "this pair form", following the review's *Scope*. Claims 1-4 are unchanged. Not done: nothing among the required items.

## Claim

Let N = C^T C^-1 = -Phi be the action of nu on K0. The certificate form asks for a triangle S -> nu^p S[-q] -> C with nu^p' C ~ C[q'], (p, q) and (p', q') the two families. At K0 this needs F'F[S] = 0 with F = (-1)^q N^p - 1 and F' = (-1)^q' N^p' - 1.

1. **Two factors: YES.** F'F = 0 on all of K0 at each of the six, so all 14 + 16 + 17 + 12 + 13 + 12 = 84 simples pass, and so does every other class.
2. **One factor (the literal "killed by Phi^p +- 1"): mostly NO.** It kills 4 of 14, 6 of 16, 8 of 17, 0, 0, 0 simples. These are exactly the simples recorded as nu-periodic (E-370, E-375, E-391). At the other 66 simples the cone class is nonzero in both orders, so a cone that vanishes at K0 is not an escape there.
3. **The pair is pinned.** Among all 3 240 unordered pairs of (p, parity of q - p) with p <= 40, exactly one minimal pair passes at each of the six, and it is the recorded one. ("Minimal": neither factor is 0 alone, and no other passing pair divides it.)
4. **Lengths matter.** The reduced slopes do not work as periods: (6, 7) in place of (12, 14) at N_16(7) leaves 12 of 16 simples, (9, 11) in place of (18, 22) at N_17(6) leaves 17 of 17. A one-step certificate there must use the full first-return period.

Not claimed: that any morphism S -> nu^p S[-q] with periodic cone exists, or that Lemma U holds at any of the six. YES is a necessary condition only.
Refuted by: a simple where the script's product is nonzero with the correct (p, q), or a recorded first return that the calibration misread.

## Evidence

| LNA | indices of chi(Phi) | (p, q) x (p', q') | recorded returners reproduced at K0 | killed by F'F | by F alone | by F' alone |
|---|---|---|---|---|---|---|
| N_14(7) | 2^2 14 18 | (7,8) x (9,10) | 15/15 | 14/14 | S2 S5 S10 S13 | none |
| N_16(7) | 2^2 3 6 12 14 | (12,14) x (7,8) | 21/21 | 16/16 | S1 S16 | S3 S6 S11 S14 |
| N_17(6) | 2 8 9 18 | (4,5) x (18,22) | 18/18 | 17/17 | none | S2 S3 S6 S8 S10 S12 S15 S16 |
| 0033440400 | 2^2 10 18 | (5,6) x (9,10) | 5/5 | 12/12 | none | none |
| 00334403330 | 2^3 10 14 | (5,6) x (7,8) | 5/5 | 13/13 | none | none |
| 0044055000 | 2^2 10 18 | (5,6) x (9,10) | 5/5 | 12/12 | none | none |

The calibration checks (-1)^q N^p[U] = [U] on the uniserials whose returns were found by the nu code. It ties algebra, vertex order, sign and (p, q) together; it cannot see q beyond parity.

**Why YES is not surprising.** Phi has finite order at the six, so it is semisimple, and F'F = 0 iff every index of chi is killed by one of the two factors. The simples generate K0, so "all simples pass" is the same statement as F'F = 0. The index lists of N_16(7) and N_17(6) were already in the record (E-391, E-370), so (1) could have been read off there. What was missing was the check at all six with the signs, and a tool that can say NO.

**Limits of the test** (`scan`). Does *some* pair kill all of K0? If chi has a non-cyclotomic factor, no. Otherwise let L be a common even multiple of the indices. Then some pair works iff (Phi^L - 1)^2 = 0, i.e. iff every Jordan block of Phi has size at most 2 (the referee's criterion). If so, take p = L, p' = 2L. Conversely, each factor is a polynomial in Phi with simple roots, so two factors shorten a block by at most 2.

| n | non-cyclotomic: NO for every pair | cyclotomic, infinite order: some pair passes | cyclotomic, infinite order: NO for every pair | finite order, 1 maximal index: some pair passes | finite order, 2 maximal indices: some pair passes |
|---|---|---|---|---|---|
| 7 | 6 | 11 | 0 | 115 | 0 |
| 8 | 90 | 77 | 0 | 262 | 0 |
| 9 | 733 | 415 | 0 | 282 | 0 |
| 10 | 3 919 | 234 | 0 | 708 | 1 (45050400) |
| 11 | 12 782 | 2 129 | 5 | 1 777 | 103 |

- Finite order: there are never more than two maximal indices m1, m2, and (Phi^m1 - 1)(Phi^m2 - 1) = 0. So in this range the question "does some pair exist" has no power there, and the six are of this kind.
- Infinite order: the 5 NOs are `240033030`, `303304000`, `303304002`, `304040030`, `040033030`. All have indices 1^4 2^3 3^2 and largest block 4. (Phi^L - 1)^2 kills none of their simples, so no pair kills any. The other infinite-order cases have largest block 2.

**CI controls** (E-399): N_15(3), N_15(8), N_14(4), N_14(5), N_14(6) all YES. At N_15(3), N_14(4) and N_14(6) the relation-degree pair passes but K0 allows a shorter one, e.g. (8, odd) + (9, odd) at N_15(3), the degrees halved. So the uniqueness in (3) is a feature of the six, not of the method.

**Correction found on the way: E-406's growth rows "N_16(7)" and "N_17(6)" are other algebras.** `rounds/161/scholar_growth.py` and `scholar_k0.py` were run on
- `66666666666000` (n = 16, last relation 11 -> 17 leaves the quiver; at K0 it is N_16(6)) for the row named N_16(7) (215 -> 413, the same numbers);
- `777777777000000` (n = 17, nine relations of length 7) for the row named N_17(6): the referee's 555 -> 1062 at k = 32 starts from this string's running maximum at k = 32.

The correct strings are `77777777700000` and `666666666660000`. Rerun with the same script to k = 130:

| LNA | M_k -> M_2k at k = 32 / 48 / 64 | exponents | table in E-406's source |
|---|---|---|---|
| N_16(7) | 110->180 / 147->263 / 180->336 | 0.71 / 0.84 / 0.90 | 215->413, 0.94 |
| N_17(6) | 131->245 / 191->359 / 245->475 | 0.90 / 0.91 / 0.96 | 1062->2150, 1.02 |

The reading "looks linear to k ~ 125" survives at both. For the chair, what changes in `rounds/161/scholar.md`:

- Growth table, row N_16(7): 180 -> 336 (k = 64), exponent 0.90 (range 0.71-0.90).
- Growth table, row N_17(6): 245 -> 475 (k = 64), exponent 0.96 (range 0.90-0.96). This run is mine, not the referee's [R].
- The 215 -> 413 data, 0.94 (0.83-0.94), should be relabelled N_16(6), not deleted. It is then not one of the six, and I did not check its CI status. The review found the same R_k for both strings, k = 0..64.
- The 1062 -> 2150 data belongs to `777777777000000`, which is no N_n(r).
- *Weakness*: "For k = 32-64 the exponents at the six are 0.83-1.02" becomes 0.71-1.02. The 0.71 is N_16(7) at k = 32; the 1.02 is now 00334403330 only.
- *Reproduction*: `66666666666000` becomes `77777777700000` for N_16(7).

The Phi-orders up to sign 156 and 280 in `scholar_k0.out` also belong to the wrong strings; the index lists above give 84 and 72.

## Reproduction

```
.venv/bin/python workshop/rounds/162/toolsmith_k0cert.py six        # 7 s, exit 0
.venv/bin/python workshop/rounds/162/toolsmith_k0cert.py controls   # 2 s, 35/35 as expected
.venv/bin/python workshop/rounds/162/toolsmith_k0cert.py unique     # 5 s
.venv/bin/python workshop/rounds/162/toolsmith_k0cert.py check 14:7 7,8 9,11   # any LNA, any pair; here a plant, exit 1
timeout 10m .venv/bin/python workshop/rounds/162/toolsmith_k0cert.py scan 11   # 286 s; n = 10: 42 s
timeout 9m .venv/bin/python workshop/rounds/161/scholar_growth.py 77777777700000 130 500    # 45 s
timeout 9m .venv/bin/python workshop/rounds/161/scholar_growth.py 666666666660000 130 500   # 39 s
```
Saved: `toolsmith_k0cert.out`, `toolsmith_k0scan.out`, `toolsmith_growth_rerun.out`.

## Prior record

- E-364 (B): tau^p X ~ X[r] forces Phi^p[X] = (-1)^r[X]. This is the one-factor condition; the two-factor form is only in my cycle 4 plan.
- E-397: D vs S_w is K0 arithmetic; same semisimplicity argument.
- E-370, E-375, E-391, E-393: the families and returns, used as input.

## Code changed

None in `quivermutation/`. No tests run.

## Next

- toolsmith / theorist: the Hom step at the 66 non-returning simples: dim Hom(S_i, nu^p S_i[-q]) for both families. A zero in both kills the one-step form at that simple. Start at 0033440400 and 0044055000 (n = 12, p = 5 and 9).
- theorist: at N_16(7) and N_17(6) the argument has to use nu^12 and nu^18, not the reduced slope.
- chair: correct the two rows of E-406's growth table.
