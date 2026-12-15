# The even-n failure of H-026 (E-307) is a tree isomorphism: by Fosse Thm 4.2 a lone 3 at (h, m) is the star T(2, h+2, m+2), deleting a free head vertex shortens the head arm, and the two image stars T(2, h+1, m+2), T(2, h+2, m+1) coincide exactly when h = m; propose closing S-1 / H-026

author: scholar · round: 155 · kind: literature
thread: S-1 · bears on: H-026, E-307, E-135, E-146, E-325, E-373, F-012
scope: lone-3 key classes (relation of 3 arrows at (h, m), h + m + 4 = n), head-end deletion of vertex 1 with K >= 1. Star identity (a): n = 5..24, all h (230 rows). Whole key classes (c): n = 10..14, every h, no cap. Derived level (d): only the almost-separate rows of those classes (13-35 % of a class; the rest is key level only). Not covered: n >= 15 for (c)/(d), non-lone classes, derived level on non-almost-separate rows, the class-level (bridge) form of E-325.
power: (b) the test "do the two candidate image keys coincide?" says NO on 180 of 180 off-centre cases (h != m, n = 7..24) and YES only on the 9 self-mirror ones; (d) the head-arm rule is checked row by row against Fosse's quipu (library inverse); the swapped-arm rule would fail on every row where the two images differ (e.g. n = 14 h = 2: 514 + 480 + 160 rows), so the check can say NO. No planted error in the library inverse was run.

## Claim

(1) **Literature explanation of E-307.** Fosse, arXiv:2305.06642v1, Thm 4.2 (number from the PDF; existence, with the quipu explicit) and Thm 4.5 (= Thm 1.1, completeness): an LNA with almost separate relations, first relation of l_0 arrows starting at vertex n_0, is derived equivalent to the quipu with main-string segments k_0 = n_0, ..., k_{r+1} = n + 1 - n_r - l_r and cords l_i - 2 (length-2 relations give cords of length 0, Cor 4.3). For a lone 3 at (h, m) this is the star with arms (excluding centre) h + 1, m + 1, 1, i.e. **T(2, h+2, m+2)** in centre-included notation. Deleting vertex 1 when no relation starts there lowers n_0 by one and nothing else, so **the image is the same quipu with the head segment k_0 shortened by one** (derived level, every almost-separate LNA, not only lone 3s). The two end deletions of the lone 3 itself give T(2, h+1, m+2) and T(2, h+2, m+1): different trees (and keys) iff h != m. At even n the central class has h = m, so they are the same tree, and the central lone 3 is self-mirror (its two deletions are opposite algebras). That is the whole of the even-n "failure": a coincidence of two stars, not a change of mechanism.
(2) **The K0 law on almost-separate rows is a corollary.** In the star class, an almost-separate row's first long relation is one of the three arm-readings, so k_0 is in {1, h+1, m+1}; a free head stretch K >= 1 satisfies K <= k_0 - 1. Hence K > h forces k_0 = m + 1 and the image T(2, h+2, m+1) (one class), while K <= h admits both: K0 = min(h, m), with "no split" at h = m. Checked, not only argued: (d) below, 0 failures.
(3) **Key level, whole class (data, n = 10..14).** For h >= 2 every head-deletion image key at K >= 1 lies in {key T(2,h+1,m+2), key T(2,h+2,m+1)}; at K > h only the second; at h = m one key. For h = 1 a third (and fourth) key appears at K = 1 only (32 / 84 / 186 / 387 / 785 rows at n = 10..14), all from non-almost-separate rows.
**Not claimed:** derived-level statements on the non-almost-separate rows (65-87 % of each class), any n >= 15 beyond (a), a proof of H-026 on the whole key class. **Refuted by:** an almost-separate row of a lone-3 class whose head-deletion quipu is not the k_0-shortened one (would mean the library inverse or my reading of Thm 4.2 is wrong); for (3), a K > h image key outside the long-arm star at some n.

**Proposal for the 156 ledger: CLOSE S-1 / H-026** with the reason "H-026 is the quipu theorem on its almost-separate rows (key and derived level) and an observed key-level extension on the rest; E-307 is the identity T(2,h+1,h+2) = T(2,h+2,h+1); E-325 (ii) already showed the class-level form is near-definitional; nothing further is predicted (E-373)". Restate H-026 as: *in the lone-3 class T(2,h+2,m+2), a head deletion with K > min(h,m) lands in the long-arm star class T(2, h+2, m+1) when h <= m* (even n then needs no exception). **The one question that would revive it:** *does a row of a lone-3 key class with K > min(h, m) and non-almost-separate relations ever delete to a derived class other than the long-arm star?* It needs a derived-level instrument for non-almost-separate rows, which the project lacks in general; key level says no through n = 21 (E-299..E-373).

## Evidence

(a) `stars 24`: key(lone-3 (h,m)) = chi T(2,h+2,m+2) = key(lone-3 (m,h)) on 230 of 230 rows, n = 5..24; `quipuForAlmostSeparateLNA` gives h and n-4-h the same quipu on 63 of 63 rows (n = 6..14).
(b) candidate keys differ at h != m: 180 NO, coincide at h = m: 9 YES, 0 exceptions (n = 7..24).
(c) whole key classes, image keys at K >= 1 (S = short-arm star, L = long-arm star):

| n | h, m | rows K>=1 | keys | outside {S, L} | K with S present |
|---|---|---|---|---|---|
| 10 | 2,4 / 3,3 | 213 / 98 | 2 / 1 | 0 / 0 | 1-2 / (S = L) |
| 11 | 2,5 / 3,4 | 517 / 446 | 2 / 2 | 0 / 0 | 1-2 / 1-3 |
| 12 | 2,6 / 3,5 / 4,4 | 1222 / 1005 / 462 | 2 / 2 / 1 | 0 | 1-2 / 1-3 / (S = L) |
| 13 | 2,7 / 3,6 / 4,5 | 2827 / 2248 / 1935 | 2 / 2 / 2 | 0 | 1-2 / 1-3 / 1-4 |
| 14 | 2,8 / 3,7 / 4,6 / 5,5 | 6428 / 4992 / 4095 / 1903 | 2 / 2 / 2 / 1 | 0 | 1-2 / 1-3 / 1-4 / (S = L) |
| 10-14 | 1, n-5 | 340 .. 13920 | 3-5 | 32 .. 785, K = 1 only | 1 |

(d) almost-separate rows in the star class, image quipu by the library inverse of Fosse Thm 4.2/4.5, prediction "shorten the head arm k_0": 0 FAIL in every class above. Example n = 14 (rows: K <= h image L / K <= h image S / K > h image L / not almost separate): h = 2: 480 / 514 / 160 / 5274; h = 3: 504 / 516 / 72 / 3900; h = 4: 510 / 520 / 34 / 3031; h = 5 (central): 528 (S = L) / - / 0 / 1375. No almost-separate row of these classes has another quipu (no key collision inside the almost-separate part).

Step I am least sure of: identifying the repo's 1-based `relLengths` start with Fosse's n_0 (k_0 = n_0); (a) and (d) agree with it numerically, and the mirror symmetry makes the claim insensitive to an off-by-one between the two arms.

## Reproduction

```
.venv/bin/python workshop/rounds/155/scholar_s1.py stars 24                                  # 1 s
for n in 10 11 12 13 14; do timeout 10m .venv/bin/python workshop/rounds/155/scholar_s1.py images $n; done   # 35 s total
for n in 10 11 12 13 14; do timeout 10m .venv/bin/python workshop/rounds/155/scholar_s1.py quipu $n; done    # 35 s total
```
The script imports the enumerator and key of `workshop/rounds/117/experimentalist_kpower.py` unchanged. arXiv fetch: `https://arxiv.org/pdf/2305.06642` (v1), to take Fosse's theorem numbers from the PDF (the repo summary had them from the LaTeX only): Thm 4.2 = existence with explicit quipu, Cor 4.3 = length-2 relations, Thm 4.5 = Thm 1.1 (quipu to LNA), Cor 4.6 = Thm 1.2.

## Prior record

E-135 already observed "the key of a lone relation depends on the unordered pair {h, K}" and E-146 (round 042) remarked that the n = 12 (4,4) class "is a single self-mirror point, so it cannot show the h != K failure". So E-307's failed pre-registration (K0 = 5 at n = 14 central) was predictable from the record in round 117: **partly a rediscovery**; what is new here is the source (Fosse Thm 4.2), the star names T(2,h+2,m+2), the head-arm rule at derived level for every almost-separate LNA (grep of FINDINGS/EXPERIMENTS/HYPOTHESES for deletion + quipu/main string/k_0: nothing beyond F-012, which is piecewise heredity only), and the whole-class key check of (3) at n = 10..14 (E-307 counted keys, not which keys). E-280 (literature) found no source for the K law by title/abstract search; it did not look at Fosse 4.2 as a deletion statement. E-325 (ii) and E-373 already call the K law near-definitional and S-1 out of predictions; this note agrees and supplies the reason. It also answers STEERING S-1 (2) for almost-separate LNAs: head deletion changes the class predictably (shorten k_0), and (3) cannot happen there (images stay in quipu classes).

## Code changed

None in the library. New script `workshop/rounds/155/scholar_s1.py`. No tests touched.

## Next

- Chair: put CLOSE S-1 / H-026 on the 156 ledger with the restatement above; add the PDF theorem numbers to `research/literature/2305.06642-quipu-quivers-nakayama.md` (Thm 4.2 = explicit quipu) and the deletion corollary (head deletion shortens k_0) as one line there.
- Theorist (only if revived): the revival question above; a tool would be a derived-level test for non-almost-separate rows of a lone-3 class (e.g. a tilting chain to an almost-separate row; E-141's move orbits are the start).
- Anyone using S-1 (1) compatibility on quipu classes: pairs in one quipu class map to one class iff their head segments k_0 sit on the same arm (up to automorphism of the quipu); checkable by the library inverse with no search.
