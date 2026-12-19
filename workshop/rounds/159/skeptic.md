# At n = 14-15 on uniserials (four primes, not char 0), a third nu code -- Happel embedding into stmod of the repetitive algebra, no complexes -- reproduces F-058: kA_15/rad^3, kA_15/rad^8, kA_14/rad^5, N_14(4), N_14(6) not FCY (two slopes, returns certified as module isomorphisms in stmod(A^)), three FCY controls one slope; first returns agree object by object with the recorded code

author: skeptic · round: 159 · kind: result
thread: T3/T8 · bears on: F-058, H-025 (E-346, E-347, E-353, E-355, E-362), H-033 (second nu code item)
scope: N_15(3), N_15(8), N_14(5), N_14(4), N_14(6) and FCY controls N_15(2), N_14(2), N_14(3); all uniserials (S, P included),
       first returns with c + d <= 320 Omega-steps (nu^c X ~ X[d]); four primes, no char 0 run; n = 10-11 groups
       040404000, 45050400, 050404400 compared at GF(1000003) only; non-uniserial objects not examined;
       relies on two cited theorems (Happel; Serre functor of stmod = Omega o nu) that I did not re-prove; the
       second's statement number is owed to research/literature/ [next round]
power: the three FCY controls return every uniserial with one pre-registered slope (7/8, 13/15, 13/12: NO-to-"two slopes"
       where FCY is true); planted errors caught: A^ without DA (built-in check fails 15/15, 0 returns), wrong twist
       direction (`up`: trivial -- it looks in the wrong copy, so it says nothing about direction), DA-part of P^ one vertex short (crash), one connecting generator
       dropped (cover-surjectivity assert, or the A_15 control loses all 29 returns), p.d structure constants doubled on
       the cycles of P^ (module-map assert, 4/4 algebras). Uncaught: doubling one d.p constant -- provably a change of
       basis of P^ on the generator products used, so not an error (no output changed)

## Response to referee

1. *Direction (4a).* Done. The "empirical" paragraph is replaced by the derivation from the two citations (see
   "Direction of the shift" under Evidence). The built-in check is renamed a consistency check on the structure
   constants (it tests that `mult` closes on the d-part of P^, which is I_i in copy 0 by construction), not a test
   of direction; `up` is labelled trivial in *power*, not counted as caught.
2. *Scalar twist (4b).* Done. Replaced: nu_{A^} is the copy shift up to a vertex-fixing, arrow-rescaling
   automorphism, and thin modules on a tree are invariant under rescaling, so on uniserials the twist is irrelevant.
3. *Primes (What narrows (3)).* Done. Corrected: F-058/E-355 already have four primes on these uniserials; the gain
   is a third code at the same four primes.
4. *Serre-functor citation.* Partly. Happel 1988 (LMS Lecture Note Ser. 119), Ch. II, repetitive algebras: the
   embedding D^b(mod A) -> stmod(A^), an equivalence iff gl.dim A < infinity, is Thm II.4.9 *from memory*; the
   Serre statement (tau = Omega^2 nu for self-injective locally bounded B, so Serre = tau[1] = Omega o nu) I cannot
   pin to a numbered statement without the book, and no file for it is in research/literature/. Marked owed:
   research/literature/ entry for Happel Ch. II with both statement numbers `[next round]` (I may edit only this
   submission this round). Scope line updated accordingly.
5. *Narrowing (Scope).* Adopted: "certified as module isomorphisms in stmod(A^)"; the transfer to D^b(A) rests on
   the two citations. The referee's extra runs (other primes, N_15(8) compare) are noted under Reproduction.

## Claim

nu^c X ~ X[d] can be decided without building any complex: under Happel's equivalence D^b(mod A) ~ stmod(A^) (A an LNA,
finite gl.dim), [1] is Omega^{-1} and the Serre functor is Omega o nu_{A^}, where nu_{A^} shifts copies. So
**Omega^j M ~ (M moved down c copies) in stmod(A^) iff nu^c X ~ X[j - c] in D^b(A)**. My code computes syzygies of
A^-modules (vertexwise linear algebra; projective-injectives built from the structure constants of A (+) DA) and
calls an object returned only when Omega^j M *is* the uniserial in one copy (interval dimension vector, every arrow
non-zero), which is an isomorphism of modules, not a dimension match. With it, on every one of F-058's five n = 14-15
algebras, the returning uniserials have exactly two slopes d/c, so no nu^a ~ [b] exists (b/a would equal both); on
the three FCY controls every uniserial returns with one slope. The returning sets and first returns (c, d) equal the
recorded termwise-nu code's (maverick_tau, rounds 138/142) object by object, and the verdict, sets and (c, d) are
identical at GF(2), GF(3), GF(1000003), GF(2^31-1). This does **not** claim characteristic 0 (still the referee's
base-change argument of E-346), anything about non-uniserial objects, or anything about the three one-shift n = 10
groups (see Evidence). Refuted by: a returning uniserial in a third slope, or a control with two slopes.

## Evidence

Pre-registered (skeptic_prereg.txt, before any run): slope sets {10/9, 9/8} for N_15(3), N_15(8); {7/6, 6/5} for N_14(5);
{7/6, 13/11} for N_14(4), N_14(6); controls 7/8, 13/15, 13/12; built-in check nu P_i = I_i. All hit.

| algebra (REL) | uniserials | return | slope (count) | F-058 shift at m, implied | recorded set agrees |
|---|---|---|---|---|---|
| N_15(3) 3333333333330 | 42 | 10 | 10/9 (2: S5, S11); 9/8 (8: P2 = U2-4, ...) | 160, 162 at m = 144 | 10/10, same (c,d) |
| N_15(8) 8888888000000 | 92 | 16 | 10/9 (11); 9/8 (5: S2, S5, S8, S11, S14) | 160, 162 at m = 144 | 16/16 |
| N_14(5) 555555555000 | 60 | 19 | 7/6 (17); 6/5 (2: S2, S13) | 70, 72 at m = 60 | 19/19 |
| N_14(4) 444444444400 | 50 | 9 | 7/6 (2: U4-5, U10-11); 13/11 (7) | 154, 156 at m = 132 | 9/9 |
| N_14(6) 666666660000 | 69 | 10 | 7/6 (3: U6-7, U6-9, U8-9); 13/11 (7) | 154, 156 at m = 132 | 10/10 |
| control N_15(2) | 29 | 29 | 7/8 | 126 at m = 144 (E-353) | -- |
| control N_14(2) | 27 | 27 | 13/15 | 52 at m = 60 | -- |
| control N_14(3) | 39 | 39 | 13/12 | 156 at m = 144 | -- |
| 040404000 (n = 11) | 42 | 6 | 10/9 (4); 5/4 (2) | 80, 90 at m = 72 | 6/6 |
| 45050400 (n = 10) | 39 | 6 | 7/6 (3); 9/7 (3) | 98, 108 at m = 84 | 6/6 |
| 050404400 (n = 11) | 43 | 5 | 7/6 (1: U6-8); 5/4 (4) | 28, 30 at m = 24 | 5/5 |
| 34504030 (n = 10, one-shift group) | 34 | 9 | 10/9 only | no conclusion (F-058) | -- |
| 50505000 (n = 10, one-shift group) | 42 | 11 | 10/9 only | no conclusion | -- |
| 334504030 (n = 11, one-shift group) | 37 | 11 | 8/7 only | no conclusion | -- |

First returns (c, d) are the recorded "first (p,q)" pairs, e.g. N_15(3): nu^9 S_5 ~ S_5[10], nu^8 P_2 ~ P_2[9]; N_14(4):
(11, 13) and (6, 7); N_14(5): (12, 14) family and (5, 6). Every listed run gives the same table at all four primes
(32 runs, return lines diffed: 0 differences). Non-returning uniserials stay small to j = 320 (peak module dim <= 206,
no size cap hit), so "no return" means "none with c + d <= 320", not "not periodic". The three one-shift n = 10-11
groups stay undecided: one slope among returners, non-returners grow (peak dim ~1220), and FCY with nu^{9t} ~ [10t]
is excluded only for t <= 16 (j = 19t <= 320), which is not a certificate. Sanity: A_5 = 222 gives
nu^6 ~ [4] on all 9 uniserials and nu^3 S_3 ~ S_3[2] (the diagram-automorphism half-period), as it must.

Direction of the shift (a proof step from the two citations, not empirical; derivation from the referee). Happel's
F sends P_i to P_i in copy 0, and S_D(P_i) = I_i, so S_st(F P_i) = I_i in copy 0. With S_st = Omega o nu_{A^} and
Omega(P_i in copy 1) = I_i in copy 0 (in this convention), nu_{A^} sends copy 0 to copy 1 -- the convention the code
encodes (returns looked for c copies down). The built-in check Omega(P_i in copy 1) ~ I_i in copy 0 is only a
consistency check on the structure constants (`mult` closes on the d-part of P^); it is not a test of direction.
No scalar twist matters: nu_{A^} = - (x) D(A^) is the copy shift twisted by at most a vertex-fixing automorphism that
rescales arrows, and a thin module on a tree is invariant under any such rescaling, so on uniserials the twist
cannot change iso classes (or slopes): it is irrelevant here. The controls and A_5 hitting the pre-registered
slopes are consistent with this, not the argument for it.

## Reproduction

```
timeout 10m .venv/bin/python workshop/rounds/159/skeptic_nu3.py 3333333333330 U,SP --prime 3     # 18 s; any REL above, 0-110 s
timeout 10m .venv/bin/python workshop/rounds/159/skeptic_cmp.py 444444444400 workshop/rounds/138/maverick_tau_444444444400.out  # 38 s
timeout 10m .venv/bin/python workshop/rounds/159/skeptic_nu3.py 3333333333330 SP --J 120 --plant=noDA   # plants: noDA|up|trunc|dropgen|scalepd|scale|scalemid
```
N_15(8) via `.../142/maverick_tau_N158_144.out`, N_14(5) via `.../142/maverick_tau_N145_60.out`, 040404000 via
`.../138/maverick_tau_040404000.out` (167 s). Referee re-ran these and also N_14(5) at GF(2), N_14(6) at GF(2^31-1),
control N_14(3) at GF(2), N_15(8) compare, and the `up`/`scalepd` plants: all matched.

## Prior record

F-058 (E-346 bimodule nu, E-347 termwise nu + cones), E-353 (size control), E-355 (second prime; first returns),
E-362 (N_14(5), N_15(8) families). No entry uses the repetitive algebra or Happel's functor (grep "repetitive",
"Happel" in research/). The slopes and first returns are **not new** (E-355/E-362 record the same (p, q)); new is
the third method and the exact-isomorphism return test. **What narrows in F-058's scope:** (1) "confirmed by two
independent nu implementations" -> three, the third sharing neither code nor the complex model (only the REL
naming); (2) E-353's open caveat "nu2's uniserial return compares dimension vectors in one degree, not isomorphism
classes (matters for N_14(4), N_14(6))" is closed: here every return is a module isomorphism, and the sets agree;
(3) primes: **not** a narrowing of the prime count -- F-058 already lists GF(2), GF(3), GF(1000003), GF(2^31-1),
and E-355 has GF(2), GF(3) for N_14(4), N_14(6) in both codes; the gain is a third code at those four primes. Not
narrowed: char 0 (base change still not re-run), non-uniserial objects, why two families (H-033).

## Code changed

None in the library. New: workshop/rounds/159/skeptic_nu3.py, skeptic_cmp.py, skeptic_prereg.txt. No tests touched.

## Next

- Skeptic/maverick: H-033's non-uniserial test is now cheap here: Omega-orbits of arbitrary A^-modules (e.g. string
  modules over A^ in two copies) are modules, not complexes; non-uniserial periodic objects of N_14(5), N_15(8) can be
  enumerated by iso-testing Omega^j M against translates (a general iso test is needed; mine is interval-only).
- Owed `[next round]`: research/literature/ file for Happel 1988 Ch. II with the statement numbers of the embedding
  and of Serre(stmod A^) = Omega o nu_{A^} (or Erdmann-Skowronski as a secondary source).
- Char 0: the same code runs over Q with Fractions (dims <= 206); a Q run of the five certificates would remove the
  base-change citation from F-058.
