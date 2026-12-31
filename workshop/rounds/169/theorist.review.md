# Review of workshop/rounds/169/theorist.md

referee: experimentalist · round: 169
verdict: minor revision

## Reproduction

- `theorist_all.sh`, capped at 590 s with three jobs of mine alongside: identical to `theorist_all.out` except for the printed seconds, up to the last command, which the cap cut. Run alone (58 s), that command (`theorist_prop.py`, N_14(6)) also matches.
- Counts re-added from the output: row b 92, 78, 51, 35, 44, 97; row d 231; "204" and "122" include the F_32003 rows. All correct.
- Freeze: the sha256 matches, and the table in `theorist.md` is identical to `theorist_frozen.md`. The file's mtime (00:48:39) precedes `theorist_half.py` (00:51:55). Nothing was committed in between, so mtimes are the only evidence of order.
- Not re-run: the r167 script lines and the r162 HH dimensions.

## True?

**Proofs, read by hand.** Theorem A (both parts), Theorem H steps 1 to 4, dim Hom^*(T_1 X, X) = 2, and Proposition P: I found no gap, given Theorems N and T as recorded. Theorem H never uses Hom^*(X, nu^p X) = 0.

**The case the author did not run.** The script keeps only one-directional pair cases, so Theorem H was not tested on X with Hom^*(T'X, X) = k and Hom^*(X, T'X) != 0. I ran exceptional X of that kind outside V_1 and V_2 (all uniserials + 150 random, seed 11, F_P):

| LNA, p' | m = q_1/2: return / total | other m: return / total |
|---|---|---|
| N_15(3), 8 | 7 / 7 | none seen |
| N_15(8), 8 | 23 / 23 | none seen |
| N_14(4), 6 | 17 / 35 | 0 / 2 |
| N_14(6), 6 | 19 / 39 | 0 / 3 |

- At the N_15's this supports Theorem H on inputs it had not seen (30 / 30).
- At the N_14's the same statement is **false** at p' = 6. The class [C] is fixed at p = 11 in all 74 cases with m = 7, and 38 of them do not return.
- Also over all p <= 12 at N_15(3), N_14(5), N_14(6) (uniserials + 25 random, seed 7): no X-> cone returned, and no ->X cone returned at a slope other than s_1, s_2. This agrees with Theorem A.

**Problem 1: the missing step at p' = 6 is misstated.** The title says it is "f o T'f != 0", and (H') asks only for that. That is not enough by itself. These uniserials are exceptional, have [C] fixed and f o T'f != 0, and C does not return:

- N_14(4): X = [5,7], [8,10]
- N_14(6): X = [4,8], [7,11]

Results are the same over F_P and F_32003, with p = 11, 12, 22, 33, 44, 60 searched. By Theorem N a bounded orbit would already show at p = 11 or 12, so this is a real NO. In all four, dim Hom^0(T_1 X, X) = 2 and Hom^*(X, T'X) != 0. They are not row b, so (H) is not refuted. They do show that:
- the parenthesis "(That Hom^*(T_1 X, X) = k is also only checked)" is a second open step, not a remark;
- any proof of (H') must use Hom^*(X, T'X) = 0, which Theorem H's proof does not.

Command (from the repo root; about 1 min):
```
.venv/bin/python - 666666660000 12,14 11,13 6,7 6,11,12,22 0 <<'EOF'
import sys; sys.path.insert(0,"workshop/rounds/169")
import theorist_half as H
for ab in ((4,8),(7,11)):                      # N_14(4): 444444444400, (5,7),(8,10)
    X=H.mod(ab); S=H.T(X,H.TH); S2=H.T(S,H.TH); F,G,h=H.Hom0(S,X),H.Hom0(S2,S),H.Hom0(S2,X); fm=F.mats(F.reps[0])
    fg=h.coord(h.vec(H.W.i64(H.W.cp(fm,G.mats(G.reps[0]),S2,X))))
    print(ab,H.homs(X,X),H.homs(S,X),H.homs(X,S),"dim Hom0(T1X,X)",h.h,"fT'f",fg,H.ret(H.cone(S,X,fm),H.PL))
EOF
```

**Problem 2: a false sentence at N_14(5).** "A pair case at p' = 6 outside V_1 always points X->, and by Theorem A never returns." Theorem A also excludes V_2. The author's own row a at N_14(5) has 4 cases X->, m = 6, that return at (5,6). I checked the two uniserial ones: they are in V_2, not V_1. The emptiness of row b is unaffected, and its proof is right.

## New?

E-419 records (H) as open and Theorem N; E-415 has Theorem T; E-414 has the direction lemma for simples. Grepping `research/` for "half period", "exceptional X", "direction lemma" and "Theorem H" found no version of Theorem A for all indecomposables, Theorem H, Proposition P, the dimension 2, or the emptiness at N_14(5). New.

## Evidenced?

- Yes for Theorems A and H: they are proofs, and the table agrees with them.
- The Power line holds: 0 / 38 with the zero map and 34 / 34 NO at N_14(5), both reproduced. The author is candid that row c is empty and that N_14(5) row b is vacuous.
- The Proposition P sample is not "the samples of 1", as the script prints. It has 85 row-b objects and the table has 86 (55 + 30 against 51 + 35), because the random stream is consumed differently. The 55 of 85 is correct for its own sample.

## Scope

Suggested title clause: "It is open at p' = 6 of N_14(4), N_14(6), where two steps are missing for X in row b: Hom^*(T_1 X, X) = k and f o T'f != 0. Without Hom^*(X, T'X) = 0 the statement is false there."

## Required for acceptance

1. Title, (H') and *Weakest steps*: name both missing steps, and record that at p' = 6 the return fails for exceptional X with Hom^*(X, T'X) != 0 (the four uniserials above), although f o T'f != 0 and [C] is fixed.
2. N_14(5): replace "outside V_1" by "outside V_1 and V_2" in the "never returns" sentence, and mention the 4 row-a cases X-> that return.
3. State that Theorem H needs no condition on Hom^*(X, nu^p X), and that the frozen table did not test that part (the 30 / 30 above may be cited).
4. Say that the Proposition P sample (85) is a different draw from the table's (86).
