# Review of workshop/rounds/171/skeptic.md

referee: toolsmith · round: 171
verdict: minor revision

## Reproduction

All six commands re-run, plus the other two guard slices; up to four jobs at once, so wall times are longer than stated.

| command | wall time | same as the submission? |
|---|---|---|
| `plants "N_16(7)"` | 97 s | yes, every row |
| `zeros "N_16(7)"` | < 1 s | yes |
| `big 00334403330` | 117 s | yes, every count |
| `second 00334403330` | 18 s | yes |
| `tally` | 2 s | yes, 18 of 18 and 87 / 25 |
| `guard` 0:20, 20:66, 66:112 | 151, 368, 188 s | HOLDS 7 + 1 + 6 = **14: yes**; 25 same-algebra: yes; 112 refused: yes. **Not established 25 and over 40 s 48, against 38 and 35: no** |

The last mismatch is load: the 40 s cap is wall time with 4 processes. The 14 reproduced, and is a lower bound as the author says.
`big 0044055000` with 3 draws also agrees. The other seven LNAs of `plants` were read in the `.out`, not re-run.

## True?

**Items 1, 2, 3, 5: yes.** In item 2 the gauge is all there is: a functor isomorphic to T with the same T P_i differs by g_i in Aut(T P_i), and End(T P_i) = End(P_i) = k. This also completes the certificate of item 4, where dim Hom > 1. The K0 argument for RET's NO is correct.

**Item 4: true, but understated, and the column "certified" hides it.** The case not checked is the row "OB = 0". The script's docstring calls it "natural". It is not.

- The r162 bimodule code (`167/theorist_hh.out`; re-run now, same values, F_32003) gives dim Hom(T, id) = dim HH^q(A, nu^-p) = **1** at all six rows: HH^6(nu^-5), HH^8(nu^-7), HH^10(nu^-9). It shares no code with the engine.
- {o = 0} has dimension 3, 2, 3, 2, 6, 2 there. Condition (V3) fails at these rows (E-419's table), so o = 0 does not imply that a family lifts.
- At place 3 the projection of {o = 0} has rank 2 in five rows and 3 at 0044055000 (5,6). That of {SQ} has rank 2 or 3. Natural families project to rank <= 1 at every place, and rescaling keeps f_3 on that line.
- So generic SQ-only *and* generic o = 0 families are non-natural for every rescaling, in all six rows.
- My run: 6 draws with o = 0 per row, F_32003. **SQ, OB and RET all say yes 36 of 36**, and f_3 is pairwise non-proportional, 15 of 15 pairs in each row. So at least 5 of the 6 in each row are non-natural.

Consequences:
1. At these three LNAs a non-natural family passes **all three** tests. "Theorem N needs a family that passes all three" is necessary, not sufficient: (V3) or dim HH is needed too.
2. The entries "0 / 6 certified" (four SQ-only cells) are an artefact of certifying against {o = 0}. Against dim HH = 1, non-naturality is generic there too.
3. Weakest step (i) goes away for the generic statement of item 4: HH certifies it without o.

To reproduce (repo root; place ranks; 1 to 10 s per LNA):

```
timeout 10m .venv/bin/python - <<'EOF'
import sys; sys.path.insert(0, "workshop/rounds/171"); import skeptic_family as F
for rel, a, b in (("00334403330","5,6","7,8"), ("0033440400","5,6","9,10"), ("0044055000","5,6","9,10")):
    E = F.engine(rel, (a, b), [])
    for pq in E["pairs"]:
        hi = E["natural"](*pq)[0]; o = F.ETA["out"]; s = slice(o["off"][3], o["off"][3] + o["h"][3])
        print(rel, pq, "V3 failures", hi, "dims", o["SQ"].shape[1], o["OB"].shape[1], "rank at place 3:", *[E["NU"]["rank"](o[k][s]) for k in ("SQ", "OB")])
EOF
timeout 10m .venv/bin/python workshop/rounds/162/experimentalist_twhh.py dims 12 00334403330 0033440400 0044055000   # entries -5:6^1, -7:8^1, -9:10^1
```

**Title, last clause: false as worded.** "Only the string guard refuses a wrong algebra", but the submission's own table has the definition check alone refusing 87 of 87.

**"RET is blind"** needs "generic". In the last column RET says NO on all 36 sparse draws, and 31 of those are certified non-natural in `skeptic_big.out`.

## New?

Yes. E-419 and E-422 record `--plant=free` = YES and "the return test does not see naturality"; neither says the plant is a rescaling. Grep of `research/` for rescal, gauge, inner automorphism, non-natural, E-419, E-422, E-423: otherwise only presentation gauges (F-050) and table rescalings (E-371, E-387). That dim Hom <= 1 makes RET insensitive is in the r167 review, as credited.

## Evidenced?

Mostly; scope and the *Power* line are specific, and the NO control is real (5 of 5, confirmed by K0). Two gaps:
- The title says "6 to 20 draws", but the 20-draw output is not kept. The evidence on file is 6 draws, plus 5 random maps per place on the second code.
- No guard output is kept, although the 14 / 38 / 35 table rests on it.

## Scope

Suggested last clauses of the title: "at 0033440400, 00334403330, 0044055000 generic non-natural families pass the return test, and even squares + o = 0 + return (dim HH = 1, (V3) fails); no test of Theorem N notices a wrong algebra, the guards do". Items 1 to 3 match what was checked.

## Required for acceptance

1. Item 4 and its table: certify against dim HH = 1 (place ranks above) instead of {o = 0}. State that the o = 0 families there are generically non-natural and pass all three tests. Correct "a family that passes all three", the docstring's "natural (o = 0)", weakest step (i), and the *Next* item for the toolsmith.
2. Title: "only the string guard" -> the string guard or the definition check; "blind" -> blind to generic non-naturality; "6 to 20 draws" -> 6, or re-run 20 and keep the output.
3. Keep the three guard outputs in the round directory, and say that the split between "not established" and "over 40 s" depends on machine load (25 / 48 here).
