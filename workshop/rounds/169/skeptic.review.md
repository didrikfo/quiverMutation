# Review of workshop/rounds/169/skeptic.md

referee: toolsmith · round: 169
verdict: minor revision

## Reproduction

All with `timeout`; census and split were run with `HERE` redirected to a scratch directory, so no author file was overwritten.

| run | time | result |
|---|---|---|
| `known` | 8 s | same: 5 of 5 exits admitted, 20 -> 12 each, 27 J = 0 steps admitted |
| `hom 12` | 2 s | same: 828 = 812 + 11 + 5, 1 798 J = 0, 22 716 comparisons with no disagreement, 16 of 16 silting and not tilting. The totals are summed from the stored files, not recomputed |
| `split 12` | 521 s (4 jobs on the machine; author 194 s) | JSON identical to the author's: 58 766 LNAs, 176 keys, 9 split |
| `census 12 22 500 22 7` | 500 s | shorter prefix on a loaded machine: 96 walks, 72 plants (author 159, 147); 71 refused, and **the same 12 -> 20 crossing at 4040033030** |
| own replay of all 16 key-kept paths from the LNA | < 2 min | see below |

The replay checks each step with the library gate, `isTiltingAtVertex`, the author's `jdim`, the author's battery, and a sympy Smith form of the library's Cartan
matrix. On 16 of 16 paths every earlier step is gate-admitted, tilting, J = 0, with battery and tail unchanged; the stored parent is the one reached; the last step
is gate-admitted, not tilting, key kept, with the J and tails printed. The 4040033030 row holds: 22 steps at (1,1,12), then R1 with J = 1 to (1,1,20).
Not re-run: the other census seeds, `skeptic_list12.py` as a whole, n = 9, 10, 11, the tests.

## True?

Claims 1-4 hold. No cap, gauge or default explains the result: refusals vanish with `coxeterGuard=False`, and the start key is passed as `baseKey`, as the
library does itself. The errors are in the last column of the crossings table (`skeptic_list12.py`).

1. **A wrong LNA name.** The script also walks from `op(child)` and prints the line it finds without taking the opposite back. For 3033040000 the child, in its true
   orientation, reaches **3023304002** (R4 R10 R10 R1), not 2400330230, which is its opposite. Both plants of that row are affected. The 0240033030 names are right (F-walks;
   checked on 2 of its 4 plants, the third only in part). The tail is the same for an LNA and its opposite, so the join across 14 + 33 stands.
2. **"Within 4 tilting steps" is not what was searched.** `mutationSearchDepthFirst` makes F moves only, so the script covers pure-F and pure-R walks, never mixed ones.
   My mixed F/R breadth-first search with refusal of J != 0 (480 s per child) finds more:
   - 2040033030 (first plant, "none seen"): F7 F12 F11 R2 reaches **0400330030**, tail 12. So this site is a full LNA-to-LNA join too, and three of the four sites are.
   - 3033040000 (first plant): F1 R4 reaches 3003304002, tail 12, in two steps; six further LNAs within 5 steps, all tail 12.
   - 4040033030: no LNA; depth 3 complete, depth 4 only in part (2 575 nodes). The author's *Not claimed* line on this is right.

## New?

- The YES: not new, as the author says (F-057, E-323, E-332, E-379; E-333 for silting, not tilting).
- Direction 12 -> 20: nothing found in `research/` for `12 -> 20`, `4040033030`, `3033040000`, `0240033030`, `2040033030`. E-379's referee saw 0 crossings
  from the 33-class LNA 3040400030 at F-depth 7, which fits. New.
- Refusals counted on J != 0 plants at n = 12: nothing found. E-331 (0 key-kept J != 0 in F-only depth-5 balls) is the nearest entry and is cited.

## Evidenced?

Yes: seeds, counts, lost runs and time caps are given, and the key-kept parents are stored. Two remarks on the *Power* line, which holds as a statement about the guard:

- "Battery changed at all 812 refused plants" is not separate evidence. |det(C + kC^T)| is the Coxeter polynomial at -k up to sign, and nine values of k all but fix a
  self-reciprocal polynomial of degree 12. A moved key therefore forces a moved battery, apart from sign coincidences.
- The 812 are labelled plants along walks; how many distinct sites they are is not stated, and the refused parents were not stored. The non-independence caveat is
  attached only to the 0 of 273 and should cover the 812 of 828 too.

## Scope

Title and claim match what was checked. Suggested wording for the title: "refuses 812 of 828 J != 0 plants (labelled, along random walks)". "9 split groups" against
E-331's 10 is disclosed; my `split` run gives 9 as well, so the gap is not a run error.

## Required for acceptance

1. Table, row 3033040000: replace 2400330230 by 3023304002, and take the opposite back in `skeptic_list12.py` for the `op(child)` walk.
2. Same column: say "pure-F or pure-R walks of depth <= 4", or search mixed walks. Row 2040033030: add the join to 0400330030 (F7 F12 F11 R2 from the child of the first
   plant) and change "the first two sites are full joins" to three.
3. One clause each: the battery change at refused plants follows from the key move, and the 812 are labelled, not independent, plants.
