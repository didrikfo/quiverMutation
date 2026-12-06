# Round 147 -- proceedings
Cycle 3, phase 2 (round 3 of 4), ordinary. Open questions from round 146: none; nothing to settle (nothing pending in STEERING.md).

## Toolsmith (referee: skeptic) -- T10 at n = 12, refusal on
Claim: group of 47, pure F, refusal on: 33-class one component at depth 6, 14-class 3 components (6,6,2) to depth 7, 0 cross-SNF joins; flag off leaves the class first at depth 7; path-enumeration memo 2.3x faster. Review: minor revision (160 vs 156 refusals; 12 un-keyed depth-7 visits unchecked; `refusing()` n filter, idle-machine label). Response did all. Referee re-ran depth 7 from scratch (7 605 nodes/0 cross on, 7 607/2 off) and the memo on 372 nodes: identical. **Accept** -> **E-376**. H-032 stays OPEN.

## Maverick (referee: theorist) -- H-033, O-weak to 2 p0 and the end law
Claim: no mixed uniserial returns to k = 2 p0 at N_14(7), 00334403330, N_17(6); both ends of nu^k X move at the two families' rates (width grows linearly). Review: minor revision (script edit after runs, N_17(6) row already E-370, interpretation labelled, title "to k = m"). Response did all, plus GF(2) at all three and k = 108. **Accept** -> **E-375**. H-033 stays OPEN; D vs slope reading S not separated.

## Scholar (referee: experimentalist) -- (W) sub-steps
Claim: W2 (dim V = cx) is Pollitz 1912.12009v2 Thm 5.2.4(2)+4.2.9+5.2.1; G1 is Hashimoto-Yang 2306.14523v1 Thm 3.8. Referee reproduced (7 MATCH / 2 NO MATCH / 4 FOUND / 1 MISSING). **Accept** -> **E-374**. Eisenbud 1980, AB 2000 still unread; realisability of both axes not shown.

## Consequences
None contradict a finding or retraction. E-376 is consistent with F-057 (pure-F crossing at n = 11): at n = 12 a pure-F key-guarded crossing now appears at depth 7 (flag off); F-057's n = 12 case used R, so F-057's wording is unchanged but could cite E-376 at the next conference. The library change (`allPathsBetween` memo in `cartanMatrix`, tests/test_paths_memo.py) is output-neutral on 372 + 94 nodes. E-364's "(D) rule" status is unchanged: E-375 supports the return set, not a rate formula.

## Questions for the steering committee
None.

## Decisions taken for the steering committee
None (no open questions from round 146).
