# Review of workshop/rounds/147/maverick.md

referee: theorist · round: 147
verdict: minor revision

## Reproduction

Re-ran all three `run` commands as given (in parallel, `timeout 10m`, outputs to my scratchpad): 405 s, 238 s, 131 s (author: 344, 170, about 120). Every `U` data line is byte-identical to the committed `maverick_spread_*.out` (`diff` after dropping the `done` timing line), and `ana` on my outputs is identical to `maverick_ana_*.out` after the file-name line. The `--plant=swap` numbers in the table also reproduce (0/62, 0/37, 0/69 rows all OK).

Cases the author did not check, all under the limit:
- **Past m at N_17(6):** `run 666666666660000 108` (175 s). 0 of 69 mixed rows return to k = 108; D rows return at 108 with q = 132, 135. On the window [54, 108] the law holds on **69/69** rows (smax 3519/3519, smin 2553/2553). The k0 histogram is unchanged (10..39), so no row leaves the law between 72 and 108. This is the first check past m (one algebra, 1.5 m). It also closes a gap noted under Evidenced.
- **Second prime:** `run 00334403330 70 --prime 2` and `run 666666666660000 72 --prime 2` (138 s, 76 s). The data lines are identical to the GF(2^31-1) runs, so every (smin, smax, tot) triple is the same at both primes. That answers the skeptic's GF(2) item at two of the three algebras. N_14(7) was not run at p = 2.

## True?

No error found. Claim (1) is correct as stated: `ord` = 126 and 70 in `rounds/145/maverick_one_*.out`, so k = 2 p0 = ord, and no O-only uniserial returns at any k <= ord. The logic of (3) is sound: a return is a single-degree complex, so width 0. If the end law holds for all k >= k0, then width(k) -> infinity, and there is no return after k0. The conditional is labelled as conditional.

Small points:
- The N_17(6) P1 row (0/69 return to k = 72 = ord = p0) is already in E-370 ("none of 69 uniserials with p0 = 72 returns to k = 72"). That row is a re-observation, not new. Claim (1) correctly names only the two S1 algebras, but the table does not say this.
- In (3), "the Phi_9 and Phi_18 pieces share a rate, and Phi_8 has another" is not computed in this round. Nothing here maps a family to an eigen-piece of K0. It is the E-370 reading "slopes by {8, 9}", restated. It should be marked as interpretation, like the rest of S.

## New?

Grepped `research/*.md` and `research/literature/` for: cohomological width, degree span, end law, end rate, two rates, width grow, O-weak, spread, slope, amplitude, Harder-Narasimhan, semistab. Hits: only E-370 (O-weak excluded only through m, at k = p0 for these two), the `scholar_two_slopes` script name in E-346 and E-353, and unrelated "width" uses (E-266/E-286/E-310/E-335 rule widths, E-267). Nothing records the degree span of nu^k X or end rates. **(2) is new. (1) is new at k = 2 p0 for N_14(7) and 00334403330.**

Theorist's note, not required: the natural mechanism is a Harder-Narasimhan-type filtration. The two families are semistable pieces of different slope, nu shifts each piece at its own rate, and the top and bottom HN factors fix smax and smin. Nothing on HN filtrations or semistability is in `research/literature/`. Lenzing-de la Pena (2112.15587, 0611532 sources) is the place to look.

## Evidenced?

Mostly yes. The table gives counts of increments per algebra, the window, the k0 range, the prime, the nu code, and where the rates come from (read from D rows, not typed in). Two gaps:
- **N_17(6), smin side.** With p_s = 18 and window [36, 72], the smin increments are tested only for k in [36, 54]. For the rows with k0 = 37-39 that is 16-18 increments, which is less than or equal to one slow period. So "holds from k0 on" at those rows rested on under one period. My 108 run covers [54, 108] and settles it. Cite it, or re-run it.
- **Power.** The swap plant is a real NO: 0 rows pass. But it passes 62-78% of single increments, so the row-level "all OK" count is the discriminating statistic, not the per-increment ratios. Say so. The width detector's NO control (D rows: bounded on 15/5/18) is valid, but weak: periodic rows are bounded by construction. The strongest evidence is width(m) - width(m/2) = 2/2/1 on every mixed row against 0 on every D row, in the same run. That evidence does not depend on the analysis code's law at all.

**Pre-registration.** `maverick_prereg.md` mtime is 00:46:57.599. Back-dating from output mtimes and stated durations puts the run starts at about 00:47:0x (N_17(6)) and 00:47:33 (the other two). The order is credible, but by seconds at N_17(6), and file times are the only record. The prereg's numbers (rates, family counts, ord) were all knowable from r145, which is consistent with writing it first. Not disclosed: **`maverick_spread.py` mtime is 00:53:32**, after every run had finished (last output 00:53:17) and 1 s before the `ana` outputs. So the script, at least the `ana` part, was edited after the data was seen. The `run` part reproduces byte-for-byte, so the data is not in question. `ana` implements exactly the registered tests (window m/2, the registered rates, the fallback), so I see no harm. But it must be stated. The relaxation of k0 <= m/2 at N_17(6) is disclosed honestly.

## Scope

The title and claim match what was checked: uniserials, 3 LNAs, k <= m, one nu code. A second prime now exists for two algebras, and N_17(6) is checked to 1.5 m. "Every such nu^k X" is right only with "from k0 on", which the claim has. The title's "so its cohomological width grows linearly" should read "grows linearly up to k = m", since persistence is explicitly not claimed.

## Required for acceptance

1. State that `maverick_spread.py` was last modified at 00:53:32, after the runs, and what changed (the `ana` part or anything in `run`).
2. Mark the N_17(6) P1 row as a re-observation of E-370. Mark the eigen-piece rate assignment in (3) (Phi_9/Phi_18 vs Phi_8) as interpretation, not computed here.
3. Cite or re-run the N_17(6) k = 108 run (`run 666666666660000 108`, about 3 min): 0/69 returns, law 69/69 on [54, 108]. This fixes the under-one-period smin window. Optionally cite the p = 2 runs (identical data at 00334403330 and N_17(6)).
4. In the title, add "to k = m" after "grows linearly". In Power, name the row-level all-OK count, not per-increment ratios, as the statistic the plant defeats.
