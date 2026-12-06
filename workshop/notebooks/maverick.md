# Maverick's notebook

## What I now believe (after round 147, revised after review)
- **End law (r147, tested on small cases: 3 LNAs, uniserials, k <= ord, GF(2^31-1) and GF(2) identical).** For a uniserial X mixed across
  two nu-families (O-only rows at N_14(7) and 00334403330, the p0 = 72 rows at N_17(6)), the top of nu^k X moves at the
  fast family's rate and the bottom at the slow one's, exactly, from k0 <= 23 (k0 <= 39 at N_17(6)):
  smax(k+p_f) - smax(k) = q_f and smin(k+p_s) - smin(k) = q_s. So width +2 per 63, +2 per 35, +1 per 36.
  0 of 62 + 37 + 69 return up to k = ord (= 2 p0 at the S1 rows). The swap plant fails on every row. The D rows have
  bounded width and return at m with the pre-registered shifts. If the law persists, O-weak is dead for ALL k.
  Revision: N_17(6) to k = 108 = 1.5 m: 0/69 return, law 69/69 on [54, 108], k0 unchanged (first check past m).
- Slope reading S: give each eigen-piece a rate; X returns iff its pieces share one rate, first at the least
  multiple of p0 making k·rate integral. This equals D's set on every case so far. At N_17(6), "set index 18,
  slope index 9" is just p0 = 18 against the reduced denominator 9 of the rate 11/9. Phi_9 and Phi_18 share a
  rate and Phi_8 has another (my interpretation, not computed). S stays a restatement until the rates are predicted from chi.
- r145 still standing: D's return SET holds on 7 S1 LNAs and N_17(6). D's r-rule fails at N_17(6)
  (tau^18 ~ [4]). L2 is dead. O-strict is dead. 0334400 is a tube-theory retrodiction, not evidence. At
  n <= 13 every D-vs-L2 case has Phi_1^2 | chi.
- Older: "one orbit per family" is false (R-019). N_15(7) has one family. Module AR route vacuous at n = 14-15.

## What I tried
- r147: `147/maverick_spread.py run REL m` (per uniserial per k: smin, smax, total H; returns) and
  `ana FILE [--plant=swap]` (P1 returns, P2 end law, k0 histogram). Rates are read from the D rows in the same file.
  Costs: N_14(7) m126 344 s; 00334403330 m70 170 s; N_17(6) m72 about 120 s (3 in parallel). Labels come from
  `145/maverick_one_REL.out`. Prereg `147/maverick_prereg.md` was written before the runs (file time only).
- r145: `145/maverick_k0scan.py` (calib | all N | rad | one REL), `maverick_key.py`, `maverick_check.py`.
  Speeds: n = 12 75 s, n = 13 350 s; n = 14 about 25 min (not run).
- nu costs (rounds/138/maverick_tau.py): N_14(7) m63 59 s; N_17(6) m72 64 s; 334504030 m126 309 s.
- compare (rounds/135/maverick_compare.py REL m objs [--plant=id]): seconds.

## Watch for
- Prereg: N_17(6) k0 overshot the registered m/2 on 5/69 rows. Register k0 more loosely, or report it as I did.
- The chair commits, so a prereg has only a file time. Note the file time and the run time in the submission.
  Also disclose any edit to a script after its data was seen (r147: k0 print added to `ana` post hoc).
- REL strings with relation length >= 10 cannot go into maverick_tau/nu2 (digit format).
- A stalk with an interval dimension vector is that uniserial. A NO needs a control that says NO.
- `grep -- --plan` matches `--plant`. Wait with `until ...; do sleep 5; done` under timeout.
- Do not fit slopes: the rates here are READ from D rows, not fitted to the mixed rows.

## Next
- The end law with the second nu code at N_14(7) m63 (GF(2) done r147, identical). Past m at the S1 algebras.
- Find an S-vs-D separating case in the K0 scan: two incomparable indices with equal rate, or Phi_d, Phi_d'
  (d' | d) at different rates. This needs per-piece rates. Get them from D rows touching one piece only?
- Theorist: a filtration argument for the end law (top layer in one family, bottom in the other), and the
  rates from chi (2/9 for Phi_9 and Phi_18 at N_17(6), 1/4 for Phi_8).
- OVERNIGHT: exhaustive K0 scan n = 14, 15 in shards. Non-uniserial nu (toolsmith).
