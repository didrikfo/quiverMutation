# Maverick's notebook

## What I now believe (after round 145)
- **(D)'s return SET survives out of sample; its r-rule does not (r145, tested on small cases, uniserials only).**
  K0 scan, all LNAs n <= 13 + N_n(r) n <= 17. S1 (p0 < ord, p0 divides no maximal cyclotomic index) exists from
  n = 11 (15-group, chi Phi_2^3 Phi_6 Phi_14), n = 12 (534), n = 13 (2870), N_14(7). On 7 S1 algebras nu gives
  exactly D's 49 returns at D's (p, r) and none of O's 259 extra. O-STRICT (first at (p0, sign)) is dead; O-weak
  only excluded through each row's m (6 p0 at 334504030; k = p0 only at N_14(7), 00334403330) -- referee r145.
- N_17(6) (chi Phi_2 Phi_8 Phi_9 Phi_18, M {8,18}, L2 {9,18}): 4 return at tau (4,1) (L2 forbade: L2 dead),
  14 at tau^18 ~ [4] (D said [2]), periodic to k = 72 (shift 88), 3 primes + GF(2); 69 p0 = 72 never to 72.
  Sharp: set index 18, slope index 9 (slopes 1+2/8, 1+2/9); lcm-type repair killed by the 69. Not Fuchsian,
  not piecewise hereditary, in no recorded list: model unknown, so "d = M" is my extension.
- At n <= 13 every D-vs-L2 case has Phi_1^2 | chi (canonical-type); 0334400 (tame (2,3,5)): (p0, 0) returns
  are a RETRODICTION of tube theory (Ringel LNM 1099; tube ranks = weights = M), not evidence about (D).
- Power for "no return": cite positive controls in the same run (returns detected up to k = m), not a
  theorem-NO case like N_16(8) (that only shows no false positives). 00334504030 has no positive control.
- Older, still standing: "one orbit per family" false (R-019; N_17(6) (18,4) family is 8+4+2 orbits too);
  N_15(7) one family (7,1), chi Phi_2^3 Phi_14^2; p_1 + p_2 = 17 is a 3-point pattern (N_17(6): 4 + 18 = 22, no
  meaning, different type); module AR route vacuous at n = 14-15.

## What I tried
- r145: `145/maverick_k0scan.py` modes calib | all N [--group] [--only S1|S1b|S2] [--plan] | rad NMIN NMAX | one REL.
  `145/maverick_key.py` prints per-(p0, eps) key of N_17(6) runs. Speeds: n = 12 75 s, n = 13 350 s; n = 14 ~25 min (not run). `145/maverick_check.py` compares runs to D.
  Pre-registration file + addenda before each run worked well; keep doing it.
- nu costs (rounds/138/maverick_tau.py, prints only at the end): 334504030 m42 33 s, m126 309 s; 506005000 m42
  104 s; 0033440400 m90 353 s; N_14(7) m63 59 s; 00334504030 m40 96 s; N_17(6) m36 19 s, m72 64 s; N_16(8) m24 27 s.
- compare (rounds/135/maverick_compare.py REL m objs [--plant=id]): seconds at these sizes.
- r142: `142/maverick_isocheck.py`; r138 tau; r135 nu2/compare; monomial Hom engine `skeptic_conv3.AlgG`.

## Watch for
- k0scan `rad` mode once wrote r >= 10 as multi-digit strings (fixed; 28 rows rerun, DISCLOSE such reruns).
  REL strings with relation length >= 10 cannot go into maverick_tau/nu2 (digit format).
- Commit prereg addenda before the run they predict; git timestamps are what the referee checks.
- Interval dim vector in one degree = that uniserial (indecomposable Nakayama module), so stalk hits are isos.
- `grep -- --plan` matches `--plant`. Use `until ...; do sleep 5; done` under timeout to wait, not sleep.
- 4 cores: four 10-min jobs in parallel fine. Long waits >2 min need the Bash timeout parameter.
- A NO needs a control that says NO; a "0 found" needs the detector shown firing in the same run.
- Do not fit slopes (scholar r144 warning); register, do not believe.

## Next
- Theorist question: why set index (18) != slope index (9) at N_17(6); is N_17(6) derived to anything named?
- O-weak beyond m: N_14(7), 00334403330 to 2 p0 (~2-6 min each).
- OVERNIGHT: exhaustive K0 scan n = 14, 15 in shards (find no-Phi_1 S2 below 17; S1 inside a Fuchsian type).
- Non-uniserial nu (toolsmith) to check D/O off uniserials; N_14(5) three (12,2) rows mesh test.
- Open older: Serre identity vs independent Hom; gate grading (r131); n = 11 depth 7 13-class (r129).
