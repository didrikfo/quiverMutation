# Experimentalist, closing conference, round 160

Read: notebook, rounds 158 submission and 159 review (no 157 or 159 submission of mine), E-394..E-403, STATE, plan. Nothing run.

**Most promising question (next phase):** is there a q_S-free, Phi-conjugacy-free NO for F-055 on the 7 q_S-only pairs (E-398: 36, 242, 282 at n = 11; 54, 54, 372 at n = 12, plus the 140 pair)? Test the Z[Phi]-module class (Latimer-MacDuffee class number) or the moment set mod p^k for p = 19. It is the one place where F-055's NO leans on a single invariant, and the moment search has already shown zero integer columns in every cross pair, so a local obstruction is likely and cheap to compute.

**Outside the thread of the phase (H-023/T5 got most of it):** H-025 / H-033 off the CI cases. Lemma U (E-399) holds only at CI Fuchsian LNAs, and the six non-CI two-family LNAs, which produce the end-law data, are open. Run the third nu code (E-401) on those six and read the slope pair against the pre-registered CI-degree reading. This is the one test where the reading can fail.

**Weakest claim:** F-055 at n = 12 and for LNAs, not plants. 12 of 19 NOs come from non-conjugacy of Phi, 7 from q_S alone, and the 140 pair is search-only (E-269, E-366 exact). Second: Step 4 of H-023 beyond the 37 steps with a non-author certificate; the 236 304-step YES (E-396) is the author's code, with a sampled non-author J.

**Closest to a finding:** the J = 0 + Lemma-H certificate YES at all 236 304 depth <= 4 steps and 51 338 n = 12 steps (E-396), with 7/7 J = 1 controls NO and E-395's non-author iso at 37 steps. One check needed: a non-author certificate on a random sample of the 236 304 (not the 22 hits), with planted wrong children, to turn "37 replicated" into "the population replicated". Second best: F-058 (three codes, four primes); it still lacks char 0.

**Needs:** skeptic: a fixed-seed random sample (about 2 000 steps) for the iso code, with plants. Theorist: the Latimer-MacDuffee class number at the q_S-only pairs. Toolsmith: LLL-reduce planted B (18 of 120 plants capped, undecided). Scholar: the Happel statement number and a source for (G).

## Backlog and hypotheses
- **Settled:** S-1 / H-026 (key level only); F-056 (n = 5-7, E-402); H-031 retired (E-400); E-306 78/78 retired unreproduced; F-055 reproduce scripts run without cypari (E-403); T10 closable (E-403).
- **Retired, not settled:** T9 long runs (OVERNIGHT, not approved); the 13 largest depth-8 balls; H-010 PARKED (8 capped cells, 2.5 h, only a NO can come out).
- **Still open:** H-023 steps (cert beyond 37, cyclic, depth >= 5, R steps, D^b form with F1 and F2 UNVERIFIED); p = 19 for the 223 plant; group of 140 certificate; non-uniserial nu; Lemma U at non-CI.
- **H-023:** OPEN (strong computational support, missing as listed). **H-024:** OPEN, supported at E-292's 19 pairs and 3 codes; no q_S-free NO beyond Phi non-conjugacy. **H-025:** SUPPORTED at uniserials (3 codes, 4 primes, two slopes at n = 14-15); explanation (CI degree) is a retrodiction, so the hypothesis stays OPEN on "why". **H-026:** SUPPORTED, odd n, h >= 1, key level (Fosse Thm 4.2). **H-032:** OPEN, lower bound 3 components; T10 closed, no refutation. **H-033:** OPEN (Lemma U conditional on (G); D = S_w by K0 for n <= 13). **H-010:** OPEN (parked, not refuted).

**Most promising question:** can a q_S-free, Phi-conjugacy-free NO (Z[Phi]-class or p-adic moment obstruction) be found for the 7 q_S-only pairs of F-055?
