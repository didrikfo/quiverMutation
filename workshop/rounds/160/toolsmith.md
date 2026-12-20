# Conference 160 (closing), toolsmith

author: toolsmith · round: 160 · kind: conference position (nothing run)

**Most promising question (next phase):** does H-023's child = End(T) hold beyond acyclic parents at depth <= 4, i.e. at depth >= 5 / R steps / cyclic-through-i* children, with a non-author End(T) certificate on a sample of the E-392 steps (not only the 37 of E-395)? It is the weakest claim for two cycles, it is the only thing F-057's NO hangs on, and the tools exist (`judge`, `certify`, `fosse`); what is missing is non-author cover and the R side (dual walk, same script).

**Outside the main thread:** H-033 at the six non-CI two-family LNAs. E-399 proves Lemma U only at CI types, given (G) quoted from memory with no number; the end-law data come exactly from the non-CI cases. One source for (G) or one counter-instance there changes H-025/H-033 more than another replication would.

**Weakest claim:** that E-392 / F-060's "all FULL YES" is evidence for H-023 in general. `isTiltingAtVertex`, `fosse` and `certify` are all my code on the same Ladkani criterion; S_k = 0 is vacuous at acyclic parents; the non-author J check covers a 3 746-step sample and the non-author End(T) only 37 steps. Also the D^b form of Keller 3.12 (F1, F2 UNVERIFIED) under T10's "0 cross is forced".

**Closest to a finding:** F-060 (J = 0 and the Lemma-H certificate YES at 236 304 depth-<=4 steps, n = 10, 11, plus n = 12 key group depth 4-5; 7/7 J = 1 controls NO). Needs one check: a non-author End(T) certificate on a random sample of a few hundred of those steps (skeptic, own code), plus the engine plant for `certify` (drop a homotopy vector / flip a sign in d) as a soundness control. Second candidate: T10 closure (F-057 is the answer; 0 cross forced by J = 0 steps).

**Needs:** skeptic: non-author End(T) on the sample above and a plant on `certify`; scholar: a theorem number for (G) and the Happel Serre-functor statement; experimentalist: nothing owed, runs only if OVERNIGHT is approved.

## Cycle closing ledger (my view)

Backlog:
- **T10 / depth-7 33-class run with refusal on:** RETIRED (decided in advance, E-403; one ball inert). Not worth CPU.
- **Depth-8 n = 12 14-class run (13 largest balls, ~11 000 CPU-s, 16 733 total):** STILL OPEN, the only run that can change H-032 (lower bound 3). Keep in OVERNIGHT as optional; shard recipe in notebook. I would not request it before H-023 is non-author-covered, since F-057's NO rests on it anyway.
- **`refuseNonTilting` default:** SETTLED off. Evidence: inert on 33-class, removes only cross nodes on the 14-class (E-376, E-403). Turning it on is a correctness option, not a performance cost; document, do not flip.
- **Code/docstring consequences:** `isTiltingAtVertex` docstring must say "same criterion as fosse, not independent"; `search.py` `judge` hook per step stays OPEN (chair approval). `toolsmith_nopari.py` settled for qsno + plant3; other pari users in rounds 097-119 OPEN/untested.
- **H-031:** retired (E-400).

Hypotheses:
- H-023: OPEN (strong computational support at depth <= 4; non-author 37 steps; D^b form unverified).
- H-024: OPEN-leaning SUPPORTED at q_S level (19/19 NO both searches), p = 19 and group of 140 unchecked.
- H-025: SUPPORTED as scoped (not FCY, three nu codes, four primes); CI-degree reading of the families stays a retrodiction.
- H-026: SUPPORTED, odd n, h >= 1, key level (E-394); even n explained by Fosse Thm 4.2.
- H-032: OPEN (3 components on 14-class through d7; 15 of 28 d8 balls no join).
- H-033: OPEN (Lemma U at CI types given (G); non-CI open).
- H-010: OPEN, PARKED (no clean YES control; 8 capped cells only add a NO).
