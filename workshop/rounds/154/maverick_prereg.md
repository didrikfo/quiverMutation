# Maverick round 154 -- pre-registration (written after maverick_pieces.py on 7 recorded algebras, before any scan or nu run)

Already seen (K0 only, maverick_pieces.py): at 00334403330, N_14(7), 0033440400 returners of BOTH D-families touch
the Phi_2 primary piece of K0 (one line each; the two lines Euler-orthogonal). Their returns are recorded (E-370/E-375).

P1 (lemma, K0): S_w ("lcm T(X) divides a maximal index") and D ("p0 divides a maximal index") differ on a class v
only if eps(v) = -1 and some maximal m has L/2 | m and v2(m) = v2(L) - 1 (L = lcm T(X)). The scan must give
D_ne_Sw == exc on every row; any D_ne_Sw row outside exc refutes my lemma (or the code).
P2: D != S_pc (piece-level S) on at least the uniserials of the 3 algebras above; S_pc is refuted wherever such a
row is a recorded returner.
P3 (guess): exc = 0 for all LNAs n <= 12 and N_n(r) n <= 17 (so D and S_w cannot differ on uniserials there).
P4 (no prediction on the count): shared-only uniserials (|M| >= 2, every touched piece divides >= 2 maximal
indices). For each one I run nu on: D predicts a return at (p0, r(eps)); S' (Phi_2 split into Euler-orthogonal
family lines) predicts a return at a multiple of one family period, or never.
Control: --plantD (D replaced by "p0 | max M") must disagree with S_w on some rows (where its NO is false).

## Addendum A (after the n <= 12 scan was launched and the rad 10..17 scan seen; before any nu run at N_16(7))
N_16(7) = 77777777700000 (neighbour of N_16(8); not in the record): chi = Phi_2^2 Phi_3 Phi_6 Phi_12 Phi_14,
M = {12, 14}; the Phi_2 piece (dim 2) is touched by 12-family uniserials U5-9, U8-9, U8-12 and by all four
14-family uniserials U3-3, U6-6, U11-11, U14-14 (on two Euler-orthogonal lines).
Predictions, nu^k X ~ X[q], k <= 84 (= ord Phi):
  D (and S_w): all 17 12-family uniserials return, first at (12, 14) (tau^12 ~ [2]); all 4 14-family return,
     first at (7, 8) (tau^7 ~ [1]); every other periodic uniserial (mixed) returns at no k <= 84.
  S_pc (Phi_2 piece one rate): NOT both of {U5-9, U8-9, U8-12} and {U3-3, U6-6, U11-11, U14-14} return.
