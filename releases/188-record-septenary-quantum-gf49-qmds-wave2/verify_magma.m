// Standalone Magma verifier for Release #188: GF(49) HSO quantum stabilizer codes
// Run: magma verify_magma.m
P<x> := PolynomialRing(GF(7));
F<w> := ext<GF(7) | x^2 + 6*x + 3>;
enc := func<v | GF(7)!(v mod 7) + GF(7)!(v div 7)*w>;
HermConj := func<M | Matrix(F, Nrows(M), Ncols(M), [M[i,j]^7 : j in [1..Ncols(M)], i in [1..Nrows(M)]])>;

// q7_15_5_d6: [[15, 5, 6]]_7 (3-quasi-cyclic (m=5, ell=3))
raw_q7_15_5_d6 := [4, 4, 4, 4, 4, 11, 11, 11, 11, 11, 13, 13, 13, 13, 13, 7, 17, 31, 5, 3, 16, 8, 36, 5, 47, 24, 5, 10, 27, 4, 3, 7, 17, 31, 5, 47, 16, 8, 36, 5, 4, 24, 5, 10, 27, 10, 27, 19, 13, 1, 21, 32, 5, 48, 13, 47, 18, 26, 44, 33, 1, 10, 27, 19, 13, 13, 21, 32, 5, 48, 33, 47, 18, 26, 44];
G_q7_15_5_d6 := Matrix(F, 5, 15, [enc(v) : v in raw_q7_15_5_d6]);
assert G_q7_15_5_d6 * Transpose(HermConj(G_q7_15_5_d6)) eq ZeroMatrix(F, 5, 5);
C_q7_15_5_d6 := LinearCode(G_q7_15_5_d6);
assert Dimension(C_q7_15_5_d6) eq 5;
H_q7_15_5_d6 := Dual(LinearCode(HermConj(G_q7_15_5_d6)));
assert C_q7_15_5_d6 subset H_q7_15_5_d6;
d_q7_15_5_d6 := MinimumDistance(H_q7_15_5_d6);
assert d_q7_15_5_d6 eq 6;
printf "[PASS] q7_15_5_d6 [[15, 5, 6]]_7: dim=%o, HSO=true, d_perp=%o\n", Dimension(C_q7_15_5_d6), d_q7_15_5_d6;

// q7_20_2_d9: [[20, 2, 9]]_7 (2-quasi-cyclic (m=10, ell=2))
raw_q7_20_2_d9 := [17, 39, 17, 39, 17, 39, 17, 39, 17, 39, 41, 15, 41, 15, 41, 15, 41, 15, 41, 15, 46, 37, 36, 12, 16, 10, 19, 20, 44, 40, 33, 14, 14, 33, 0, 23, 35, 35, 23, 0, 40, 46, 37, 36, 12, 16, 10, 19, 20, 44, 0, 33, 14, 14, 33, 0, 23, 35, 35, 23, 8, 31, 33, 37, 34, 48, 25, 23, 19, 22, 36, 45, 21, 14, 2, 20, 11, 28, 35, 5, 22, 8, 31, 33, 37, 34, 48, 25, 23, 19, 5, 36, 45, 21, 14, 2, 20, 11, 28, 35, 18, 27, 45, 21, 1, 18, 27, 45, 21, 1, 15, 22, 14, 11, 43, 15, 22, 14, 11, 43, 1, 18, 27, 45, 21, 1, 18, 27, 45, 21, 43, 15, 22, 14, 11, 43, 15, 22, 14, 11, 32, 8, 20, 41, 18, 32, 8, 20, 41, 18, 2, 9, 10, 19, 23, 2, 9, 10, 19, 23, 18, 32, 8, 20, 41, 18, 32, 8, 20, 41, 23, 2, 9, 10, 19, 23, 2, 9, 10, 19];
G_q7_20_2_d9 := Matrix(F, 9, 20, [enc(v) : v in raw_q7_20_2_d9]);
assert G_q7_20_2_d9 * Transpose(HermConj(G_q7_20_2_d9)) eq ZeroMatrix(F, 9, 9);
C_q7_20_2_d9 := LinearCode(G_q7_20_2_d9);
assert Dimension(C_q7_20_2_d9) eq 9;
H_q7_20_2_d9 := Dual(LinearCode(HermConj(G_q7_20_2_d9)));
assert C_q7_20_2_d9 subset H_q7_20_2_d9;
d_q7_20_2_d9 := MinimumDistance(H_q7_20_2_d9);
assert d_q7_20_2_d9 eq 9;
printf "[PASS] q7_20_2_d9 [[20, 2, 9]]_7: dim=%o, HSO=true, d_perp=%o\n", Dimension(C_q7_20_2_d9), d_q7_20_2_d9;

print "ALL MAGMA CHECKS PASSED.";
