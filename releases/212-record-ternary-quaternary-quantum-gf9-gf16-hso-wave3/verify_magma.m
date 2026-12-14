// Standalone Magma verification script for VerifyHash Release #212
// Run: magma verify_magma.m

// GF(9) = F_3[i]/(i^2 + 1) mapped isomorphically into Magma GF(9)
F9<w9> := GF(9);
i9 := [x : x in F9 | x^2 + 1 eq 0][1];
IntToF9 := function(v)
    return F9!(v mod 3) + F9!(v div 3) * i9;
end function;

// GF(16) = F_2[a]/(a^4 + a + 1), Conway polynomial matching Magma default GF(16)
P2<t> := PolynomialRing(GF(2));
F16<a16> := ext<GF(2) | t^4 + t + 1>;
IntToF16 := function(v)
    s := F16!0; cur := F16!1; x := v;
    for j := 0 to 3 do
        if (x mod 2) eq 1 then s +:= cur; end if;
        cur *:= a16; x := x div 2;
    end for;
    return s;
end function;

LoadHSO := function(fname, F, conv, r, n)
    raw := Read(fname);
    lines := [l : l in Split(raw, "\n") | #l gt 0 and l[1] ne "#"];
    assert #lines eq r;
    M := ZeroMatrix(F, r, n);
    for row := 1 to r do
        toks := Split(lines[row], " ");
        assert #toks eq n;
        for col := 1 to n do
            M[row, col] := conv(StringToInteger(toks[col]));
        end for;
    end for;
    return LinearCode(M);
end function;

C := LoadHSO("codes/gf9_hso_23_3_d8.txt", F9, IntToF9, 10, 23);
assert Dimension(C) eq 10;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F9, Nrows(G), Ncols(G), [x^3 : x in Eltseq(G)])) eq ZeroMatrix(F9, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 8;
printf "[MAGMA PASS] [[23, 3, 8]]_3 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf9_hso_33_5_d10.txt", F9, IntToF9, 14, 33);
assert Dimension(C) eq 14;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F9, Nrows(G), Ncols(G), [x^3 : x in Eltseq(G)])) eq ZeroMatrix(F9, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 10;
printf "[MAGMA PASS] [[33, 5, 10]]_3 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf9_hso_35_9_d9.txt", F9, IntToF9, 13, 35);
assert Dimension(C) eq 13;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F9, Nrows(G), Ncols(G), [x^3 : x in Eltseq(G)])) eq ZeroMatrix(F9, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 9;
printf "[MAGMA PASS] [[35, 9, 9]]_3 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf16_hso_26_4_d9.txt", F16, IntToF16, 11, 26);
assert Dimension(C) eq 11;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F16, Nrows(G), Ncols(G), [x^4 : x in Eltseq(G)])) eq ZeroMatrix(F16, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 9;
printf "[MAGMA PASS] [[26, 4, 9]]_4 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf16_hso_26_10_d7.txt", F16, IntToF16, 8, 26);
assert Dimension(C) eq 8;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F16, Nrows(G), Ncols(G), [x^4 : x in Eltseq(G)])) eq ZeroMatrix(F16, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 7;
printf "[MAGMA PASS] [[26, 10, 7]]_4 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf16_hso_26_16_d5.txt", F16, IntToF16, 5, 26);
assert Dimension(C) eq 5;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F16, Nrows(G), Ncols(G), [x^4 : x in Eltseq(G)])) eq ZeroMatrix(F16, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 5;
printf "[MAGMA PASS] [[26, 16, 5]]_4 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf16_hso_27_1_d11.txt", F16, IntToF16, 13, 27);
assert Dimension(C) eq 13;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F16, Nrows(G), Ncols(G), [x^4 : x in Eltseq(G)])) eq ZeroMatrix(F16, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 11;
printf "[MAGMA PASS] [[27, 1, 11]]_4 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf16_hso_27_5_d9.txt", F16, IntToF16, 11, 27);
assert Dimension(C) eq 11;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F16, Nrows(G), Ncols(G), [x^4 : x in Eltseq(G)])) eq ZeroMatrix(F16, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 9;
printf "[MAGMA PASS] [[27, 5, 9]]_4 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf16_hso_28_6_d9.txt", F16, IntToF16, 11, 28);
assert Dimension(C) eq 11;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F16, Nrows(G), Ncols(G), [x^4 : x in Eltseq(G)])) eq ZeroMatrix(F16, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 9;
printf "[MAGMA PASS] [[28, 6, 9]]_4 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf16_hso_31_21_d5.txt", F16, IntToF16, 5, 31);
assert Dimension(C) eq 5;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F16, Nrows(G), Ncols(G), [x^4 : x in Eltseq(G)])) eq ZeroMatrix(F16, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 5;
printf "[MAGMA PASS] [[31, 21, 5]]_4 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf16_hso_36_16_d8.txt", F16, IntToF16, 10, 36);
assert Dimension(C) eq 10;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F16, Nrows(G), Ncols(G), [x^4 : x in Eltseq(G)])) eq ZeroMatrix(F16, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 8;
printf "[MAGMA PASS] [[36, 16, 8]]_4 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf16_hso_39_15_d9.txt", F16, IntToF16, 12, 39);
assert Dimension(C) eq 12;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F16, Nrows(G), Ncols(G), [x^4 : x in Eltseq(G)])) eq ZeroMatrix(F16, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 9;
printf "[MAGMA PASS] [[39, 15, 9]]_4 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf16_hso_53_41_d5.txt", F16, IntToF16, 6, 53);
assert Dimension(C) eq 6;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F16, Nrows(G), Ncols(G), [x^4 : x in Eltseq(G)])) eq ZeroMatrix(F16, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 5;
printf "[MAGMA PASS] [[53, 41, 5]]_4 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf16_hso_55_39_d6.txt", F16, IntToF16, 8, 55);
assert Dimension(C) eq 8;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F16, Nrows(G), Ncols(G), [x^4 : x in Eltseq(G)])) eq ZeroMatrix(F16, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 6;
printf "[MAGMA PASS] [[55, 39, 6]]_4 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf16_hso_56_40_d6.txt", F16, IntToF16, 8, 56);
assert Dimension(C) eq 8;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F16, Nrows(G), Ncols(G), [x^4 : x in Eltseq(G)])) eq ZeroMatrix(F16, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 6;
printf "[MAGMA PASS] [[56, 40, 6]]_4 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf16_hso_57_37_d7.txt", F16, IntToF16, 10, 57);
assert Dimension(C) eq 10;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F16, Nrows(G), Ncols(G), [x^4 : x in Eltseq(G)])) eq ZeroMatrix(F16, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 7;
printf "[MAGMA PASS] [[57, 37, 7]]_4 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf16_hso_57_41_d6.txt", F16, IntToF16, 8, 57);
assert Dimension(C) eq 8;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F16, Nrows(G), Ncols(G), [x^4 : x in Eltseq(G)])) eq ZeroMatrix(F16, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 6;
printf "[MAGMA PASS] [[57, 41, 6]]_4 verified (d^perp = %o)\n", d_dual;

C := LoadHSO("codes/gf16_hso_58_38_d7.txt", F16, IntToF16, 10, 58);
assert Dimension(C) eq 10;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F16, Nrows(G), Ncols(G), [x^4 : x in Eltseq(G)])) eq ZeroMatrix(F16, Nrows(G), Nrows(G));
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 7;
printf "[MAGMA PASS] [[58, 38, 7]]_4 verified (d^perp = %o)\n", d_dual;

quit;
