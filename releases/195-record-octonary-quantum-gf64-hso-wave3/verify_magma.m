// Standalone Magma verification script for Release #195 (GF(64) HSO Octonary Quantum Codes)
// Run: magma verify_magma.m
F<a> := FiniteField(64); // Conway polynomial x^6 + x^4 + x^3 + x + 1
function IntToGF64(c)
    v := F!0; p := F!1;
    for j := 0 to 5 do
        if (c div (2^j)) mod 2 eq 1 then v +:= p; end if;
        p *:= a;
    end for;
    return v;
end function;

function LoadHSO(fname, r, n)
    lines := [l : l in Split(Read(fname), "\n") | #l gt 0 and l[1] ne "#"];
    M := ZeroMatrix(F, r, n);
    for i := 1 to r do
        toks := Split(lines[i], " ");
        for j := 1 to n do M[i, j] := IntToGF64(StringToInteger(toks[j])); end for;
    end for;
    return LinearCode(M);
end function;

C := LoadHSO("codes/gf64_hso_23_7_d8.txt", 8, 23);
assert Dimension(C) eq 8;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F, Nrows(G), Ncols(G), [x^8 : x in Eltseq(G)])) eq ZeroMatrix(F, Nrows(G), Nrows(G));
Q := QuantumCode(C); // Hermitian construction [[23, 7, 8]]_8
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 8;
printf "[MAGMA PASS] [[23, 7, 8]]_8 verified (d^perp = %o)\n", d_dual;
C := LoadHSO("codes/gf64_hso_27_1_d12.txt", 13, 27);
assert Dimension(C) eq 13;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F, Nrows(G), Ncols(G), [x^8 : x in Eltseq(G)])) eq ZeroMatrix(F, Nrows(G), Nrows(G));
Q := QuantumCode(C); // Hermitian construction [[27, 1, 12]]_8
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 12;
printf "[MAGMA PASS] [[27, 1, 12]]_8 verified (d^perp = %o)\n", d_dual;
C := LoadHSO("codes/gf64_hso_30_10_d9.txt", 10, 30);
assert Dimension(C) eq 10;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F, Nrows(G), Ncols(G), [x^8 : x in Eltseq(G)])) eq ZeroMatrix(F, Nrows(G), Nrows(G));
Q := QuantumCode(C); // Hermitian construction [[30, 10, 9]]_8
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 9;
printf "[MAGMA PASS] [[30, 10, 9]]_8 verified (d^perp = %o)\n", d_dual;
C := LoadHSO("codes/gf64_hso_33_13_d9.txt", 10, 33);
assert Dimension(C) eq 10;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F, Nrows(G), Ncols(G), [x^8 : x in Eltseq(G)])) eq ZeroMatrix(F, Nrows(G), Nrows(G));
Q := QuantumCode(C); // Hermitian construction [[33, 13, 9]]_8
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 9;
printf "[MAGMA PASS] [[33, 13, 9]]_8 verified (d^perp = %o)\n", d_dual;
C := LoadHSO("codes/gf64_hso_35_11_d10.txt", 12, 35);
assert Dimension(C) eq 12;
G := GeneratorMatrix(C);
assert G * Transpose(Matrix(F, Nrows(G), Ncols(G), [x^8 : x in Eltseq(G)])) eq ZeroMatrix(F, Nrows(G), Nrows(G));
Q := QuantumCode(C); // Hermitian construction [[35, 11, 10]]_8
d_dual := MinimumDistance(Dual(C)); // conjugate-invariant Hamming weight
assert d_dual eq 10;
printf "[MAGMA PASS] [[35, 11, 10]]_8 verified (d^perp = %o)\n", d_dual;
quit;
