// Magma verification script for VerifyHash Release #241 (GF(4) HSO Wave 5)
// Field: GF(4) = F_2[w]/(w^2 + w + 1), encoding: 0 -> 0, 1 -> 1, 2 -> w, 3 -> w^2 = w + 1.
P<x> := PolynomialRing(GF(2));
F<w> := ext<GF(2) | x^2 + x + 1>;
elems := [ F!0, F!1, w, w + 1 ];

function LoadMat(fname, r, n)
    lines := Split(Read(fname), "\n");
    rows := [];
    for ln in lines do
        if #ln eq 0 or ln[1] eq "#" then continue; end if;
        toks := [ StringToInteger(t) : t in Split(ln, " ") | #t gt 0 ];
        if #toks eq n then Append(~rows, [ elems[v + 1] : v in toks ]); end if;
    end for;
    assert #rows eq r;
    return Matrix(F, rows);
end function;

function VerifyHSO(G)
    r := Nrows(G); n := Ncols(G);
    Gconj := Matrix(F, [ [ G[i,j]^2 : j in [1..n] ] : i in [1..r] ]);
    return IsZero(G * Transpose(Gconj));
end function;

specs := [*
    <"codes/gf4_hso_38_6_d9.txt", 38, 6, 16, 9>,
    <"codes/gf4_hso_38_14_d7.txt", 38, 14, 12, 7>,
    <"codes/gf4_hso_44_12_d9.txt", 44, 12, 16, 9>,
    <"codes/gf4_hso_47_27_d6.txt", 47, 27, 10, 6>,
    <"codes/gf4_hso_58_36_d6.txt", 58, 36, 11, 6>,
    <"codes/gf4_hso_59_37_d6.txt", 59, 37, 11, 6>,
    <"codes/gf4_hso_61_39_d6.txt", 61, 39, 11, 6>,
    <"codes/gf4_hso_62_34_d7.txt", 62, 34, 14, 7>
*];

for sp in specs do
    fname := sp[1]; n := sp[2]; k := sp[3]; r := sp[4]; d := sp[5];
    G := LoadMat(fname, r, n);
    assert Rank(G) eq r;
    assert VerifyHSO(G);
    C := LinearCode(G);
    Gconj := Matrix(F, [ [ G[i,j]^2 : j in [1..n] ] : i in [1..r] ]);
    ChermDual := Dual(LinearCode(Gconj));
    assert C subset ChermDual;
    dperp := MinimumWeight(ChermDual);
    assert dperp eq d;
    Q := QuantumCode(C : Hermitian := true);
    assert Length(Q) eq n and Dimension(Q) eq k;
    printf "[MAGMA PASS] [[%o, %o, %o]]_2 | [%o, %o]_4 HSO verified\n", n, k, dperp, n, r;
end for;
print "ALL 8 GF(4) BINARY QUBIT STABILIZER CODES VERIFIED IN MAGMA.";
quit;
