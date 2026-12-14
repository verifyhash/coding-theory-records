// Magma verification script for VerifyHash Release #226 (GF(25) HSO Wave 3)
// Field: GF(25) = F_5[w]/(w^2 + 4*w + 2), element a = a0 + 5*a1 <-> a0 + a1*w.
P<x> := PolynomialRing(GF(5));
F<w> := ext<GF(5) | x^2 + 4*x + 2>;
elems := [ (a mod 5)*F!1 + (a div 5)*w : a in [0..24] ];

function LoadMat(fname, r, n)
    lines := Split(Read(fname), "\n");
    rows := [];
    for ln in lines do
        if #ln eq 0 or ln[1] eq "#" then continue; end if;
        toks := [ StringToInteger(t) : t in Split(ln, " ") | #t gt 0 ];
        if #toks eq n then Append(~rows, [ elems[v + 1] : v in toks ]); end if;
    end for;
    assert #rows eq r;
    return Matrix(F, r, n, &cat rows);
end function;

function VerifyHSO(G)
    r := Nrows(G); n := Ncols(G);
    Gconj := Matrix(F, r, n, [ G[i,j]^5 : j in [1..n], i in [1..r] ]);
    return IsZero(G * Transpose(Gconj));
end function;

specs := [*
    <"codes/gf25_hso_19_7_d6.txt", 19, 7, 6, 6>,
    <"codes/gf25_hso_20_6_d7.txt", 20, 6, 7, 7>,
    <"codes/gf25_hso_23_11_d6.txt", 23, 11, 6, 6>,
    <"codes/gf25_hso_25_13_d6.txt", 25, 13, 6, 6>,
    <"codes/gf25_hso_28_10_d8.txt", 28, 10, 9, 8>,
    <"codes/gf25_hso_32_10_d9.txt", 32, 10, 11, 9>,
    <"codes/gf25_hso_33_17_d7.txt", 33, 17, 8, 7>,
    <"codes/gf25_hso_34_12_d9.txt", 34, 12, 11, 9>,
    <"codes/gf25_hso_34_14_d8.txt", 34, 14, 10, 8>,
    <"codes/gf25_hso_37_17_d8.txt", 37, 17, 10, 8>,
    <"codes/gf25_hso_37_27_d5.txt", 37, 27, 5, 5>,
    <"codes/gf25_hso_38_28_d5.txt", 38, 28, 5, 5>,
    <"codes/gf25_hso_39_29_d5.txt", 39, 29, 5, 5>,
    <"codes/gf25_hso_40_30_d5.txt", 40, 30, 5, 5>
*];

for sp in specs do
    fname := sp[1]; n := sp[2]; k := sp[3]; r := sp[4]; d := sp[5];
    G := LoadMat(fname, r, n);
    assert Rank(G) eq r;
    assert VerifyHSO(G);
    C := LinearCode(G);
    Cconj := LinearCode(Matrix(F, r, n, [ G[i,j]^5 : j in [1..n], i in [1..r] ]));
    ChermDual := Dual(Cconj);
    assert C subset ChermDual;
    dperp := MinimumWeight(ChermDual);
    assert dperp eq d;
    Q := QuantumCode(C : Hermitian := true);
    assert Length(Q) eq n and Dimension(Q) eq k;
    printf "[MAGMA PASS] [[%o, %o, %o]]_5 | [%o, %o]_25 HSO verified\n", n, k, dperp, n, r;
end for;
print "ALL 14 GF(25) QUANTUM STABILIZER CODES VERIFIED IN MAGMA.";
quit;
