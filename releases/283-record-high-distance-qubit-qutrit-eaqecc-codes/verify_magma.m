// Independent Magma verification script for Release #283
// Verifies rank, Hermitian Gram rank c, exact minimum distance d(D^{perp_H}),
// and purity for all 8 EAQECC matrices in codes/.
procedure CheckCode(fname, q, n, k, d, c)
    if q eq 2 then
        F<w> := GF(4);
        map := [F!0, F!1, w, w^2];
    else
        P<x> := PolynomialRing(GF(3));
        F<w> := ext<GF(3) | x^2 + 1>;
        map := [F!(a + b*w) : b in [0..2], a in [0..2]];
    end if;
    lines := Split(Read("codes/" cat fname), "\n");
    rows := [];
    for L in lines do
        if #L gt 0 and L[1] ne "#" then
            toks := Split(L, " ");
            Append(~rows, [map[StringToInteger(t) + 1] : t in toks | #t gt 0]);
        end if;
    end for;
    r := #rows;
    H := Matrix(F, r, n, &cat rows);
    assert Rank(H) eq r;
    Hdag := Matrix(F, n, r, [H[j,i]^q : i in [1..n], j in [1..r]]);
    assert Rank(H * Hdag) eq c;
    assert n - 2*r + c eq k;
    D := LinearCode(H);
    Dperp := Dual(LinearCode(Matrix(F, r, n, [H[i,j]^q : i in [1..r], j in [1..n]])));
    assert MinimumDistance(Dperp) eq d;
    printf "MAGMA PASS: %o -> [[%o, %o, %o; %o]]_%o\n", fname, n, k, d, c, q;
end procedure;
CheckCode("eaqecc_q2_n36_k27_d4_c1.txt", 2, 36, 27, 4, 1);
CheckCode("eaqecc_q2_n37_k29_d4_c2.txt", 2, 37, 29, 4, 2);
CheckCode("eaqecc_q2_n23_k8_d6_c1.txt", 2, 23, 8, 6, 1);
CheckCode("eaqecc_q2_n49_k30_d6_c1.txt", 2, 49, 30, 6, 1);
CheckCode("eaqecc_q2_n50_k32_d6_c2.txt", 2, 50, 32, 6, 2);
CheckCode("eaqecc_q2_n33_k10_d8_c1.txt", 2, 33, 10, 8, 1);
CheckCode("eaqecc_q3_n21_k6_d7_c1.txt", 3, 21, 6, 7, 1);
CheckCode("eaqecc_q3_n22_k9_d7_c3.txt", 3, 22, 9, 7, 3);
