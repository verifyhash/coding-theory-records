// Independent Magma verification script for Release 262
// Verifies rank(H), Hermitian Gram rank c = rank(H * H^dagger), k = n - 2*r + c,
// and exact dual minimum distance d(D^{perp_H}) for all 10 primary EAQECC witnesses.

procedure VerifyEAQECC(fname, q, n_exp, k_exp, d_exp, c_exp)
    if q eq 2 then
        F<w> := GF(4);
        map_elt := [F!0, F!1, w, w^2];
    else
        P<x> := PolynomialRing(GF(3));
        F<w> := ext<GF(3) | x^2 + 1>;
        map_elt := [F!(a + b*w) : b in [0..2], a in [0..2]];
    end if;

    lines := Split(Read(fname), "\n");
    data := [l : l in lines | #l gt 0 and l[1] ne "#"];
    hdr := [StringToInteger(s) : s in Split(data[1], " ") | #s gt 0];
    r := hdr[1]; n := hdr[2];
    assert n eq n_exp;

    entries := [];
    for i in [1..r] do
        vals := [StringToInteger(s) : s in Split(data[1 + i], " ") | #s gt 0];
        for v in vals do Append(~entries, map_elt[v + 1]); end for;
    end for;
    H := Matrix(F, r, n, entries);
    assert Rank(H) eq r;

    H_dag := Transpose(Matrix(F, r, n, [e^q : e in Eltseq(H)]));
    c := Rank(H * H_dag);
    assert c eq c_exp;
    k := n - 2*r + c;
    assert k eq k_exp;

    D := LinearCode(H);
    D_perpH := LinearCode(Matrix(F, r, n, [e^q : e in Eltseq(H)]));
    C := Dual(D_perpH);
    d := MinimumDistance(C);
    assert d eq d_exp;
    printf "[MAGMA OK] [[%o, %o, %o; %o]]_%o (r=%o, h=%o, pure=%o)\n",
           n, k, d, c, q, r, r - c, d eq MinimumDistance(C);
end procedure;

VerifyEAQECC("codes/eaqecc_q2_n35_k26_d4_c1.txt", 2, 35, 26, 4, 1);
VerifyEAQECC("codes/eaqecc_q2_n16_k7_d5_c3.txt",  2, 16,  7, 5, 3);
VerifyEAQECC("codes/eaqecc_q2_n18_k8_d5_c2.txt",  2, 18,  8, 5, 2);
VerifyEAQECC("codes/eaqecc_q2_n22_k9_d5_c1.txt",  2, 22,  9, 5, 1);
VerifyEAQECC("codes/eaqecc_q2_n31_k18_d5_c1.txt", 2, 31, 18, 5, 1);
VerifyEAQECC("codes/eaqecc_q2_n36_k23_d5_c3.txt", 2, 36, 23, 5, 3);
VerifyEAQECC("codes/eaqecc_q2_n16_k4_d6_c2.txt",  2, 16,  4, 6, 2);
VerifyEAQECC("codes/eaqecc_q2_n24_k10_d6_c2.txt", 2, 24, 10, 6, 2);
VerifyEAQECC("codes/eaqecc_q3_n19_k10_d5_c1.txt", 3, 19, 10, 5, 1);
VerifyEAQECC("codes/eaqecc_q3_n20_k11_d5_c1.txt", 3, 20, 11, 5, 1);
print "ALL 10 MAGMA CHECKS PASSED!";
quit;
