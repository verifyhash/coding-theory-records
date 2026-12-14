// Independent Magma verification script for Release #243:
// Record Quantum Stabilizer Codes over GF(16), GF(25), GF(49), and GF(64).
// Run: magma verify_magma.m

F16<a16> := ext<GF(2) | Polynomial([GF(2) | 1, 1, 0, 0, 1])>;
F25<a25> := ext<GF(5) | Polynomial([GF(5) | 3, 0, 1])>;
F49<a49> := ext<GF(7) | Polynomial([GF(7) | 4, 0, 1])>;
F64<a64> := ext<GF(2) | Polynomial([GF(2) | 1, 1, 0, 0, 0, 0, 1])>;

function DecodeElem(val, p, deg, alpha)
    res := Parent(alpha)!0;
    t := val;
    pow := Parent(alpha)!1;
    for i := 1 to deg do
        res +:= (t mod p) * pow;
        t := t div p;
        pow *:= alpha;
    end for;
    return res;
end function;

procedure CheckCode(fname, F, p, deg, q, alpha, exp_n, exp_r, exp_d)
    lines := Split(Read(fname), "\n");
    rows := [];
    for L in lines do
        if #L eq 0 or L[1] eq "#" then continue; end if;
        toks := Split(L, " ");
        row := [DecodeElem(StringToInteger(tok), p, deg, alpha) : tok in toks | #tok gt 0];
        if #row gt 0 then Append(~rows, row); end if;
    end for;
    assert #rows eq exp_r;
    assert #rows[1] eq exp_n;
    G := Matrix(F, exp_r, exp_n, &cat rows);
    assert Rank(G) eq exp_r;
    Gconj := Matrix(F, exp_r, exp_n, [G[i, j]^q : j in [1..exp_n], i in [1..exp_r]]);
    assert IsZero(G * Transpose(Gconj));
    C := LinearCode(G);
    Cdual := Dual(C);
    d_exact := MinimumWeight(Cdual);
    assert d_exact eq exp_d;
    printf "[MAGMA PASS] %o -> [[%o, %o, %o]]_%o (rank=%o, HSO=true, exact d_perp=%o)\n",
           fname, exp_n, exp_n - 2*exp_r, d_exact, q, exp_r, d_exact;
end procedure;

CheckCode("codes/gf64_g3_100_80_d8.txt", F64, 2, 6, 8, a64, 100, 10, 8);
CheckCode("codes/gf64_g3_100_82_d7.txt", F64, 2, 6, 8, a64, 100, 9, 7);
CheckCode("codes/gf16_amds_28_18_d5.txt", F16, 2, 4, 4, a16, 28, 5, 5);
CheckCode("codes/gf16_amds_29_19_d5.txt", F16, 2, 4, 4, a16, 29, 5, 5);
CheckCode("codes/gf16_amds_32_22_d5.txt", F16, 2, 4, 4, a16, 32, 5, 5);
CheckCode("codes/gf25_amds_42_32_d5.txt", F25, 5, 2, 5, a25, 42, 5, 5);
CheckCode("codes/gf25_amds_43_33_d5.txt", F25, 5, 2, 5, a25, 43, 5, 5);
CheckCode("codes/gf25_amds_44_34_d5.txt", F25, 5, 2, 5, a25, 44, 5, 5);
CheckCode("codes/gf25_amds_45_35_d5.txt", F25, 5, 2, 5, a25, 45, 5, 5);
CheckCode("codes/gf25_amds_46_36_d5.txt", F25, 5, 2, 5, a25, 46, 5, 5);
CheckCode("codes/gf25_amds_47_37_d5.txt", F25, 5, 2, 5, a25, 47, 5, 5);
CheckCode("codes/gf25_amds_50_40_d5.txt", F25, 5, 2, 5, a25, 50, 5, 5);
CheckCode("codes/gf49_amds_67_57_d5.txt", F49, 7, 2, 7, a49, 67, 5, 5);
CheckCode("codes/gf49_amds_68_58_d5.txt", F49, 7, 2, 7, a49, 68, 5, 5);
CheckCode("codes/gf49_amds_69_59_d5.txt", F49, 7, 2, 7, a49, 69, 5, 5);
CheckCode("codes/gf49_amds_70_60_d5.txt", F49, 7, 2, 7, a49, 70, 5, 5);
CheckCode("codes/gf49_amds_71_61_d5.txt", F49, 7, 2, 7, a49, 71, 5, 5);
CheckCode("codes/gf64_amds_82_72_d5.txt", F64, 2, 6, 8, a64, 82, 5, 5);
CheckCode("codes/gf64_amds_83_73_d5.txt", F64, 2, 6, 8, a64, 83, 5, 5);
CheckCode("codes/gf64_amds_84_74_d5.txt", F64, 2, 6, 8, a64, 84, 5, 5);
CheckCode("codes/gf64_amds_85_75_d5.txt", F64, 2, 6, 8, a64, 85, 5, 5);
CheckCode("codes/gf64_amds_86_76_d5.txt", F64, 2, 6, 8, a64, 86, 5, 5);
print "ALL 22 CODES VERIFIED IN MAGMA.";
quit;
