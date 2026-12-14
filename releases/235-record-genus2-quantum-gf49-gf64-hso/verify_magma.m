// Standalone Magma verification script for Release #235:
// 42 Explicit Maximal Genus-2 HSO Quantum Stabilizer Codes over GF(49) and GF(64).
// Verifies rank r, exact Hermitian self-orthogonality G * G^dagger = 0, and MinimumDistance(Dual(C)) eq d.

P7<t7> := PolynomialRing(GF(7));
F49<a49> := ext<GF(7) | t7^2 + 4>; // a49^2 = 3
P2<t2> := PolynomialRing(GF(2));
F64<a64> := ext<GF(2) | t2^6 + t2 + 1>;

function DecodeGF49(v)
    return F49!(v mod 7) + F49!(v div 7) * a49;
end function;

function DecodeGF64(v)
    res := F64!0;
    for b in [0..5] do
        if BitwiseAnd(ShiftRight(v, b), 1) eq 1 then
            res +:= a64^b;
        end if;
    end for;
    return res;
end function;

procedure VerifyCode(fname, q, n, r, d)
    F := (q eq 7) select F49 else F64;
    lines := Split(Read(fname), "\n");
    rows := [];
    for L in lines do
        if #L eq 0 or L[1] eq "#" then continue; end if;
        vals := [StringToInteger(tok) : tok in Split(L, " ") | #tok gt 0];
        if q eq 7 then
            Append(~rows, [DecodeGF49(v) : v in vals]);
        else
            Append(~rows, [DecodeGF64(v) : v in vals]);
        end if;
    end for;
    assert #rows eq r;
    G := Matrix(F, r, n, &cat rows);
    assert Rank(G) eq r;
    Gconj := Matrix(F, r, n, [G[i,j]^q : j in [1..n], i in [1..r]]);
    assert IsZero(G * Transpose(Gconj));
    C := LinearCode(G);
    D := Dual(C);
    assert MinimumDistance(D) eq d;
    printf "[PASS] %o | [[%o, %o, %o]]_%o | rank=%o HSO=OK d_perp=%o\n", fname, n, n - 2*r, d, q, r, d;
end procedure;

VerifyCode("codes/gf49_g2_67_51_d7.txt", 7, 67, 8, 7);
VerifyCode("codes/gf49_g2_68_52_d7.txt", 7, 68, 8, 7);
VerifyCode("codes/gf49_g2_69_53_d7.txt", 7, 69, 8, 7);
VerifyCode("codes/gf49_g2_70_54_d7.txt", 7, 70, 8, 7);
VerifyCode("codes/gf49_g2_71_55_d7.txt", 7, 71, 8, 7);
VerifyCode("codes/gf49_g2_72_56_d7.txt", 7, 72, 8, 7);
VerifyCode("codes/gf49_g2_73_57_d7.txt", 7, 73, 8, 7);
VerifyCode("codes/gf49_g2_74_58_d7.txt", 7, 74, 8, 7);
VerifyCode("codes/gf49_g2_75_59_d7.txt", 7, 75, 8, 7);
VerifyCode("codes/gf49_g2_76_60_d7.txt", 7, 76, 8, 7);
VerifyCode("codes/gf49_g2_77_61_d7.txt", 7, 77, 8, 7);
VerifyCode("codes/gf49_g2_78_62_d7.txt", 7, 78, 8, 7);
VerifyCode("codes/gf49_g2_78_60_d8.txt", 7, 78, 9, 8);
VerifyCode("codes/gf64_g2_84_68_d7.txt", 8, 84, 8, 7);
VerifyCode("codes/gf64_g2_85_69_d7.txt", 8, 85, 8, 7);
VerifyCode("codes/gf64_g2_86_70_d7.txt", 8, 86, 8, 7);
VerifyCode("codes/gf64_g2_87_71_d7.txt", 8, 87, 8, 7);
VerifyCode("codes/gf64_g2_88_72_d7.txt", 8, 88, 8, 7);
VerifyCode("codes/gf64_g2_89_73_d7.txt", 8, 89, 8, 7);
VerifyCode("codes/gf64_g2_90_74_d7.txt", 8, 90, 8, 7);
VerifyCode("codes/gf64_g2_91_75_d7.txt", 8, 91, 8, 7);
VerifyCode("codes/gf64_g2_92_76_d7.txt", 8, 92, 8, 7);
VerifyCode("codes/gf64_g2_93_77_d7.txt", 8, 93, 8, 7);
VerifyCode("codes/gf64_g2_94_78_d7.txt", 8, 94, 8, 7);
VerifyCode("codes/gf64_g2_95_79_d7.txt", 8, 95, 8, 7);
VerifyCode("codes/gf64_g2_96_80_d7.txt", 8, 96, 8, 7);
VerifyCode("codes/gf64_g2_84_66_d8.txt", 8, 84, 9, 8);
VerifyCode("codes/gf64_g2_85_67_d8.txt", 8, 85, 9, 8);
VerifyCode("codes/gf64_g2_86_68_d8.txt", 8, 86, 9, 8);
VerifyCode("codes/gf64_g2_87_69_d8.txt", 8, 87, 9, 8);
VerifyCode("codes/gf64_g2_88_70_d8.txt", 8, 88, 9, 8);
VerifyCode("codes/gf64_g2_89_71_d8.txt", 8, 89, 9, 8);
VerifyCode("codes/gf64_g2_90_72_d8.txt", 8, 90, 9, 8);
VerifyCode("codes/gf64_g2_91_73_d8.txt", 8, 91, 9, 8);
VerifyCode("codes/gf64_g2_92_74_d8.txt", 8, 92, 9, 8);
VerifyCode("codes/gf64_g2_93_75_d8.txt", 8, 93, 9, 8);
VerifyCode("codes/gf64_g2_94_76_d8.txt", 8, 94, 9, 8);
VerifyCode("codes/gf64_g2_95_77_d8.txt", 8, 95, 9, 8);
VerifyCode("codes/gf64_g2_96_78_d8.txt", 8, 96, 9, 8);
VerifyCode("codes/gf64_g2_97_81_d7.txt", 8, 97, 8, 7);
VerifyCode("codes/gf64_g2_97_79_d8.txt", 8, 97, 9, 8);
VerifyCode("codes/gf64_g2_97_77_d9.txt", 8, 97, 10, 9);
print "ALL 42 MAXIMAL GENUS-2 HSO QUANTUM CODES VERIFIED IN MAGMA!";
