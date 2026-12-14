// Standalone Magma Verifier for VerifyHash Release #231
// Verifies all 47 pure HSO elliptic AG codes over GF(64) = F_2[a]/(a^6 + a + 1).
P<x> := PolynomialRing(GF(2));
F<a> := ext<GF(2) | x^6 + x + 1>;
function DecodeElt(v)
    res := F!0;
    for b in [0..5] do
        if ((v div (2^b)) mod 2) eq 1 then
            res +:= a^b;
        end if;
    end for;
    return res;
end function;
function LoadCode(fname, r, n)
    lines := Split(Read(fname), "\n");
    entries := [];
    for L in lines do
        if #L eq 0 or L[1] eq "#" then continue; end if;
        for tok in Split(L, " ") do
            if #tok gt 0 then Append(~entries, DecodeElt(StringToInteger(tok))); end if;
        end for;
    end for;
    return Matrix(F, r, n, entries);
end function;
specs := [
    <"codes/gf64_elliptic_68_58_d5.txt", 68, 5, 5>,
    <"codes/gf64_elliptic_69_59_d5.txt", 69, 5, 5>,
    <"codes/gf64_elliptic_70_60_d5.txt", 70, 5, 5>,
    <"codes/gf64_elliptic_71_61_d5.txt", 71, 5, 5>,
    <"codes/gf64_elliptic_72_62_d5.txt", 72, 5, 5>,
    <"codes/gf64_elliptic_73_63_d5.txt", 73, 5, 5>,
    <"codes/gf64_elliptic_74_64_d5.txt", 74, 5, 5>,
    <"codes/gf64_elliptic_75_65_d5.txt", 75, 5, 5>,
    <"codes/gf64_elliptic_76_66_d5.txt", 76, 5, 5>,
    <"codes/gf64_elliptic_81_71_d5.txt", 81, 5, 5>,
    <"codes/gf64_elliptic_68_56_d6.txt", 68, 6, 6>,
    <"codes/gf64_elliptic_69_57_d6.txt", 69, 6, 6>,
    <"codes/gf64_elliptic_70_58_d6.txt", 70, 6, 6>,
    <"codes/gf64_elliptic_71_59_d6.txt", 71, 6, 6>,
    <"codes/gf64_elliptic_72_60_d6.txt", 72, 6, 6>,
    <"codes/gf64_elliptic_73_61_d6.txt", 73, 6, 6>,
    <"codes/gf64_elliptic_74_62_d6.txt", 74, 6, 6>,
    <"codes/gf64_elliptic_75_63_d6.txt", 75, 6, 6>,
    <"codes/gf64_elliptic_76_64_d6.txt", 76, 6, 6>,
    <"codes/gf64_elliptic_77_65_d6.txt", 77, 6, 6>,
    <"codes/gf64_elliptic_81_69_d6.txt", 81, 6, 6>,
    <"codes/gf64_elliptic_68_54_d7.txt", 68, 7, 7>,
    <"codes/gf64_elliptic_69_55_d7.txt", 69, 7, 7>,
    <"codes/gf64_elliptic_70_56_d7.txt", 70, 7, 7>,
    <"codes/gf64_elliptic_71_57_d7.txt", 71, 7, 7>,
    <"codes/gf64_elliptic_72_58_d7.txt", 72, 7, 7>,
    <"codes/gf64_elliptic_73_59_d7.txt", 73, 7, 7>,
    <"codes/gf64_elliptic_74_60_d7.txt", 74, 7, 7>,
    <"codes/gf64_elliptic_75_61_d7.txt", 75, 7, 7>,
    <"codes/gf64_elliptic_76_62_d7.txt", 76, 7, 7>,
    <"codes/gf64_elliptic_77_63_d7.txt", 77, 7, 7>,
    <"codes/gf64_elliptic_78_64_d7.txt", 78, 7, 7>,
    <"codes/gf64_elliptic_81_67_d7.txt", 81, 7, 7>,
    <"codes/gf64_elliptic_68_52_d8.txt", 68, 8, 8>,
    <"codes/gf64_elliptic_69_53_d8.txt", 69, 8, 8>,
    <"codes/gf64_elliptic_70_54_d8.txt", 70, 8, 8>,
    <"codes/gf64_elliptic_71_55_d8.txt", 71, 8, 8>,
    <"codes/gf64_elliptic_72_56_d8.txt", 72, 8, 8>,
    <"codes/gf64_elliptic_73_57_d8.txt", 73, 8, 8>,
    <"codes/gf64_elliptic_74_58_d8.txt", 74, 8, 8>,
    <"codes/gf64_elliptic_75_59_d8.txt", 75, 8, 8>,
    <"codes/gf64_elliptic_76_60_d8.txt", 76, 8, 8>,
    <"codes/gf64_elliptic_77_61_d8.txt", 77, 8, 8>,
    <"codes/gf64_elliptic_78_62_d8.txt", 78, 8, 8>,
    <"codes/gf64_elliptic_79_63_d8.txt", 79, 8, 8>,
    <"codes/gf64_elliptic_81_65_d8.txt", 81, 8, 8>,
    <"codes/gf64_elliptic_81_63_d9.txt", 81, 9, 9>
];
for s in specs do
    G := LoadCode(s[1], s[3], s[2]);
    assert Rank(G) eq s[3];
    Gconj := Matrix(F, s[3], s[2], [x^8 : x in Eltseq(G)]);
    assert IsZero(G * Transpose(Gconj));
    C := LinearCode(G);
    dperp := MinimumDistance(Dual(C));
    assert dperp eq s[4];
    printf "[PASS] [[%o, %o, %o]]_8 (%o)\n", s[2], s[2]-2*s[3], dperp, s[1];
end for;
print "ALL 47 CODES VERIFIED IN MAGMA.";
quit;
