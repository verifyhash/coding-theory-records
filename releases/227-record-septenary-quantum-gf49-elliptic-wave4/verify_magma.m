// Standalone Magma Verifier for VerifyHash Release #227
// Verifies all 37 pure HSO elliptic AG codes over GF(49) = F_7[i]/(i^2 + 1).
P<x> := PolynomialRing(GF(7));
F<i> := ext<GF(7) | x^2 + 1>;
function DecodeElt(a)
    return F!((a mod 7) + (a div 7)*i);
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
    <"codes/gf49_elliptic_53_43_d5.txt", 53, 5, 5>,
    <"codes/gf49_elliptic_54_44_d5.txt", 54, 5, 5>,
    <"codes/gf49_elliptic_55_45_d5.txt", 55, 5, 5>,
    <"codes/gf49_elliptic_56_46_d5.txt", 56, 5, 5>,
    <"codes/gf49_elliptic_57_47_d5.txt", 57, 5, 5>,
    <"codes/gf49_elliptic_58_48_d5.txt", 58, 5, 5>,
    <"codes/gf49_elliptic_59_49_d5.txt", 59, 5, 5>,
    <"codes/gf49_elliptic_60_50_d5.txt", 60, 5, 5>,
    <"codes/gf49_elliptic_61_51_d5.txt", 61, 5, 5>,
    <"codes/gf49_elliptic_62_52_d5.txt", 62, 5, 5>,
    <"codes/gf49_elliptic_63_53_d5.txt", 63, 5, 5>,
    <"codes/gf49_elliptic_64_54_d5.txt", 64, 5, 5>,
    <"codes/gf49_elliptic_53_41_d6.txt", 53, 6, 6>,
    <"codes/gf49_elliptic_54_42_d6.txt", 54, 6, 6>,
    <"codes/gf49_elliptic_55_43_d6.txt", 55, 6, 6>,
    <"codes/gf49_elliptic_56_44_d6.txt", 56, 6, 6>,
    <"codes/gf49_elliptic_57_45_d6.txt", 57, 6, 6>,
    <"codes/gf49_elliptic_58_46_d6.txt", 58, 6, 6>,
    <"codes/gf49_elliptic_59_47_d6.txt", 59, 6, 6>,
    <"codes/gf49_elliptic_60_48_d6.txt", 60, 6, 6>,
    <"codes/gf49_elliptic_61_49_d6.txt", 61, 6, 6>,
    <"codes/gf49_elliptic_62_50_d6.txt", 62, 6, 6>,
    <"codes/gf49_elliptic_63_51_d6.txt", 63, 6, 6>,
    <"codes/gf49_elliptic_64_52_d6.txt", 64, 6, 6>,
    <"codes/gf49_elliptic_53_39_d7.txt", 53, 7, 7>,
    <"codes/gf49_elliptic_54_40_d7.txt", 54, 7, 7>,
    <"codes/gf49_elliptic_55_41_d7.txt", 55, 7, 7>,
    <"codes/gf49_elliptic_56_42_d7.txt", 56, 7, 7>,
    <"codes/gf49_elliptic_57_43_d7.txt", 57, 7, 7>,
    <"codes/gf49_elliptic_58_44_d7.txt", 58, 7, 7>,
    <"codes/gf49_elliptic_59_45_d7.txt", 59, 7, 7>,
    <"codes/gf49_elliptic_60_46_d7.txt", 60, 7, 7>,
    <"codes/gf49_elliptic_61_47_d7.txt", 61, 7, 7>,
    <"codes/gf49_elliptic_62_48_d7.txt", 62, 7, 7>,
    <"codes/gf49_elliptic_63_49_d7.txt", 63, 7, 7>,
    <"codes/gf49_elliptic_64_50_d7.txt", 64, 7, 7>,
    <"codes/gf49_elliptic_64_48_d8.txt", 64, 8, 8>
];
for s in specs do
    G := LoadCode(s[1], s[3], s[2]);
    assert Rank(G) eq s[3];
    Gconj := Matrix(F, s[3], s[2], [x^7 : x in Eltseq(G)]);
    assert IsZero(G * Transpose(Gconj));
    C := LinearCode(G);
    dperp := MinimumDistance(Dual(C));
    assert dperp eq s[4];
    printf "[PASS] [[%o, %o, %o]]_7 (%o)\n", s[2], s[2]-2*s[3], dperp, s[1];
end for;
print "ALL 37 CODES VERIFIED IN MAGMA.";
quit;
