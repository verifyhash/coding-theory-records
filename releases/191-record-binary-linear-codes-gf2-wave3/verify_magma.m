// Independent Magma verification script for Release 191 (11 binary GF(2) linear codes)
// Run with: magma verify_magma.m
F := GF(2);
function LoadCode(path, n, k)
    lines := Split(Read(path), "\n");
    rows := [];
    for L in lines do
        if #L eq 0 or L[1] eq "#" then continue; end if;
        Append(~rows, [L[i] eq "1" select F!1 else F!0 : i in [1..n]]);
    end for;
    assert #rows eq k;
    M := Matrix(F, k, n, &cat rows);
    return LinearCode(M);
end function;

specs := [*
    <"codes/gf2_n227_k17_d97.txt", 227, 17, 97, 437>,
    <"codes/gf2_n228_k17_d98.txt", 228, 17, 98, 2380>,
    <"codes/gf2_n228_k18_d97.txt", 228, 18, 97, 823>,
    <"codes/gf2_n229_k18_d98.txt", 229, 18, 98, 4314>,
    <"codes/gf2_n244_k22_d97.txt", 244, 22, 97, 588>,
    <"codes/gf2_n245_k22_d98.txt", 245, 22, 98, 4640>,
    <"codes/gf2_n246_k22_d98.txt", 246, 22, 98, 948>,
    <"codes/gf2_n248_k22_d99.txt", 248, 22, 99, 22>,
    <"codes/gf2_n249_k22_d100.txt", 249, 22, 100, 5130>,
    <"codes/gf2_n248_k23_d97.txt", 248, 23, 97, 303>,
    <"codes/gf2_n249_k23_d98.txt", 249, 23, 98, 1964>
*];

for s in specs do
    C := LoadCode(s[1], s[2], s[3]);
    assert Dimension(C) eq s[3];
    d := MinimumDistance(C);
    A_d := #Words(C, d);
    printf "[MAGMA] %o : [%o, %o, %o] A_d=%o (expected d=%o, A_d=%o)\n", s[1], s[2], s[3], d, A_d, s[4], s[5];
    assert d eq s[4] and A_d eq s[5];
end for;
print "ALL 11/11 CODES VERIFIED IN MAGMA!";
quit;
