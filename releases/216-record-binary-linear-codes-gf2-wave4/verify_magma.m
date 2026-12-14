// Independent Magma verification script for Release 216 (18 binary GF(2) linear codes)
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
    <"codes/gf2_n232_k15_d103.txt", 232, 15, 103, 2236>,
    <"codes/gf2_n233_k15_d104.txt", 233, 15, 104, 5056>,
    <"codes/gf2_n233_k16_d103.txt", 233, 16, 103, 4016>,
    <"codes/gf2_n234_k16_d104.txt", 234, 16, 104, 9072>,
    <"codes/gf2_n180_k17_d73.txt", 180, 17, 73, 153>,
    <"codes/gf2_n181_k17_d74.txt", 181, 17, 74, 348>,
    <"codes/gf2_n183_k17_d75.txt", 183, 17, 75, 239>,
    <"codes/gf2_n184_k17_d76.txt", 184, 17, 76, 867>,
    <"codes/gf2_n229_k17_d99.txt", 229, 17, 99, 2710>,
    <"codes/gf2_n230_k17_d100.txt", 230, 17, 100, 6178>,
    <"codes/gf2_n232_k17_d101.txt", 232, 17, 101, 4176>,
    <"codes/gf2_n233_k17_d102.txt", 233, 17, 102, 9540>,
    <"codes/gf2_n230_k18_d99.txt", 230, 18, 99, 4729>,
    <"codes/gf2_n231_k18_d100.txt", 231, 18, 100, 10956>,
    <"codes/gf2_n233_k18_d101.txt", 233, 18, 101, 7328>,
    <"codes/gf2_n234_k18_d102.txt", 234, 18, 102, 16868>,
    <"codes/gf2_n243_k18_d105.txt", 243, 18, 105, 3506>,
    <"codes/gf2_n244_k18_d106.txt", 244, 18, 106, 8102>
*];

for s in specs do
    C := LoadCode(s[1], s[2], s[3]);
    assert Dimension(C) eq s[3];
    d := MinimumDistance(C);
    A_d := #Words(C, d);
    printf "[MAGMA] %o : [%o, %o, %o] A_d=%o (expected d=%o, A_d=%o)\n", s[1], s[2], s[3], d, A_d, s[4], s[5];
    assert d eq s[4] and A_d eq s[5];
end for;
print "ALL 18/18 CODES VERIFIED IN MAGMA!";
quit;
