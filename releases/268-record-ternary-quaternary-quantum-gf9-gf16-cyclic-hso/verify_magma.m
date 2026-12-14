// Standalone Magma verification script for Release #268
// Verifies all 73 explicit pure HSO quantum stabilizer codes over GF(9) and GF(16).

F9<w> := ext<GF(3) | Polynomial([GF(3) | 2, 2, 1])>; // w^2 + 2w + 2 = 0
F16<a> := ext<GF(2) | Polynomial([GF(2) | 1, 1, 0, 0, 1])>; // a^4 + a + 1 = 0

DecodeF9 := function(x)
    return F9!(x mod 3) + (x div 3) * w;
end function;

DecodeF16 := function(x)
    val := F16!0;
    for b in [0..3] do
        if BitwiseAnd(ShiftRight(x, b), 1) eq 1 then
            val +:= a^b;
        end if;
    end for;
    return val;
end function;

LoadMatrix := function(fname, q, r, n)
    lines := Split(Read(fname), "\n");
    rows := [];
    for L in lines do
        if #L eq 0 or L[1] eq "#" then continue; end if;
        toks := Split(L, " ");
        if q eq 3 then
            Append(~rows, [DecodeF9(StringToInteger(t)) : t in toks | #t gt 0]);
        else
            Append(~rows, [DecodeF16(StringToInteger(t)) : t in toks | #t gt 0]);
        end if;
    end for;
    F := (q eq 3) select F9 else F16;
    return Matrix(F, r, n, &cat rows);
end function;

VerifyCode := procedure(fname, q, n, r, d)
    G := LoadMatrix(fname, q, r, n);
    F := BaseRing(G);
    Gconj := Matrix(F, r, n, [G[i, j]^q : j in [1..n], i in [1..r]]);
    assert G * Transpose(Gconj) eq ZeroMatrix(F, r, r);
    assert Rank(G) eq r;
    C := LinearCode(G);
    Cd := Dual(C);
    assert MinimumDistance(Cd) eq d;
    printf "[PASS] %o -> [[%o, %o, %o]]_%o (pure HSO)\n", fname, n, n - 2*r, d, q;
end procedure;

for n in [69..72] do
    VerifyCode(Sprintf("codes/gf9_n%o_r6_d5.txt", n), 3, n, 6, 5);
end for;
for n in [65..100] do
    VerifyCode(Sprintf("codes/gf16_n%o_r7_d6.txt", n), 4, n, 7, 6);
end for;
for n in [66..100] do
    if n eq 67 or n eq 91 then continue; end if;
    VerifyCode(Sprintf("codes/gf16_n%o_r6_d5.txt", n), 4, n, 6, 5);
end for;
print "ALL 73 CODES VERIFIED IN MAGMA.";
