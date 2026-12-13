// Independent Magma CAS verification of the five high-distance GF(4)-linear
// Hermitian self-orthogonal codes in codes/*.txt.
F<w> := GF(4);
map_el := [F!0, F!1, w, w^2];

function LoadHSO(filename, m, n)
    lines := Split(Read(filename), "\n");
    rows := [];
    for line in lines do
        if #line eq 0 or line[1] eq "#" then continue; end if;
        toks := Split(line, " ");
        if #toks eq 0 then continue; end if;
        Append(~rows, [map_el[StringToInteger(t) + 1] : t in toks]);
    end for;
    return Matrix(F, rows);
end function;

function HermConj(G)
    return Matrix(F, [[G[i,j]^2 : j in [1..Ncols(G)]] : i in [1..Nrows(G)]]);
end function;

G := LoadHSO("codes/hso_57_22_dperp11.txt", 22, 57);
assert Nrows(G) eq 22 and Ncols(G) eq 57;
assert Rank(G) eq 22;
assert IsZero(G * Transpose(HermConj(G)));
C_dual := Dual(LinearCode(HermConj(G)));
d_dual := MinimumWeight(C_dual);
printf "[MAGMA] hso_57_22_dperp11: HSO [57,22]_4, d(C^{perp_H}) = %o (expected 11), CRSS [[57,13,%o]]_2\n", d_dual, d_dual;
assert d_dual eq 11;

G := LoadHSO("codes/hso_96_21_dperp9.txt", 21, 96);
assert Nrows(G) eq 21 and Ncols(G) eq 96;
assert Rank(G) eq 21;
assert IsZero(G * Transpose(HermConj(G)));
C_dual := Dual(LinearCode(HermConj(G)));
d_dual := MinimumWeight(C_dual);
printf "[MAGMA] hso_96_21_dperp9: HSO [96,21]_4, d(C^{perp_H}) = %o (expected 9), CRSS [[96,54,%o]]_2\n", d_dual, d_dual;
assert d_dual eq 9;

G := LoadHSO("codes/hso_101_22_dperp9.txt", 22, 101);
assert Nrows(G) eq 22 and Ncols(G) eq 101;
assert Rank(G) eq 22;
assert IsZero(G * Transpose(HermConj(G)));
C_dual := Dual(LinearCode(HermConj(G)));
d_dual := MinimumWeight(C_dual);
printf "[MAGMA] hso_101_22_dperp9: HSO [101,22]_4, d(C^{perp_H}) = %o (expected 9), CRSS [[101,57,%o]]_2\n", d_dual, d_dual;
assert d_dual eq 9;

G := LoadHSO("codes/hso_107_22_dperp9.txt", 22, 107);
assert Nrows(G) eq 22 and Ncols(G) eq 107;
assert Rank(G) eq 22;
assert IsZero(G * Transpose(HermConj(G)));
C_dual := Dual(LinearCode(HermConj(G)));
d_dual := MinimumWeight(C_dual);
printf "[MAGMA] hso_107_22_dperp9: HSO [107,22]_4, d(C^{perp_H}) = %o (expected 9), CRSS [[107,63,%o]]_2\n", d_dual, d_dual;
assert d_dual eq 9;

G := LoadHSO("codes/hso_121_23_dperp9.txt", 23, 121);
assert Nrows(G) eq 23 and Ncols(G) eq 121;
assert Rank(G) eq 23;
assert IsZero(G * Transpose(HermConj(G)));
C_dual := Dual(LinearCode(HermConj(G)));
d_dual := MinimumWeight(C_dual);
printf "[MAGMA] hso_121_23_dperp9: HSO [121,23]_4, d(C^{perp_H}) = %o (expected 9), CRSS [[121,75,%o]]_2\n", d_dual, d_dual;
assert d_dual eq 9;

printf "ALL MAGMA CHECKS PASSED.\n";
quit;
