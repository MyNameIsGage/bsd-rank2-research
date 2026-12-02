default(parisizemax, 1500000000);
{
my(E = ellinit([0,1,1,-2,0]));
my(P = [0, 0], Q = [1, 0]);
my(lg = log(1 + 107 + O(107^5)));
my(R = ellpadicregulator(E, 107, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 107), vpw = valuation(Rpw, 107), vc = valuation(comb, 107));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 107)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 107)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 107)), -1));
print("PARI|", "389a1", "|", 107, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,1,1,-2,0]));
my(P = [0, 0], Q = [1, 0]);
my(lg = log(1 + 45161 + O(45161^5)));
my(R = ellpadicregulator(E, 45161, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 45161), vpw = valuation(Rpw, 45161), vc = valuation(comb, 45161));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 45161)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 45161)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 45161)), -1));
print("PARI|", "389a1", "|", 45161, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([1,0,0,0,1]));
my(P = [0, 1], Q = [-1, 1]);
my(lg = log(1 + 89 + O(89^5)));
my(R = ellpadicregulator(E, 89, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 89), vpw = valuation(Rpw, 89), vc = valuation(comb, 89));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 89)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 89)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 89)), -1));
print("PARI|", "433a1", "|", 89, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([1,0,0,0,1]));
my(P = [0, 1], Q = [-1, 1]);
my(lg = log(1 + 12671 + O(12671^5)));
my(R = ellpadicregulator(E, 12671, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 12671), vpw = valuation(Rpw, 12671), vc = valuation(comb, 12671));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 12671)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 12671)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 12671)), -1));
print("PARI|", "433a1", "|", 12671, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([1,-1,0,-4,4]));
my(P = [2, 0], Q = [1, 0]);
my(lg = log(1 + 19 + O(19^5)));
my(R = ellpadicregulator(E, 19, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 19), vpw = valuation(Rpw, 19), vc = valuation(comb, 19));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 19)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 19)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 19)), -1));
print("PARI|", "446d1", "|", 19, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([1,-1,0,-4,4]));
my(P = [2, 0], Q = [1, 0]);
my(lg = log(1 + 13829 + O(13829^5)));
my(R = ellpadicregulator(E, 13829, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 13829), vpw = valuation(Rpw, 13829), vc = valuation(comb, 13829));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 13829)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 13829)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 13829)), -1));
print("PARI|", "446d1", "|", 13829, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([1,1,1,-15,16]));
my(P = [2, -2], Q = [4, 4]);
my(lg = log(1 + 1019 + O(1019^5)));
my(R = ellpadicregulator(E, 1019, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 1019), vpw = valuation(Rpw, 1019), vc = valuation(comb, 1019));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 1019)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 1019)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 1019)), -1));
print("PARI|", "563a1", "|", 1019, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([1,1,1,-15,16]));
my(P = [2, -2], Q = [4, 4]);
my(lg = log(1 + 13901 + O(13901^5)));
my(R = ellpadicregulator(E, 13901, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 13901), vpw = valuation(Rpw, 13901), vc = valuation(comb, 13901));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 13901)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 13901)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 13901)), -1));
print("PARI|", "563a1", "|", 13901, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,1,1,-4,2]));
my(P = [1, 0], Q = [0, 1]);
my(lg = log(1 + 79 + O(79^5)));
my(R = ellpadicregulator(E, 79, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 79), vpw = valuation(Rpw, 79), vc = valuation(comb, 79));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 79)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 79)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 79)), -1));
print("PARI|", "571b1", "|", 79, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,1,1,-4,2]));
my(P = [1, 0], Q = [0, 1]);
my(lg = log(1 + 14621 + O(14621^5)));
my(R = ellpadicregulator(E, 14621, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 14621), vpw = valuation(Rpw, 14621), vc = valuation(comb, 14621));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 14621)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 14621)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 14621)), -1));
print("PARI|", "571b1", "|", 14621, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([1,0,0,-4,3]));
my(P = [1, 0], Q = [2, 1]);
my(lg = log(1 + 43 + O(43^5)));
my(R = ellpadicregulator(E, 43, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 43), vpw = valuation(Rpw, 43), vc = valuation(comb, 43));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 43)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 43)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 43)), -1));
print("PARI|", "643a1", "|", 43, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([1,0,0,-4,3]));
my(P = [1, 0], Q = [2, 1]);
my(lg = log(1 + 9257 + O(9257^5)));
my(R = ellpadicregulator(E, 9257, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 9257), vpw = valuation(Rpw, 9257), vc = valuation(comb, 9257));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 9257)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 9257)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 9257)), -1));
print("PARI|", "643a1", "|", 9257, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,0,1,-13,18]));
my(P = [1, 2], Q = [3, 2]);
my(lg = log(1 + 127 + O(127^5)));
my(R = ellpadicregulator(E, 127, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 127), vpw = valuation(Rpw, 127), vc = valuation(comb, 127));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 127)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 127)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 127)), -1));
print("PARI|", "655a1", "|", 127, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,0,1,-13,18]));
my(P = [1, 2], Q = [3, 2]);
my(lg = log(1 + 13309 + O(13309^5)));
my(R = ellpadicregulator(E, 13309, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 13309), vpw = valuation(Rpw, 13309), vc = valuation(comb, 13309));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 13309)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 13309)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 13309)), -1));
print("PARI|", "655a1", "|", 13309, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,0,0,-7,10]));
my(P = [1, 2], Q = [3, 4]);
my(lg = log(1 + 23 + O(23^5)));
my(R = ellpadicregulator(E, 23, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 23), vpw = valuation(Rpw, 23), vc = valuation(comb, 23));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 23)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 23)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 23)), -1));
print("PARI|", "664a1", "|", 23, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,0,0,-7,10]));
my(P = [1, 2], Q = [3, 4]);
my(lg = log(1 + 13619 + O(13619^5)));
my(R = ellpadicregulator(E, 13619, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 13619), vpw = valuation(Rpw, 13619), vc = valuation(comb, 13619));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 13619)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 13619)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 13619)), -1));
print("PARI|", "664a1", "|", 13619, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,-1,1,0,2]));
my(P = [0, 1], Q = [3, 4]);
my(lg = log(1 + 47 + O(47^5)));
my(R = ellpadicregulator(E, 47, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 47), vpw = valuation(Rpw, 47), vc = valuation(comb, 47));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 47)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 47)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 47)), -1));
print("PARI|", "681c1", "|", 47, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,-1,1,0,2]));
my(P = [0, 1], Q = [3, 4]);
my(lg = log(1 + 12289 + O(12289^5)));
my(R = ellpadicregulator(E, 12289, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 12289), vpw = valuation(Rpw, 12289), vc = valuation(comb, 12289));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 12289)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 12289)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 12289)), -1));
print("PARI|", "681c1", "|", 12289, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,1,1,-12,12]));
my(P = [3, 3], Q = [1, 1]);
my(lg = log(1 + 43 + O(43^5)));
my(R = ellpadicregulator(E, 43, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 43), vpw = valuation(Rpw, 43), vc = valuation(comb, 43));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 43)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 43)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 43)), -1));
print("PARI|", "707a1", "|", 43, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,1,1,-12,12]));
my(P = [3, 3], Q = [1, 1]);
my(lg = log(1 + 11969 + O(11969^5)));
my(R = ellpadicregulator(E, 11969, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 11969), vpw = valuation(Rpw, 11969), vc = valuation(comb, 11969));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 11969)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 11969)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 11969)), -1));
print("PARI|", "707a1", "|", 11969, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,-1,1,-2,0]));
my(P = [0, 0], Q = [-1, 0]);
my(lg = log(1 + 61 + O(61^5)));
my(R = ellpadicregulator(E, 61, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 61), vpw = valuation(Rpw, 61), vc = valuation(comb, 61));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 61)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 61)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 61)), -1));
print("PARI|", "709a1", "|", 61, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,-1,1,-2,0]));
my(P = [0, 0], Q = [-1, 0]);
my(lg = log(1 + 14851 + O(14851^5)));
my(R = ellpadicregulator(E, 14851, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 14851), vpw = valuation(Rpw, 14851), vc = valuation(comb, 14851));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 14851)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 14851)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 14851)), -1));
print("PARI|", "709a1", "|", 14851, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([1,0,1,-5,0]));
my(P = [-1, 2], Q = [3, 2]);
my(lg = log(1 + 47 + O(47^5)));
my(R = ellpadicregulator(E, 47, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 47), vpw = valuation(Rpw, 47), vc = valuation(comb, 47));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 47)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 47)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 47)), -1));
print("PARI|", "718b1", "|", 47, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([1,0,1,-5,0]));
my(P = [-1, 2], Q = [3, 2]);
my(lg = log(1 + 13679 + O(13679^5)));
my(R = ellpadicregulator(E, 13679, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 13679), vpw = valuation(Rpw, 13679), vc = valuation(comb, 13679));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 13679)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 13679)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 13679)), -1));
print("PARI|", "718b1", "|", 13679, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([1,0,1,-3,2]));
my(P = [1, 0], Q = [-1, 2]);
my(lg = log(1 + 11 + O(11^5)));
my(R = ellpadicregulator(E, 11, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 11), vpw = valuation(Rpw, 11), vc = valuation(comb, 11));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 11)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 11)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 11)), -1));
print("PARI|", "794a1", "|", 11, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([1,0,1,-3,2]));
my(P = [1, 0], Q = [-1, 2]);
my(lg = log(1 + 14741 + O(14741^5)));
my(R = ellpadicregulator(E, 14741, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 14741), vpw = valuation(Rpw, 14741), vc = valuation(comb, 14741));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 14741)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 14741)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 14741)), -1));
print("PARI|", "794a1", "|", 14741, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,1,1,1,6]));
my(P = [4, 9], Q = [-3/4, 15/8]);
my(lg = log(1 + 239 + O(239^5)));
my(R = ellpadicregulator(E, 239, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 239), vpw = valuation(Rpw, 239), vc = valuation(comb, 239));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 239)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 239)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 239)), -1));
print("PARI|", "817a1", "|", 239, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,1,1,1,6]));
my(P = [4, 9], Q = [-3/4, 15/8]);
my(lg = log(1 + 12743 + O(12743^5)));
my(R = ellpadicregulator(E, 12743, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 12743), vpw = valuation(Rpw, 12743), vc = valuation(comb, 12743));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 12743)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 12743)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 12743)), -1));
print("PARI|", "817a1", "|", 12743, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,0,0,-4,1]));
my(P = [0, 1], Q = [2, 1]);
my(lg = log(1 + 389 + O(389^5)));
my(R = ellpadicregulator(E, 389, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 389), vpw = valuation(Rpw, 389), vc = valuation(comb, 389));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 389)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 389)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 389)), -1));
print("PARI|", "916c1", "|", 389, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,0,0,-4,1]));
my(P = [0, 1], Q = [2, 1]);
my(lg = log(1 + 14057 + O(14057^5)));
my(R = ellpadicregulator(E, 14057, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 14057), vpw = valuation(Rpw, 14057), vc = valuation(comb, 14057));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 14057)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 14057)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 14057)), -1));
print("PARI|", "916c1", "|", 14057, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,0,0,-19,34]));
my(P = [1, 4], Q = [3, 2]);
my(lg = log(1 + 313 + O(313^5)));
my(R = ellpadicregulator(E, 313, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 313), vpw = valuation(Rpw, 313), vc = valuation(comb, 313));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 313)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 313)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 313)), -1));
print("PARI|", "944e1", "|", 313, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,0,0,-19,34]));
my(P = [1, 4], Q = [3, 2]);
my(lg = log(1 + 14957 + O(14957^5)));
my(R = ellpadicregulator(E, 14957, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 14957), vpw = valuation(Rpw, 14957), vc = valuation(comb, 14957));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 14957)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 14957)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 14957)), -1));
print("PARI|", "944e1", "|", 14957, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,-1,1,-5,-3]));
my(P = [-1, 0], Q = [-3/4, -3/8]);
my(lg = log(1 + 503 + O(503^5)));
my(R = ellpadicregulator(E, 503, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 503), vpw = valuation(Rpw, 503), vc = valuation(comb, 503));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 503)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 503)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 503)), -1));
print("PARI|", "997b1", "|", 503, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,-1,1,-5,-3]));
my(P = [-1, 0], Q = [-3/4, -3/8]);
my(lg = log(1 + 12611 + O(12611^5)));
my(R = ellpadicregulator(E, 12611, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 12611), vpw = valuation(Rpw, 12611), vc = valuation(comb, 12611));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 12611)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 12611)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 12611)), -1));
print("PARI|", "997b1", "|", 12611, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,-1,1,-24,54]));
my(P = [3, 0], Q = [1, 5]);
my(lg = log(1 + 83 + O(83^5)));
my(R = ellpadicregulator(E, 83, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 83), vpw = valuation(Rpw, 83), vc = valuation(comb, 83));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 83)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 83)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 83)), -1));
print("PARI|", "997c1", "|", 83, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
{
my(E = ellinit([0,-1,1,-24,54]));
my(P = [3, 0], Q = [1, 5]);
my(lg = log(1 + 14423 + O(14423^5)));
my(R = ellpadicregulator(E, 14423, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, 14423), vpw = valuation(Rpw, 14423), vc = valuation(comb, 14423));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), 14423)), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), 14423)), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), 14423)), -1));
print("PARI|", "997c1", "|", 14423, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}
quit;
