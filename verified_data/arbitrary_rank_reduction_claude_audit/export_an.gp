\\ Export a_n (n <= NA) and period/Atkin-Lehner data for 234446a1 to the scratchpad.
\\ Usage: gp -q -f export_an.gp   (writes $SP/an.txt and prints curve data)
default(parisizemax, 8000000000);
default(realprecision, 38);
E = ellinit([1,-1,0,-79,289]);
NA = 48000000;
t0 = getabstime();
v = ellan(E, NA);
print("ellan ms: ", getabstime()-t0);
f = "C:/Users/BanyAI/AppData/Local/Temp/claude/s/780902897901/scratchpad/an.txt";
CH = 1000000;
for(k = 0, NA\CH - 1, write(f, Vecsmall(v[k*CH+1 .. (k+1)*CH])));
print("write ms: ", getabstime()-t0);
print("omega = ", E.omega);
print("disc sign = ", sign(E.disc), "  root number = ", ellrootno(E));
print("a_2 = ", ellap(E,2), "  a_117223 = ", ellap(E,117223));
print("ellanalyticrank = ", ellanalyticrank(E));
quit
