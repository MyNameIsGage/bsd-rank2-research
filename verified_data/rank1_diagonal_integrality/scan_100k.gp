{
E = ellinit([0, 1, 1, -2, 0]);
K139 = bnfinit(y^2 + 139);
n_ord = 0; n_ss = 0; n_split_ord = 0; n_irreg = 0; n_split_reg = 0;
anom_reg = List(); e1_reg = List(); eul_reg = List(); log2_all = List(); logP2 = 0; logQ2 = 0;

forprime(q = 5, 100000,
  if(q == 389, next);
  my(ap = ellap(E, q));
  if(ap % q == 0, n_ss++; next);
  n_ord++;
  my(m = q + 1 - ap);
  my(is_anom = (m % q == 0));
  my(is_split = (kronecker(-139, q) == 1));
  my(is_reg = 0);
  if(is_split,
    n_split_ord++;
    my(Pq = idealprimedec(K139, q)[1]);
    if(bnfisprincipal(K139, Pq, 0)[1] == 0,
      n_irreg++;
    ,
      n_split_reg++;
      is_reg = 1;
      if(is_anom, listput(anom_reg, q));
      if((ap - 1) % q == 0 || (ap + 1) % q == 0, listput(e1_reg, [q, ap]));
      if(q % 3 == 1 && (ap^2 + ap + 1) % q == 0, listput(eul_reg, [q, ap]));
    );
  );
  if(!is_anom,
    my(Eq = ellinit([0, 1, 1, -2, 0] * (1 + O(q^3))));
    my(Pm = ellmul(Eq, [0 + O(q^3), 0 + O(q^3)], m));
    my(Qm = ellmul(Eq, [1 + O(q^3), 0 + O(q^3)], m));
    my(vp = if(#Pm == 1, 3, valuation(-Pm[1]/Pm[2], q)));
    my(vq = if(#Qm == 1, 3, valuation(-Qm[1]/Qm[2], q)));
    if(vp >= 2, logP2++);
    if(vq >= 2, logQ2++);
    if(vp >= 2 && vq >= 2, listput(log2_all, [q, vp, vq, is_reg]));
  );
);
print("Scan 389a1 + K=Q(sqrt(-139)) for 5 <= q <= 100,000 (q != 389):");
print("  Good ordinary: ", n_ord, "  Supersingular: ", n_ss);
print("  Split ordinary: ", n_split_ord, "  Irregular (chi(q)=1): ", n_irreg, "  Split regular: ", n_split_reg);
print("  Anomalous (split reg): ", #anom_reg, " -> ", Vec(anom_reg));
print("  E_1(f)=0 (split reg, a_q=+-1): ", #e1_reg, " -> ", Vec(e1_reg));
print("  CM adjoint Euler zero (split reg): ", #eul_reg, " -> ", Vec(eul_reg));
print("  Single log vanishing v_q(logP)>=2: ", logP2, "  v_q(logQ)>=2: ", logQ2);
print("  Double formal-log vanishing v_q(Log_q(P^Q))>=2: ", #log2_all, " -> ", Vec(log2_all));
}
quit;
