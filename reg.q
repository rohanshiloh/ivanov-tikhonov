/ reg.q - Tikhonov and Ivanov regularisation in q. One problem, two dials.
/ A matrix is a list of float COLUMNS, as t`imb`micro already is.
/ Indicators should be centred and scaled first: a penalty on size needs one unit of size.

/ ======================= moments: all that is kept of the data =======================
.reg.eye:{(2#x)#1f,x#0f}
.reg.nrm:{sqrt x mmu x}
.reg.mom:{[C;y] `n`G`c`s!(count y;C mmu flip C;C mmu y;y mmu y)}   / G=A'A  c=A'y  s=y'y
.reg.rss:{[m;b] m[`s]+(b mmu m[`G] mmu b)-2*b mmu m`c}

/ ======================= Tikhonov: you set the price, lambda =======================
.reg.tik:{[m;l] inv[m[`G]+l*.reg.eye count m`c] mmu m`c}

/ ======================= Ivanov: you set the budget, rho =======================
/ one Newton step on 1/|b(lambda)| = 1/rho
.reg.step:{[m;r;l] P:inv m[`G]+l*.reg.eye count m`c; b:P mmu m`c;
  l+((b mmu b)%b mmu P mmu b)*(.reg.nrm[b]-r)%r}
.reg.iv:{[m;r] b:.reg.tik[m;0f];
  if[any null b;'"singular"];                              / 0n sorts below everything: catch it here
  if[r>=.reg.nrm b; :`b`lam!(b;0f)];                       / budget not spent: plain least squares
  l:.reg.step[m;r]/[20;0f];
  `b`lam!(.reg.tik[m;l];l)}

/ ======================= on the tickerplant: moments per sym =======================
.reg.xs:`imb`micro; .reg.y:`ret
.reg.M:(enlist`)!enlist(::)                                / sym -> moments, after a sentinel
.reg.add:{[s;m] .reg.M[s]:$[s in key .reg.M;.reg.M[s]+m;m];}
.reg.upd:{[x] g:group x`sym;
  {[x;s;i] r:x i; .reg.add[s;.reg.mom[r .reg.xs;r .reg.y]]}[x]'[key g;value g];}

/ ======================= lab data: a fixed generator, so every machine gets the same digits ===
.reg.u:{[s;n] (1_n{(16807*x)mod 2147483647}\s)%2147483647}
.reg.z:{[s;n] u:.reg.u[s;2*n]; sqrt[-2*log n#u]*cos 2*acos[-1]*n _ u}
.reg.sim:{[n] z:n cut .reg.z[42;3*n]; a:z 0; b:a+.2*z 1;   / true weights: 1 and 1
  ([] sym:n#`ABC; imb:a; micro:b; ret:a+b+3*z 2)}
