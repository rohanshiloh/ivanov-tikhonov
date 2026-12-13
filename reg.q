/ reg.q - Tikhonov and Ivanov regularisation in q. One problem, two dials.
/ A matrix is a list of float COLUMNS, as t`imb`micro already is.
/ Indicators should be centred and scaled first: a penalty on size needs one unit of size.

/ ======================= moments: all that is kept of the data =======================
.reg.eye:{(2#x)#1f,x#0f}
.reg.tr:{sum x@'til count x}
.reg.nrm:{sqrt x mmu x}
.reg.mom:{[C;y] `n`G`c`s!(count y;C mmu flip C;C mmu y;y mmu y)}   / G=A'A  c=A'y  s=y'y
.reg.rss:{[m;b] m[`s]+(b mmu m[`G] mmu b)-2*b mmu m`c}
.reg.ls:{[m] G:m`G; Gi:@[inv;G;{()}];                       / least squares, or 'singular:
  ok:$[count[Gi]<>count G;0b;any(null r)|0w=abs r:raze Gi;0b;    / an inverse that does not give
    1e-8>max abs raze(G mmu Gi)-.reg.eye count G];              / back I to 1e-8 is refused
  if[not ok;'"singular"]; Gi mmu m`c}

/ ======================= Tikhonov: you set the price, lambda =======================
.reg.tik:{[m;l] $[l=0;.reg.ls m;inv[m[`G]+l*.reg.eye count m`c] mmu m`c]}   / lambda 0 goes through the singular check

/ ======================= Ivanov: you set the budget, rho =======================
/ one Newton step on 1/|b(lambda)| = 1/rho; from 0 it climbs and never overshoots
.reg.step:{[m;r;l] P:inv m[`G]+l*.reg.eye count m`c; b:P mmu m`c;
  l+((b mmu b)%b mmu P mmu b)*(.reg.nrm[b]-r)%r}
.reg.newton:{[m;r] first{[m;r;s] l:.reg.step[m;r;s 0]; (l;1+s 1;abs[l-s 0]>1e-14*1|l)}[m;r]/[{x[2]&100>x 1};(0f;0;1b)]}
.reg.iv:{[m;r] if[r<0;'"negative budget"];
  b:.reg.ls m;
  if[r>=.reg.nrm b; :`b`lam!(b;0f)];                       / budget not spent: plain least squares
  if[r=0; :`b`lam!((count b)#0f;0w)];                      / no budget: b=0, at an infinite price
  l:.reg.newton[m;r];
  `b`lam!(.reg.tik[m;l];l)}

/ ======================= Morozov: you set the noise, delta^2 =======================
/ the smallest b whose squared error is delta^2; a Tikhonov point, so bisect on log lambda
.reg.mor:{[m;d2] if[d2<0;'"negative noise"];
  b:.reg.ls m; f:.reg.rss[m;b];                                / f: the least-squares floor
  if[d2<f*1-1e-12;'"infeasible: delta^2 below the least-squares floor"];
  if[d2<=f*1+1e-12; :`b`lam!(b;0f)];                           / at the floor: least squares
  if[d2>=m`s; :`b`lam!((count b)#0f;0w)];                      / b=0 already fits within the noise
  g:{[m;d2;k] d2>.reg.rss[m;.reg.tik[m;exp k]]}[m;d2];         / 1b: lambda still too small
  c:log .reg.tr[m`G]%count b;                                  / start at the scale of G
  hi:{x+2}/[{[g;k](k<700)&g k}[g];c];                          / bracket outward, 2 at a time
  lo:{x-2}/[{[g;k](k>-700)&not g k}[g];c];
  k:{[g;x] h:avg x; $[g h;(h;x 1);(x 0;h)]}[g]/[100;(lo;hi)];
  l:exp avg k; `b`lam!(.reg.tik[m;l];l)}

/ ======================= GCV: the data sets lambda =======================
.reg.gcv:{[m;l] P:inv m[`G]+l*.reg.eye count m`c;
  m[`n]*.reg.rss[m;P mmu m`c]%{x*x}m[`n]-.reg.tr m[`G] mmu P}
.reg.pick:{[m;L] L first iasc .reg.gcv[m]each L}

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
