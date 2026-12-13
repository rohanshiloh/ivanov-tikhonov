/ reg.q - Tikhonov and Ivanov regularisation in q. One problem, two dials.
/ A matrix is a list of float COLUMNS, as t`imb`micro already is.
/ Indicators should be centred and scaled first: a penalty on size needs one unit of size.

/ Every solver here works from four numbers about the data, the moments m (see .reg.mom),
/ never from the rows themselves. That is why each sym needs only a 2x2 matrix, a 2-vector
/ and two atoms, however many fills arrive, and why shards and HDB dates merge with +.

/ Each solver returns `b`lam!(weights;lambda). lambda is the price the answer pays:
/   0   - the penalty or constraint did nothing: plain least squares
/   0w  - an infinite price: b = 0
/ Errors: 'singular, 'negative budget, 'negative noise, 'infeasible: ...

/ ======================= moments: all that is kept of the data =======================
/ eye n: the n x n identity      tr X: trace, the sum of the diagonal      nrm v: Euclidean length
.reg.eye:{(2#x)#1f,x#0f}
.reg.tr:{sum x@'til count x}
.reg.nrm:{sqrt x mmu x}
/ mom[C;y]: the moments of columns C and response y. n rows; G = A'A, the Gram matrix;
/ c = A'y; s = y'y. All four add across batches, so a stream keeps a running sum of them.
.reg.mom:{[C;y] `n`G`c`s!(count y;C mmu flip C;C mmu y;y mmu y)}   / G=A'A  c=A'y  s=y'y
/ rss[m;b]: the squared error |Ab-y|^2 of weights b, expanded so it needs only the moments:
/ y'y + b'A'Ab - 2b'A'y
.reg.rss:{[m;b] m[`s]+(b mmu m[`G] mmu b)-2*b mmu m`c}
/ ls m: ordinary least squares, G^-1 c. The one place G itself is inverted, so the one place
/ that checks it: a singular or near-singular G gives an inverse that is null, infinite, or
/ fails G*G^-1 = I, and is refused rather than returned as nonsense.
.reg.ls:{[m] G:m`G; Gi:@[inv;G;{()}];                       / least squares, or 'singular:
  ok:$[count[Gi]<>count G;0b;any(null r)|0w=abs r:raze Gi;0b;    / an inverse that does not give
    1e-8>max abs raze(G mmu Gi)-.reg.eye count G];              / back I to 1e-8 is refused
  if[not ok;'"singular"]; Gi mmu m`c}

/ ======================= Tikhonov: you set the price, lambda =======================
/ tik[m;l]: the Tikhonov (ridge) weights at price l: (G + l I)^-1 c.
/ Minimises |Ab-y|^2 + l|b|^2. G + l I is invertible for any l > 0, however collinear the data.
.reg.tik:{[m;l] $[l=0;.reg.ls m;inv[m[`G]+l*.reg.eye count m`c] mmu m`c]}   / lambda 0 goes through the singular check

/ ======================= Ivanov: you set the budget, rho =======================
/ Ivanov fixes the size, |b| <= rho, and finds the price lambda that makes it bind.
/ |b(lambda)| falls as lambda rises, so each rho below the least-squares size has one lambda.
/ step[m;r;l]: one Newton step on 1/|b(lambda)| = 1/rho. 1/|b| is nearly straight in lambda,
/ increasing and concave, so from lambda = 0 Newton climbs to the root and never overshoots.
/ P = (G + l I)^-1; b'Pb is minus half the derivative of |b|^2 with respect to lambda.
.reg.step:{[m;r;l] P:inv m[`G]+l*.reg.eye count m`c; b:P mmu m`c;
  l+((b mmu b)%b mmu P mmu b)*(.reg.nrm[b]-r)%r}
/ newton[m;r]: repeat step from lambda = 0 until it stops moving (relative 1e-14), at most
/ 100 times. The state is (lambda; steps taken; still moving).
.reg.newton:{[m;r] first{[m;r;s] l:.reg.step[m;r;s 0]; (l;1+s 1;abs[l-s 0]>1e-14*1|l)}[m;r]/[{x[2]&100>x 1};(0f;0;1b)]}
/ iv[m;r]: the Ivanov weights for budget r. Checks, in order: a negative budget is refused;
/ least squares already within budget costs nothing (lambda 0); a zero budget forces b = 0.
.reg.iv:{[m;r] if[r<0;'"negative budget"];
  b:.reg.ls m;
  if[r>=.reg.nrm b; :`b`lam!(b;0f)];                       / budget not spent: plain least squares
  if[r=0; :`b`lam!((count b)#0f;0w)];                      / no budget: b=0, at an infinite price
  l:.reg.newton[m;r];
  `b`lam!(.reg.tik[m;l];l)}

/ ======================= Morozov: you set the noise, delta^2 =======================
/ mor[m;d2]: the smallest b whose squared error is d2, the noise you expect: (n-p) sigma^2
/ or n sigma^2. The answer is a Tikhonov point, and its error rises with lambda, so bisect on
/ log lambda. Cases, in order:
/   d2 < 0                   refused
/   d2 below the floor       refused: no b fits better than least squares
/   d2 at the floor          least squares, lambda 0 (both tests relative to the floor)
/   d2 >= y'y                b = 0 already fits within the noise, lambda 0w
/   otherwise                bracket log lambda outward from the scale of G, then bisect 100 times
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
/ gcv[m;l]: generalised cross-validation, n * rss / (n - tr H)^2, where H = A(G + l I)^-1 A' is
/ the hat matrix and tr H = tr(G (G + l I)^-1), its effective number of parameters. It needs no
/ noise level: it estimates leave-one-out error. pick[m;L]: the l in the list L with least GCV.
.reg.gcv:{[m;l] P:inv m[`G]+l*.reg.eye count m`c;
  m[`n]*.reg.rss[m;P mmu m`c]%{x*x}m[`n]-.reg.tr m[`G] mmu P}
.reg.pick:{[m;L] L first iasc .reg.gcv[m]each L}

/ ======================= beyond the disc: lasso and the elastic net =======================
/ Ridge is Tikhonov with the plain size |b|^2. Lasso prices |b|_1, the sum of absolute weights,
/ and the elastic net prices both:   |Ab-y|^2 + l1 |b|_1 + l2 |b|^2.
/ l1 = 0 is ridge; l2 = 0 is the lasso. The L1 term has a corner at 0, so it can set a weight to
/ exactly zero, and there is no closed form. Coordinate descent solves it one weight at a time.
/ Each step needs only G and c, so it runs from the same moments, and streams per sym like the rest.

/ soft[x;t]: shrink x towards 0 by t, and stop at 0: the L1 term's whole effect on one weight
.reg.soft:{[x;t] signum[x]*0f|abs[x]-t}

/ sweep: one pass over the weights. For weight j, r is c_j less the pull of the other weights;
/ minimising G_jj b_j^2 - 2 r b_j + l1|b_j| + l2 b_j^2 gives b_j = soft[r; l1/2] / (G_jj + l2).
.reg.sweep:{[G;c;l1;l2;b] {[G;c;l1;l2;b;j] r:c[j]-(G[j] mmu b)-G[j;j]*b j;
  b[j]:.reg.soft[r;l1%2]%G[j;j]+l2; b}[G;c;l1;l2]/[b;til count c]}

/ enet[m;l1;l2]: sweep from b = 0 until no weight moves (relative 1e-13), at most 10000 sweeps.
/ The state is (b; sweeps taken; still moving). Above l1 = 2 max|c| every weight is 0.
.reg.enet:{[m;l1;l2] if[(l1<0)|l2<0;'"negative penalty"];
  G:m`G; c:m`c; if[any 0>=l2+G@'til count c;'"zero column"];
  f:.reg.sweep[G;c;l1;l2];
  b:first{[f;s] n:f s 0; (n;1+s 1;(max abs n-s 0)>1e-13*1|max abs n)}[f]/[{x[2]&10000>x 1};((count c)#0f;0;1b)];
  `b`lam1`lam2!(b;l1;l2)}
.reg.lasso:{[m;l1] .reg.enet[m;l1;0f]}

/ ======================= generalised Tikhonov: a penalty matrix =======================
/ gtik[m;l;P]: minimise |Ab-y|^2 + l b'Pb, with P = G'G for a penalty operator G (Gamma).
/ P = I is ridge. P built from second differences (d2) penalises roughness (second differences across knots), not size.
.reg.gtik:{[m;l;P] inv[m[`G]+l*P] mmu m`c}
/ d2 k: the (k-2) x k second-difference matrix, rows of 1 -2 1. Its P is flip[D] mmu D.
.reg.d2:{[k] {[k;i] @[k#0f;i+0 1 2;:;1 -2 1f]}[k]each til k-2}
.reg.pen:{[D] flip[D] mmu D}
/ GCV with a penalty matrix, and the pick over a grid, as .reg.gcv and .reg.pick
.reg.ggcv:{[m;l;P] M:inv m[`G]+l*P; m[`n]*.reg.rss[m;M mmu m`c]%{x*x}m[`n]-.reg.tr m[`G] mmu M}
.reg.gpick:{[m;P;L] L first iasc .reg.ggcv[m;;P]each L}

/ ======================= forgetting: moments that fade =======================
/ decay[m;w]: scale all four moments by w. Folding a batch in as decay[M;w]+mom[batch] weights
/ a batch k batches old by w^k: an exponentially weighted regression, still a fixed set of moments per sym.
.reg.decay:{[m;w] @[m;`n`G`c`s;*;w]}

/ ======================= on the tickerplant: moments per sym =======================
/ Subscribe with upd:{[t;x] if[t=`fill; .reg.upd x]}. Each batch is grouped by sym and its
/ moments added to .reg.M. Fit at any time from .reg.M sym, with any of the solvers above.
/ .reg.xs names the indicator columns and .reg.y the response; change them for other tables.
.reg.xs:`imb`micro; .reg.y:`ret
.reg.M:(enlist`)!enlist(::)                                / sym -> moments, after a sentinel
.reg.add:{[s;m] .reg.M[s]:$[s in key .reg.M;.reg.M[s]+m;m];}
.reg.upd:{[x] g:group x`sym;
  {[x;s;i] r:x i; .reg.add[s;.reg.mom[r .reg.xs;r .reg.y]]}[x]'[key g;value g];}

/ ======================= lab data: a fixed generator, so every machine gets the same digits ===
/ u[s;n]: n uniforms from the Park-Miller generator, seed s. z[s;n]: n standard normals by
/ Box-Muller. sim n: n rows where micro is imb plus a little noise (correlation 0.98), and
/ ret = imb + micro + 3 * noise: true weights 1 and 1, sigma 3. mirror.py draws the same numbers.
.reg.u:{[s;n] (1_n{(16807*x)mod 2147483647}\s)%2147483647}
.reg.z:{[s;n] u:.reg.u[s;2*n]; sqrt[-2*log n#u]*cos 2*acos[-1]*n _ u}
.reg.sim:{[n] z:n cut .reg.z[42;3*n]; a:z 0; b:a+.2*z 1;   / true weights: 1 and 1
  ([] sym:n#`ABC; imb:a; micro:b; ret:a+b+3*z 2)}

/ impact n: n fills for the market-impact lab. spr, vol and rp (root participation) are
/ standardised; spread and vol are correlated at 0.95, as they are in markets. slip is in
/ basis points: 0.5 spr + 1 vol + 1.5 rp + noise with sigma 2. Ten days of 200 fills: 2000.
.reg.impact:{[n] w:n cut .reg.z[7;4*n]; v:w 0; sp:(.95*v)+.3122499*w 1;
  ([] sym:n#`ABC; spr:sp; vol:v; rp:w 2; slip:(.5*sp)+v+(1.5*w 2)+2*w 3)}

/ alpha n: n rows for the alpha lab. ofi1..ofi5 are order-flow imbalance at five book levels,
/ all sharing one factor (correlation 0.86); qi is queue imbalance, sgn the last trade's sign.
/ ret = 0.6 ofi1 + 0.3 ofi2 + 0.4 qi + noise with sigma 3: three of seven indicators matter.
.reg.ai:`ofi1`ofi2`ofi3`ofi4`ofi5`qi`sgn
.reg.alpha:{[n] w:n cut .reg.z[11;9*n]; o:w[0]+/:.4*w 1+til 5; r:(.6*o 0)+(.3*o 1)+(.4*w 6)+3*w 8;
  flip(`sym,.reg.ai,`ret)!(enlist n#`ABC),o,(w 6;w 7;r)}


/ betas n: daily rows for the rolling-beta lab. val and qual are two style factors, correlated
/ 0.9; ret = 1 val + 0.5 qual + noise (sigma 1.5) for the first half, then the betas swap.
.reg.betas:{[n] w:n cut .reg.z[13;4*n]; v:w 0; q:(.9*v)+.4358899*w 1; h:n div 2;
  b1:(h#1f),(n-h)#.5; b2:(h#.5),(n-h)#1f; ([] sym:n#`ABC; val:v; qual:q; ret:(b1*v)+(b2*q)+1.5*w 2)}

/ curve n: n bond yields at maturities from 3 months to 30 years, bunched at the short end.
/ Each row's k1..k12 are linear interpolation weights onto 12 knots, so b is the curve at the
/ knots. The true curve is Nelson-Siegel (ns); the noise is 5 bp.
.reg.kn:.25 .5 1 2 3 5 7 10 15 20 25 30f
.reg.kc:`$"k",'string 1+til 12
.reg.ns:{[t] x:t%2; e:exp neg x; a:(1-e)%x; 4-(1.5*a)-1.2*a-e}
.reg.curve:{[n] tau:.25+29.75*{x*x} .reg.u[17;n]; j:10&.reg.kn bin tau;
  w:(tau-.reg.kn j)%(.reg.kn j+1)-.reg.kn j; A:{[j;w;k]((1-w)*j=k)+w*k=j+1}[j;w]each til 12;
  flip(.reg.kc,`tau`yld)!A,(tau;.reg.ns[tau]+.05*.reg.z[19;n])}

/ hedge n: six hedge instruments. h1, h2, h3 are index futures on one market factor; h4 is a
/ sector fund, partly market; h5 a bond future; h6 a currency, partly tied to the sector.
/ The portfolio is 0.8 h1 + 0.5 h4 + noise (sigma 0.6): two instruments hedge it.
.reg.hc:`h1`h2`h3`h4`h5`h6
.reg.hedge:{[n] w:n cut .reg.z[23;8*n]; mk:w 0;
  H:(mk+.35*w 1;mk+.35*w 2;mk+.6*w 3;(.7*mk)+.7*w 4;w 5;(.5*w 4)+.85*w 6);
  flip(.reg.hc,`port)!H,enlist(.8*H 0)+(.5*H 3)+.6*w 7}
