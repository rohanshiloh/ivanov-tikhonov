/ dump.q - the tests. Run: q dump.q
system"l reg.q";
.t.F:0;
.t.err:{[f;x;msg] r:@[f;x;{x}]; $[10h=type r;$[r like msg;0f;1f];1f]}   / 0 if f signals msg
.t.md:{[a;b] max abs raze(raze a[`G]-b`G;a[`c]-b`c;a[`s]-b`s;"f"$a[`n]-b`n)}
.t.run:{[name;f;tol] r:@[{(1b;x[])};f;{(0b;x)}]; e:$[r 0;@[{$[0>type x;"f"$x;0w]};r 1;{0w}];0w]; p:(e<=tol)&not null e;
  .t.F+:not p; -1 (46$name),$[p;"PASS  ";"FAIL  "],$[r 0;string e;"'",r 1];}
t:.reg.sim 200; m:.reg.mom[t`imb`micro;t`ret]; r:.reg.iv[m;1.4]; b:r`b;
.t.run["lambda 0 is lsq";{max abs .reg.tik[m;0f]-first enlist[t`ret]lsq t`imb`micro};1e-9];
.t.run["Ivanov spends its budget";{abs 1.4-.reg.nrm b};1e-9];
.t.run["stationarity: (G+lam I)b = c";{max abs((m[`G]mmu b)+b*r`lam)-m`c};1e-8];
.t.run["lambda for rho 1.4";{abs 4.980641639-r`lam};1e-6];
.t.run["slack budget gives lambda 0";{.reg.iv[m;10f]`lam};0f];
.t.run["rss from moments";{e:t[`ret]-sum b*t`imb`micro; abs(e mmu e)-.reg.rss[m;b]};1e-8];
.t.run["shadow price: d rss / d rho^2 = -lam";{f:{.reg.rss[m;.reg.iv[m;sqrt x]`b]};
  abs r[`lam]+(f[1.961]-f 1.959)%.002};1e-3];
.t.run["partitions merge by +";{k:(+/){.reg.mom[x`imb`micro;x`ret]}each 50 cut t;
  max abs .reg.iv[k;1.4][`b]-b};1e-9];
.t.run["subscriber, per sym";{.reg.upd each 50 cut t; max abs .reg.iv[.reg.M`ABC;1.4][`b]-b};1e-9];
.t.run["Morozov meets the noise";{abs 1800-.reg.rss[m;.reg.mor[m;1800f]`b]};1e-6];
.t.run["Morozov lambda for delta^2 1800";{abs 61.84683609-.reg.mor[m;1800f]`lam};1e-5];
.t.run["Morozov at the exact floor: lsq, lambda 0";{f:.reg.rss[m;.reg.tik[m;0f]]; r:.reg.mor[m;f];
  max abs(r[`b]-.reg.tik[m;0f]),r`lam};0f];
.t.run["Morozov below the floor is refused";{.t.err[.reg.mor[m];1700f;"infeasible*"]};0f];
.t.run["Morozov at delta^2 = y'y gives b = 0";{r:.reg.mor[m;m`s]; $[0w=r`lam;max abs r`b;1f]};0f];
.t.run["Morozov on rescaled data: lambda scales too";{k:@[m;`G`c`s;*;1e12]; abs -1+.reg.mor[k;1e12*1800f][`lam]%1e12*.reg.mor[m;1800f]`lam};1e-9];
.t.run["Ivanov zero budget gives b = 0";{r:.reg.iv[m;0f]; $[0w=r`lam;max abs r`b;1f]};0f];
.t.run["negative budget is refused";{.t.err[.reg.iv[m];-1f;"negative*"]};0f];
.t.run["negative delta^2 is refused";{.t.err[.reg.mor[m];-1f;"negative*"]};0f];
.t.run["round trips: budget -> price -> budget";{max{r:.reg.iv[m;x]; abs[x-.reg.nrm r`b]|max abs .reg.tik[m;r`lam]-r`b}each .2 .6 1 1.4 1.8 2.1};1e-9];
.t.run["uneven partitions, any grouping or order";{p:{.reg.mom[x`imb`micro;x`ret]}each 0 7 50 51 133 cut t;
  max .t.md[m]each((+/)reverse p;(p[0]+p 3)+p[1]+p[2]+p 4)};1e-9];
.t.run["GCV from moments = GCV from the hat matrix";{A:(1 2 3 4 5f;2 1 0 1 3f); v:1 0 2 1 3f; l:.7; k:.reg.mom[A;v];
  H:flip[A] mmu inv[k[`G]+l*.reg.eye 2] mmu A; e:v-H mmu v; abs .reg.gcv[k;l]-5*(e mmu e)%{x*x}5-.reg.tr H};1e-12];
.t.run["rank-deficient design is refused";{k:.reg.mom[(t`imb;2*t`imb);t`ret]; .t.err[.reg.iv[k];1f;"singular"]};0f];
.t.run["tik at lambda 0 refuses a singular design";{k:.reg.mom[(t`imb;2*t`imb);t`ret]; .t.err[.reg.tik[k];0f;"singular"]};0f];
.t.run["Morozov on tiny-scale data: floor is relative";{k:@[m;`G`c`s;*;1e-12]; r:.reg.mor[k;1e-12*1790f];
  $[r[`lam]>0;abs -1+.reg.rss[k;r`b]%1e-12*1790;1f]};1e-9];
.t.run["zero response gives b = 0";{k:.reg.mom[t`imb`micro;200#0f]; max abs .reg.iv[k;1f][`b],.reg.mor[k;0f]`b};0f];
.t.run["push-through: (G+lI)^-1 A' = A'(AA'+lI)^-1";{M:(1 2 3 4 5f;2 1 0 1 3f); l:.7;
  max abs raze(inv[(M mmu flip M)+l*.reg.eye 2] mmu M)-M mmu inv[(flip[M] mmu M)+l*.reg.eye 5]};1e-12];
.t.run["elastic net with l1 = 0 is ridge";{max abs .reg.enet[m;0f;20f][`b]-.reg.tik[m;20f]};1e-9];
.t.run["lasso drops imb: l1 10 gives (0, 1.647)";{max abs 0 1.647003291-.reg.lasso[m;10f]`b};1e-8];
.t.run["elastic net keeps both: (0.581, 1.000)";{max abs 0.5811156658 1.000006685-.reg.enet[m;10f;20f]`b};1e-8];
.t.run["lasso KKT conditions hold at l1 400";{b:.reg.lasso[m;400f]`b; g:2*m[`c]-m[`G]mmu b;
  max $[0=b 0;0f|abs[g 0]-400;abs g[0]-400*signum b 0],$[0=b 1;0f|abs[g 1]-400;abs g[1]-400*signum b 1]};1e-8];
.t.run["above l1 = 2 max|c| every weight is 0";{max abs .reg.lasso[m;1.0001*2*max abs m`c]`b};0f];
.t.run["negative penalty is refused";{.t.err[.reg.enet[m;-1f];0f;"negative*"]};0f];
.t.run["impact, day 1: lsq weights";{F:200#.reg.impact 2000; max abs 0.66888144 0.83437368 1.49018847-.reg.tik[.reg.mom[F`spr`vol`rp;F`slip];0f]};1e-7];
.t.run["impact: ridge steadies the spread weight";{D:{.reg.mom[x`spr`vol`rp;x`slip]}each 200 cut .reg.impact 2000;
  L:2 xexp -4+til 15; s:{sdev x[;0]}each(.reg.tik[;0f]each D;{.reg.tik[x;.reg.pick[x;y]]}[;L]each D); max abs s-.28093356 .18643297};1e-7];
.t.run["impact, day 2: Morozov at true noise refused";{F:200#200_.reg.impact 2000;
  .t.err[.reg.mor[.reg.mom[F`spr`vol`rp;F`slip]];800f;"infeasible*"]};0f];
.t.run["alpha: test error, lsq / ridge / lasso";{A:.reg.alpha 5300; T:300#A; V:300_A; tr:.reg.mom[T .reg.ai;T`ret];
  te:.reg.mom[V .reg.ai;V`ret]; e:{[te;b] .reg.rss[te;b]%te`n}te;
  max abs 9.590052366 9.510297957 9.522804038-(e .reg.tik[tr;0f];e .reg.tik[tr;.reg.pick[tr;2 xexp -4+til 15]];e .reg.lasso[tr;100f]`b)};1e-8];
.t.run["GCV picks 8 on powers of two";{abs 8-.reg.pick[m;2 xexp -4+til 15]};0f];
-1 $[.t.F;string[.t.F]," FAILED";"all passed"];
exit .t.F
