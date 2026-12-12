/ dump.q - the tests. Run: q dump.q
system"l reg.q";
.t.F:0;
.t.run:{[name;f;tol] r:@[{(1b;x[])};f;{(0b;x)}]; e:$[r 0;"f"$r 1;0w]; p:(e<=tol)&not null e;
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
.t.run["Morozov at the floor gives lambda 0";{.reg.mor[m;1700f]`lam};0f];
.t.run["GCV picks 8 on powers of two";{abs 8-.reg.pick[m;2 xexp -4+til 15]};0f];
-1 $[.t.F;string[.t.F]," FAILED";"all passed"];
exit .t.F
