"""reg.q's answers against the standard Python libraries.
Tikhonov against scikit-learn's Ridge, Ivanov against cvxpy with the budget as a constraint,
GCV against RidgeCV's own choice. Needs: pip install scikit-learn cvxpy"""
import numpy as np, cvxpy as cp, warnings
warnings.filterwarnings("ignore",message="Solution may be inaccurate")   # we check its answer ourselves
from sklearn.linear_model import Ridge, RidgeCV
from mirror import sim, mom, tik, iv, mor, pick, rss
C,y=sim(200); m=mom(C,y); X=C.T; ok=True
T=dict(solver=cp.CLARABEL,tol_gap_abs=1e-12,tol_gap_rel=1e-12,tol_feas=1e-12)   # tight: an interior-point solver, so ~1e-7 is its floor
def row(name,err,tol):
    global ok; p=err<=tol; ok&=p; print(f'{name:<44}{"PASS" if p else "FAIL"}  {err:.3g}')
for l in (1.,5.,20.,100.):                                   # Tikhonov = ridge, no intercept
    r=Ridge(alpha=l,fit_intercept=False,solver='cholesky').fit(X,y)
    row(f'Tikhonov lambda {l:g} vs sklearn Ridge',abs(r.coef_-tik(m,l)).max(),1e-10)
for rho in (0.8,1.2,1.4):                                    # Ivanov = norm-constrained least squares
    b=cp.Variable(2); cp.Problem(cp.Minimize(cp.sum_squares(X@b-y)),[cp.norm(b,2)<=rho]).solve(**T)
    q,l=iv(m,rho)
    row(f'Ivanov rho {rho:g} vs cvxpy',abs(b.value-q).max(),1e-6)
b=cp.Variable(2); c=[cp.norm(b,2)<=1.4]; cp.Problem(cp.Minimize(cp.sum_squares(X@b-y)),c).solve(**T)
row('cvxpy dual / 2rho = our lambda (rho 1.4)',abs(c[0].dual_value/(2*1.4)-iv(m,1.4)[1])/iv(m,1.4)[1],1e-5)
b=cp.Variable(2); cp.Problem(cp.Minimize(cp.norm(b,2)),[cp.norm(X@b-y,2)<=1800**.5]).solve(**T)
row('Morozov delta^2 1800 vs cvxpy',abs(b.value-mor(m,1800.)[0]).max(),1e-6)
L=2.0**np.arange(-4,11); rc=RidgeCV(alphas=L,fit_intercept=False).fit(X,y)
print(f'{"GCV pick vs RidgeCV (leave-one-out)":<44}ours {pick(m,L):g}, sklearn {rc.alpha_:g}  (different criteria; may differ)')
print('all passed' if ok else 'FAILED'); raise SystemExit(0 if ok else 1)
