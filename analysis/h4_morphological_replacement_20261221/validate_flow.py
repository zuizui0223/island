# Independently verify six-guild capacitated flow against linear programming.
import ast,pathlib,numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow
from scipy.optimize import linprog
root=pathlib.Path(__file__).parent
ns=dict(np=np,csr_matrix=csr_matrix,maximum_flow=maximum_flow)
for path,func in [(root.parent/'h4_crossguild_replacement_20261221/refit.py','cross_guild_rescue'),(root/'morphology_flow.py','rescue')]:
    node=next(n for n in ast.parse(path.read_text()).body if isinstance(n,ast.FunctionDef) and n.name==func)
    exec(compile(ast.Module(body=[node],type_ignores=[]),str(path),'exec'),ns)
rng=np.random.default_rng(20261221)
edges=[(i,j) for i in range(6) for j in range(6) if i!=j]
A=np.array([[int(i==k) for i,j in edges] for k in range(6)]+[[int(j==k) for i,j in edges] for k in range(6)])
for _ in range(100):
    d=rng.random(6);c=rng.random(6);e=rng.random((6,6));np.fill_diagonal(e,0)
    b=[(0,min(d[i],c[j])*e[i,j]) for i,j in edges]
    ref=linprog(-np.ones(len(edges)),A_ub=A,b_ub=np.r_[d,c],bounds=b,method='highs')
    assert ref.success and abs(ns['rescue'](d,c,e)+ref.fun)<1e-5
print('100 independent constrained max-flow versus linear-programming checks passed')
