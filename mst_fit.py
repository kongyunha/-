from pathlib import Path
import csv
import numpy as np
from scipy.optimize import least_squares

root = Path(__file__).resolve().parent
rng = np.random.default_rng(2026)
protein = 10.0
ligand = np.geomspace(0.5, 5000, 16)

def fraction(kd):
    s = protein + ligand + kd
    return 2 * ligand / (s + np.sqrt(s*s - 4*protein*ligand))

def fit(y):
    # One log KD, three offsets and three amplitudes
    def residual(p):
        pred = p[1:4,None] + p[4:,None]*fraction(np.exp(p[0]))
        return (pred - y).ravel()

    start = np.r_[np.log(100), y[:,0], y[:,-1]-y[:,0]]
    result = least_squares(residual, start)
    if not result.success:
        raise RuntimeError(result.message)
    kd = np.exp(result.x[0])
    return kd, np.sqrt(np.mean(result.fun**2)), y+result.fun.reshape(y.shape)

with (root/'rank.csv').open() as f:
    data = list(csv.DictReader(f))
with (root/'simulated.csv').open('w', newline='') as raw, (
    root/'recovery.csv').open('w', newline='') as out:
    a, b = csv.writer(raw), csv.writer(out)
    a.writerow(['variant','rep','ligand_nM','sim_signal','fit'])
    b.writerow(['variant','input_nM','fit_nM','error_pct','rmse'])
    for row in data:
        name = row['variant']
        if name not in ('parent', 'double', 'N2A', 'L7F'):
            continue
        k = float(row['KD_nM'])
        y = np.array([700,710,690])[:,None] + (
            np.array([90,100,110])[:,None]*fraction(k))
        y += rng.normal(0, 1, y.shape)
        est, rmse, pred = fit(y)
        b.writerow([name,k,round(est,3),round(100*(est/k-1),3),round(rmse,3)])
        for i in range(3):
            for x, obs, val in zip(ligand, y[i], pred[i]):
                a.writerow([name,i+1,x,obs,val])
