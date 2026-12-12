"""ame_from_rds.py - posterior summaries of the saved AME fits, read with Python (no R needed), with the identified
contrasts between types of tract pairs.

Run:  python3 ame_from_rds.py FITS_DIR OUT_DIR [--drop 100]
  FITS_DIR  ~/safegraph2_data/derived/ame/fits (model<k>_tob.rds from ame_models.R; theta_397.csv one folder up)
  OUT_DIR   Analysis/ame (reads inputs/nodal_covariates.csv); writes
              posterior_draws_py.csv.gz    draws of the regression and variance parameters and of the contrasts
              posterior_summaries_py.csv   median, 95% interval, mean, sd, effective sample size and Geweke z of each
  --drop    saved draws discarded at the start of each chain as further burn-in (default 100, i.e. 1,000 iterations)

Contrasts between types of tract pairs. The type of a pair is fixed by the types of its two tracts, so in the AME
model the coefficient of a type (relative to native-to-native pairs, N2N) trades off against the group means of the
sender effects a and receiver effects b: adding c to the coefficients of all pairs ending in native tracts and
subtracting c from the receiver effects of native tracts leaves every fitted value unchanged. The identified
quantity, used in the paper, is the contrast
    delta_t = beta_t + abar[origin of t] + bbar[destination of t] - (abar[N] + bbar[N]),
the difference in expected latent connectedness between a typical pair of type t and a typical N2N pair, holding
the other covariates fixed. With the draws of a and b kept by ame_models.R (fit$ADRAWS, fit$BDRAWS) it is computed
at every draw; for an older fit without them the group means are fixed at their posterior means and the interval
is only provisional (column exact = False).
ESS and Geweke z follow coda: spectral density at zero from an autoregressive fit chosen by AIC.
Needs numpy and pandas; read_rds.py must be in the same folder.
"""
import sys, os, glob, re, argparse
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from read_rds import read_rds, matrix_frame

NAMES = {1: '(1) Physical', 2: '(2) Economic', 3: '(3) Social', 4: '(4) Control', 5: '(5) Enclave', 6: '(6) Neighborhood'}
ONE_DYAD = {1: 'dist', 2: 'comm'}                # models with a single dyadic covariate, which amen calls '.dyad'
TYPES = ['M2N', 'E2N', 'N2M', 'M2M', 'E2M', 'N2E', 'M2E', 'E2E']


def spec0_ar(x):
    """coda::spectrum0.ar: AR model by Yule-Walker with the order chosen by AIC; spectral density at frequency 0."""
    x = np.asarray(x, float); n = x.size
    xc = x - x.mean()
    if np.allclose(xc, 0):
        return 0.0
    kmax = int(min(n - 1, np.floor(10 * np.log10(n))))
    r = np.array([np.dot(xc[:n - k], xc[k:]) / n for k in range(kmax + 1)])
    phi = np.zeros((kmax + 1, kmax + 1)); v = np.zeros(kmax + 1); v[0] = r[0]
    for k in range(1, kmax + 1):                                     # Levinson-Durbin
        a = (r[k] - np.dot(phi[k - 1, 1:k], r[k - 1:0:-1])) / v[k - 1]
        phi[k, k] = a
        phi[k, 1:k] = phi[k - 1, 1:k] - a * phi[k - 1, k - 1:0:-1]
        v[k] = v[k - 1] * (1 - a * a)
    aic = n * np.log(v) + 2 * np.arange(kmax + 1) + 2
    k = int(np.argmin(aic))
    var_pred = v[k] * n / (n - (k + 1))
    return var_pred / (1 - phi[k, 1:k + 1].sum()) ** 2


def ess(x):
    s = spec0_ar(x)
    return float(len(x)) if s == 0 else len(x) * np.var(x, ddof=1) / s


def geweke(x, f1=0.1, f2=0.5):
    n = len(x); a = x[:int(np.floor(f1 * n))]; b = x[n - int(np.floor(f2 * n)):]
    s = spec0_ar(a) / len(a) + spec0_ar(b) / len(b)
    return np.nan if s <= 0 else (a.mean() - b.mean()) / np.sqrt(s)


def main(fits, out, drop):
    ids = pd.read_csv(os.path.join(fits, '..', 'theta_397.csv'), dtype=str, usecols=[0]).iloc[:, 0].tolist()
    nod = pd.read_csv(os.path.join(out, 'inputs', 'nodal_covariates.csv'), dtype={'tract10': str}).set_index('tract10')
    lab = nod.loc[ids, 'group'].map({'enclave': 'E', 'mixed': 'M', 'native': 'N'}).values
    draws, summ, info = [], [], []
    for p in sorted(glob.glob(os.path.join(fits, 'model[0-9]_tob.rds'))):
        k = int(re.search(r'model(\d+)_', os.path.basename(p)).group(1))
        fit = read_rds(p)
        ch = pd.concat([matrix_frame(fit['BETA']), matrix_frame(fit['VC'])], axis=1)
        ch.columns = [(ONE_DYAD[k] + '.dyad') if (c == '.dyad' and k in ONE_DYAD) else c for c in ch.columns]
        ch = ch.iloc[drop:].reset_index(drop=True)
        exact = None
        if any(t + '.dyad' in ch.columns for t in TYPES):
            if 'ADRAWS' in fit:
                A = fit['ADRAWS'].array()[drop:]; B = fit['BDRAWS'].array()[drop:]
                abar = {g: A[:, lab == g].mean(axis=1) for g in 'EMN'}
                bbar = {g: B[:, lab == g].mean(axis=1) for g in 'EMN'}
                exact = True
            else:
                a = np.asarray(fit['APM'].data); b = np.asarray(fit['BPM'].data)
                abar = {g: np.full(len(ch), a[lab == g].mean()) for g in 'EMN'}
                bbar = {g: np.full(len(ch), b[lab == g].mean()) for g in 'EMN'}
                exact = False
            for g in 'EMN':
                ch['abar_' + g] = abar[g]; ch['bbar_' + g] = bbar[g]
            for t in TYPES:
                raw = ch.pop(t + '.dyad').values
                ch[t + '_raw.dyad'] = raw
                ch[t] = raw + abar[t[0]] + bbar[t[2]] - abar['N'] - bbar['N']
        mins = None
        if 'settings' in fit and 'minutes' in fit['settings']:
            mins = float(fit['settings']['minutes'].data[0])
        info.append('model %d: %d draws kept (first %d dropped), %s minutes%s' % (
            k, len(ch), drop, 'n/a' if mins is None else '%.1f' % mins,
            '' if exact is None else (', contrasts exact' if exact else ', contrasts PROVISIONAL (no a, b draws)')))
        long = ch.melt(ignore_index=False, var_name='parameter', value_name='value')
        long['draw'] = long.index + 1 + drop; long['model'] = k
        draws.append(long[['model', 'draw', 'parameter', 'value']])
        for c in ch.columns:
            x = ch[c].values
            const = np.allclose(x, x[0])
            summ.append(dict(model=k, model_name=NAMES.get(k, str(k)), parameter=c,
                             key=re.sub(r'\.(row|col|dyad|node)$', '', c), median=np.median(x),
                             lo=np.quantile(x, 0.025), hi=np.quantile(x, 0.975), mean=x.mean(), sd=x.std(ddof=1),
                             ess=np.nan if const else ess(x), geweke_z=np.nan if const else geweke(x),
                             exact=exact if c in TYPES else None, minutes=mins, draws=len(x)))
    os.makedirs(out, exist_ok=True)
    pd.concat(draws).to_csv(os.path.join(out, 'posterior_draws_py.csv.gz'), index=False)
    S = pd.DataFrame(summ)
    S.to_csv(os.path.join(out, 'posterior_summaries_py.csv'), index=False)
    print('\n'.join(info))
    keep = ~S.parameter.str.startswith(('abar_', 'bbar_')) & ~S.parameter.str.contains('_raw')
    with pd.option_context('display.width', 160, 'display.max_rows', 300):
        print(S.loc[keep, ['model', 'parameter', 'median', 'lo', 'hi', 'ess', 'geweke_z']].round(3).to_string(index=False))
    main_par = ~S.parameter.str.startswith(('abar_', 'bbar_'))
    print('lowest ESS %.0f; largest |Geweke z| %.2f (regression and variance parameters and contrasts, after dropping %d draws)'
          % (S.loc[main_par, 'ess'].min(), S.loc[main_par, 'geweke_z'].abs().max(), drop))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('fits'); ap.add_argument('out'); ap.add_argument('--drop', type=int, default=100)
    a = ap.parse_args()
    main(a.fits, a.out, a.drop)
