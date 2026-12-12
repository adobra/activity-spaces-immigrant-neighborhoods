"""psi_summaries.py - main-effect-free summaries of the types of tract pairs, from the saved posterior draws of the
network regressions (posterior_draws_py.csv.gz from ame_from_rds.py, long format: model, draw, parameter, value).

For the 3 x 3 table of contrasts delta_t (Eq 10, with delta_N2N = 0), at every draw:
  psi_EN = delta_E2E - delta_E2N - delta_N2E          log odds ratio of within-type to cross-type connections between
                                                      enclave and native tracts (invariant to the sending and receiving
                                                      levels of the types of tracts)
  psi_MN = delta_M2M - delta_M2N - delta_N2M          the same for mixed and native tracts
  psi_EM = delta_E2E + delta_M2M - delta_E2M - delta_M2E
  cyclic = [(delta_E2M - delta_M2E) + (delta_M2N - delta_N2M) + (delta_N2E - delta_E2N)] / 6
                                                      the only asymmetry of the table that sending and receiving levels
                                                      cannot produce (zero under quasi-symmetry)
  diff   = delta_N2E - delta_E2N                      the difference between the two directional contrasts
Run:  python3 psi_summaries.py DRAWS_CSV_GZ SUMMARIES_CSV OUT_JSON OUT_SUMMARIES_CSV
  writes the posterior medians and 95% equal-tail intervals (JSON) and a copy of SUMMARIES_CSV with rows for psi_EN,
  psi_MN and psi_EM added (models 5 and 6), which ame_report.py adds to the coefficient figure.
"""
import sys, json
import numpy as np
import pandas as pd


def summ(x):
    q = np.quantile(x, [0.025, 0.5, 0.975])
    return [float(q[1]), float(q[0]), float(q[2])]


def main(draws, summaries, out_json, out_csv):
    d = pd.read_csv(draws)
    S = pd.read_csv(summaries)
    out, rows = {}, []
    for m in (5, 6):
        w = d[d.model == m].pivot(index='draw', columns='parameter', values='value')
        c = {k: w[k] for k in ['E2E', 'E2M', 'E2N', 'M2E', 'M2M', 'M2N', 'N2E', 'N2M']}
        q = {'psi_EN': c['E2E'] - c['E2N'] - c['N2E'],
             'psi_MN': c['M2M'] - c['M2N'] - c['N2M'],
             'psi_EM': c['E2E'] + c['M2M'] - c['E2M'] - c['M2E'],
             'cyclic': ((c['E2M'] - c['M2E']) + (c['M2N'] - c['N2M']) + (c['N2E'] - c['E2N'])) / 6,
             'diff_N2E_E2N': c['N2E'] - c['E2N']}
        r = {k: summ(v) for k, v in q.items()}
        r['P_diff_neg'] = float((q['diff_N2E_E2N'] < 0).mean())
        r['P_E2N_neg'] = float((c['E2N'] < 0).mean()); r['P_N2E_neg'] = float((c['N2E'] < 0).mean())
        for k in ('abar_E', 'abar_M', 'abar_N', 'bbar_E', 'bbar_M', 'bbar_N', 'va', 'vb', 'cab'):
            r[k] = summ(w[k])
        out[str(m)] = r
        for k in ('psi_EN', 'psi_MN', 'psi_EM'):
            md, lo, hi = r[k]
            rows.append(dict(model=m, parameter=k, key=k, median=md, lo=lo, hi=hi))
    json.dump(out, open(out_json, 'w'), indent=1)
    pd.concat([S, pd.DataFrame(rows)], ignore_index=True).to_csv(out_csv, index=False)
    for m, r in out.items():
        print('model', m, {k: (np.round(v, 3).tolist() if isinstance(v, list) else round(v, 3)) for k, v in r.items()})


if __name__ == '__main__':
    main(*sys.argv[1:5])
