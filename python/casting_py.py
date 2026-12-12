"""Port a Python de casting_params.m / casting_solver.m / casting_post.m.
Traducció directa, línia per línia, de l'esquema MATLAB inclòs als annexos del treball.
Ús:  from casting_py import params, solver, post
"""
import numpy as np
from scipy.linalg import solve_banded

SIG = 5.670e-8


def params(**kw):
    P = dict(R0=0.04, v=0.05, T0=1150.0, Lmot=0.8, zend=6.0,
             rl=8000.0, rs=8350.0, kl=165.0, ks=330.0, cp=500.0, Lf=2.05e5,
             Tl=1085.0, dTreg=2.0,
             hc=2000.0, ka=0.07, ecu=0.5, emot=0.8, Tmot=200.0, gap='full',
             Lspr=2.5, W=10.0, A=1000.0, n=0.6, B=0.0075, Tw=25.0, Tamb=30.0, hnat=10.0,
             Nr=100, Nz=1200, hbig=None)
    P.update(kw)
    return P


def props(T, P):
    Ts = P['Tl'] - P['dTreg']
    fl = np.clip((T - Ts) / (P['Tl'] - Ts), 0, 1)
    rho = fl * P['rl'] + (1 - fl) * P['rs']
    k = fl * P['kl'] + (1 - fl) * P['ks']
    gl = P['rl'] * fl / rho
    h = P['cp'] * (T - Ts) + gl * P['Lf']
    mush = (T > Ts) & (T < P['Tl'])
    dgl = np.zeros_like(T)
    if P['rl'] == P['rs']:
        dgl[mush] = 1.0 / (P['Tl'] - Ts)
    else:
        dgl[mush] = P['rl'] * P['rs'] / (rho[mush] ** 2 * (P['Tl'] - Ts))
    Cs = P['cp'] + P['Lf'] * dgl
    return rho, k, h, Cs


def qext(P, T, R, z):
    TK = T + 273.15
    if P['hbig'] is not None:
        return P['hbig'] * (T - P['Tw']), P['hbig']
    Rg = P['R0'] if P['gap'] == 'contact' else R
    if z <= P['Lmot']:
        Rl = max(np.log(P['R0'] / Rg), 1e-12)
        hg = 1 / (1 / P['hc'] + Rg * Rl / P['ka'])
        Xi = 1 / P['ecu'] + (1 - P['emot']) / P['emot'] * Rg / P['R0']
        TmK = P['Tmot'] + 273.15
        q = hg * (T - P['Tmot']) + SIG * (TK ** 4 - TmK ** 4) / Xi
        dq = hg + 4 * SIG * TK ** 3 / Xi
    else:
        Wz = P['W'] if z <= P['Lmot'] + P['Lspr'] else 0.0
        hs = P['A'] * Wz ** P['n'] * (1 - P['B'] * P['Tw']) if Wz > 0 else 0.0
        q = hs * (T - P['Tw']) + P['ecu'] * SIG * (TK ** 4 - (P['Tamb'] + 273.15) ** 4) + P['hnat'] * (T - P['Tamb'])
        dq = hs + 4 * P['ecu'] * SIG * TK ** 3 + P['hnat']
    return q, dq


def resid(P, T, hold, Rn, a, dz, z, eta, etaf, VN):
    N = P['Nr']; de = 1 / N
    rho, k, h, Cs = props(T, P)
    kb = 0.5 * (k[1:] + k[:-1])
    q, dq = qext(P, T[-1], Rn, z)
    ii = np.arange(1, N)
    cpl = etaf[ii] * kb[ii] / (eta[ii] * de ** 2)
    cml = etaf[ii - 1] * kb[ii - 1] / (eta[ii] * de ** 2)
    D = np.zeros(N + 1)
    D[ii] = (cpl * (T[ii + 1] - T[ii]) - cml * (T[ii] - T[ii - 1])) / Rn ** 2
    D[0] = 4 * kb[0] * (T[1] - T[0]) / (Rn ** 2 * de ** 2)
    D[N] = (-Rn * q - etaf[N - 1] * kb[N - 1] * (T[N] - T[N - 1]) / de) / (Rn ** 2 * VN)
    adv = np.zeros(N + 1)
    adv[1:] = a[1:] * (h[1:] - h[:-1]) / de
    F = rho * P['v'] * ((h - hold) / dz + adv) - D
    return F, rho, Cs, kb, q, dq


def pas(P, Told, Rold, dz, z, eta, etaf):
    N = P['Nr']; de = 1 / N
    _, _, hold, _ = props(Told, P)
    VN = de / 2 * (1 - de / 4)
    Rn = Rold; T = Told.copy()
    for fp in range(1, 31):
        a = -eta * (Rn - Rold) / (dz * Rn)
        for it in range(60):
            F, rho, Cs, kb, _, dq = resid(P, T, hold, Rn, a, dz, z, eta, etaf, VN)
            ii = np.arange(1, N)
            cpl = etaf[ii] * kb[ii] / (eta[ii] * de ** 2)
            cml = etaf[ii - 1] * kb[ii - 1] / (eta[ii] * de ** 2)
            dg = rho * P['v'] * Cs * (1 / dz + a / de)
            lo = np.zeros(N + 1); up = np.zeros(N + 1)
            dg[ii] += (cpl + cml) / Rn ** 2
            lo[ii] = -cml / Rn ** 2 - rho[ii] * P['v'] * a[ii] * Cs[ii - 1] / de
            up[ii] = -cpl / Rn ** 2
            c0 = 4 * kb[0] / (Rn ** 2 * de ** 2)
            dg[0] = rho[0] * P['v'] * Cs[0] / dz + c0; up[0] = -c0
            cN = etaf[N - 1] * kb[N - 1] / de
            dg[N] += (Rn * dq + cN) / (Rn ** 2 * VN)
            lo[N] = -cN / (Rn ** 2 * VN) - rho[N] * P['v'] * a[N] * Cs[N - 1] / de
            ab = np.zeros((3, N + 1))
            ab[0, 1:] = up[:-1]; ab[1] = dg; ab[2, :-1] = lo[1:]
            dlt = solve_banded((1, 1), ab, -F)
            w = 1.0; n0 = np.max(np.abs(F))
            for ls in range(8):
                Tt = T + w * dlt
                F2 = resid(P, Tt, hold, Rn, a, dz, z, eta, etaf, VN)[0]
                if np.max(np.abs(F2)) < n0 or n0 < 1e-3:
                    break
                w /= 2
            T = Tt
            if np.max(np.abs(w * dlt)) < 1e-7:
                break
        rho = props(T, P)[0]
        rb = de * np.sum(rho[:N] * eta[:N] + rho[1:] * eta[1:])
        Rnew = P['R0'] * np.sqrt(P['rl'] / rb)
        if abs(Rnew - Rn) / P['R0'] < 1e-10:
            Rn = Rnew; break
        Rn = 0.5 * Rn + 0.5 * Rnew if fp > 6 else Rnew
    q, _ = qext(P, T[-1], Rn, z)
    return T, Rn, q


def solver(P):
    N = P['Nr']; de = 1 / N
    eta = np.arange(N + 1) * de
    etaf = (np.arange(N) + 0.5) * de
    dz = P['zend'] / P['Nz']
    T = P['T0'] * np.ones(N + 1); R = P['R0']
    out = dict(z=np.zeros(P['Nz'] + 1), R=np.zeros(P['Nz'] + 1), q=np.full(P['Nz'] + 1, np.nan),
               T=np.zeros((N + 1, P['Nz'] + 1)))
    out['R'][0] = R; out['T'][:, 0] = T
    for j in range(1, P['Nz'] + 1):
        z = j * dz
        T, R, q = pas(P, T, R, dz, z, eta, etaf)
        out['z'][j] = z; out['R'][j] = R; out['q'][j] = q; out['T'][:, j] = T
    out['eta'] = eta; out['P'] = P
    return out


def post(out):
    P = out['P']; dz = P['zend'] / P['Nz']
    jm = int(round(P['Lmot'] / dz))
    Ts = P['Tl'] - P['dTreg']; Tc = P['Tl'] - P['dTreg'] / 2
    T = out['T'][:, jm]; R = out['R'][jm]; eta = out['eta']
    r = {}
    idx = np.where(T <= Tc)[0]
    if len(idx) == 0:
        r['shell'] = 0.0
    elif idx[0] == 0:
        r['shell'] = R * 1e3
    else:
        i = idx[0]
        e = eta[i - 1] + (T[i - 1] - Tc) / (T[i - 1] - T[i]) * (eta[i] - eta[i - 1])
        r['shell'] = (1 - e) * R * 1e3
    r['gap'] = (P['R0'] - R) * 1e3
    Qint = np.cumsum(out['q'][1:] * 2 * np.pi * out['R'][1:]) * dz
    r['Qmot'] = Qint[jm - 1] / 1e3
    Tc0 = out['T'][0, :]
    r['zS'] = out['z'][np.argmax(Tc0 <= Ts)] if np.any(Tc0 <= Ts) else np.nan
    E = np.zeros(P['Nz'] + 1)
    for j in range(P['Nz'] + 1):
        rho, _, h, _ = props(out['T'][:, j], P)
        E[j] = 2 * np.pi * P['v'] * out['R'][j] ** 2 * np.trapezoid(rho * h * eta, eta)
    r['err'] = (E[0] - E[-1] - Qint[-1]) / (E[0] - E[-1]) * 100
    r['err_z'] = (E[0] - E[1:] - Qint) / (E[0] - E[1:]) * 100   # error acumulat al llarg de z
    r['Rend'] = out['R'][-1] * 1e3
    return r
