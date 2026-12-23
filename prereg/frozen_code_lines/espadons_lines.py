"""Stricter line scan on CFHT/ESPaDOnS spectra taken in daylight. The sky (sunlight scattered by our own air) is one more copy of the
mirror at its own velocity, plus the copy filled by Raman scattering on N2; both are free terms. Its velocity comes from SkyCombTest."""
import sys, json
from line_scan import *
from ephem import info


def analyse(y, mjd, R, TS, n2):
    I = info(mjd); r = TS.run(y); fl = 0
    if np.sign(r['v']) != np.sign(I['delta']) and abs(r['v'] + I['delta']) < 4:          # the spectrum was aligned on the sky lines: move it to Venus
        y = shift_nu(y, -r['v']); r = TS.run(y); fl = 1
    q = LineScan(R, extra=(shift_nu(R, r['v']), shift_nu(n2, r['v'])))(y)
    q.update(sky=r['sky'], v=r['v'], flip=fl, phase=I['phase'], delta=I['delta'], frozen_best=r['best'], frozen_env=r['env'], frozen_odd=r['odd'], frozen_allJ=r['allJ'], comb=r['comb'], comb_err=r['comb_err'], smooth=r['smooth']); return q


def job(a):
    global CTX
    f, i = a
    if 'CTX' not in globals():
        CTX = {}
    if f not in CTX:
        V = Espadons(); X = Espadons(f) if f != 'espadons_norm.npz' else V; CTX[f] = (X, V.ref, SkyCombTest(V.ref), template(V.ref, n2_lines(280.)))
    X, R, TS, n2 = CTX[f]; q = analyse(X.S[i], float(X.mjd[i]), R, TS, n2); q.update(kind=str(X.kind[i]), campaign=int(X.camp[i]), snr=float(X.snr[i]), mjd=float(X.mjd[i])); return X.key[i], q


def run(f, W):
    from multiprocessing import Pool
    X = Espadons(f); J = [(f, i) for i in range(len(X.key)) if X.kind[i] != 'vesta']
    if W == 1:
        return dict(map(job, J))
    with Pool(W) as p:
        return dict(p.map(job, J, chunksize=1))
