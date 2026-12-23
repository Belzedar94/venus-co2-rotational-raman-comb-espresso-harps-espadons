"""Draws the five figures from results/ only (needs matplotlib). usage: make_figures.py"""
import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); J = lambda f: json.load(open(os.path.join(H, 'results', f)))
INK, SOFT, GRID, MIR = '#191919', '#666666', '#e6e6e6', '#9a9a9a'; COL = {'ESPRESSO': '#257de0', 'HARPS': '#f47230', 'ESPaDOnS': '#00b894'}
plt.rcParams.update({'font.family': ['Segoe UI', 'Arial', 'DejaVu Sans'], 'font.size': 12, 'axes.edgecolor': '#bbbbbb', 'axes.labelcolor': INK, 'xtick.color': SOFT, 'ytick.color': SOFT, 'text.color': INK, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': .8, 'axes.grid': False, 'figure.facecolor': 'white', 'savefig.facecolor': 'white', 'legend.frameon': False})


def head(f, title, sub, x=.065, top=.965, gap=.058):
    f.text(x, top, title, fontsize=17, weight='bold', va='top'); f.text(x, top - gap, sub, fontsize=12, color=SOFT, va='top', linespacing=1.35)


def save(f, n):
    f.savefig(os.path.join(H, 'figures', n), dpi=160, metadata={'Software': None}); plt.close(f)


def fig1():
    K = J('free_kernel.json'); s = np.array(K['shift']); S = K['sets']; pr = np.array(K['predicted']); f, ax = plt.subplots(3, 1, figsize=(11, 8.2), sharex=True, sharey=True); f.subplots_adjust(left=.085, right=.975, top=.80, bottom=.085, hspace=.20)
    head(f, 'The CO2 lines appear without telling the fit where to look', 'Share of the light of Venus that was moved by each energy step. No spacing, gas or temperature goes into this fit.\nVertical lines: where CO2 must put its lines (even J only, 3.12 cm$^{-1}$ apart).')
    rows = [('ESPRESSO', ['ESPRESSO fibre A', 'ESPRESSO fibre B'], 'Venus, VLT/ESPRESSO: 28 of 28 lines, in each of 2 fibres'), ('HARPS', ['HARPS 54984 L', 'HARPS 54984 R', 'HARPS 55599 L'], 'Venus, ESO 3.6 m/HARPS: 27, 28 and 27 of 28 lines in 3 stacks'), (None, ['mirror Vesta 58419.06', 'mirror Vesta 58441.04', 'mirror Moon L', 'mirror Moon R'], 'Vesta and the Moon, same analysis: 10 to 18 of 28, as expected by chance')]
    for a, (c, ks, t) in zip(ax, rows):
        for p in pr:
            a.axvline(p, color='#cfcfcf', lw=.9, zorder=0)
        y = np.mean([S[k]['kernel'] for k in ks], 0)
        for sg in (s < 0, s > 0):
            for k in ks:
                a.plot(s[sg], np.array(S[k]['kernel'])[sg], color=COL.get(c, MIR), lw=.8, alpha=.35)
            a.plot(s[sg], y[sg], color=COL.get(c, SOFT), lw=2)
        a.axhline(0, color='#bbbbbb', lw=.8, zorder=0); a.set_xlim(-50, 50); a.set_ylim(-.17, .33); a.set_yticks([0, .1, .2]); a.set_title(t, loc='left', fontsize=12.5, color=INK, pad=5); a.axvspan(-2.6, 2.6, color='#f4f4f4', zorder=0)
    ax[1].set_ylabel('percent of the light per cm$^{-1}$'); ax[2].set_xlabel('energy change of the light (cm$^{-1}$):   left = energy given to CO2 (Stokes),   right = energy taken from CO2 (anti-Stokes)'); ax[0].text(0, .305, 'not\nfitted', ha='center', va='top', fontsize=9.5, color=SOFT, linespacing=1); save(f, 'fig1_lines_without_template.png')


def fig2():
    L = J('lines.json'); F = J('fresh.json'); x = np.round(np.arange(.80, 1.2001, .01), 2); f, (a, b) = plt.subplots(1, 2, figsize=(12.4, 6.4), gridspec_kw=dict(width_ratios=[1.45, 1])); f.subplots_adjust(left=.07, right=.975, top=.805, bottom=.115, wspace=.27)
    head(f, 'Three spectrographs measure the same line spacing, and it is that of CO2', 'Left: how much the fit improves when lines with a given spacing are added. Right: strength of the lines CO2 allows (even J) and of those it forbids (odd J).\nA smooth glow is free in every fit, so only separate lines count.', x=.05)
    e = [r for k, r in L['espresso'].items() if '58363.9812' not in k]; h = list(L['harps'].values()); c = [r for r in L['espadons'].values() if r['sky'] < 25 and r['snr'] >= 150]; n = [r for r in F['venus'].values() if r['usable']]; m = list(L['mirrors'].values()) + list(L['moon'].values()) + list(F['vesta'].values())
    cv = lambda q: np.median([r['curve'] for r in q], 0)
    for nme, q in (('ESPRESSO', e), ('HARPS', h), ('ESPaDOnS', c + n)):
        a.plot(x, cv(q), color=COL[nme], lw=2, label='%s, %d spectra' % (nme, len(q)))
    a.plot(x, np.max([r['curve'] for r in m], 0), color=MIR, lw=2, label='highest of %d mirror spectra' % len(m)); a.set_xlim(.8, 1.2); a.set_ylim(-12, 345); a.set_xlabel('line spacing (1 = CO2, 3.122 cm$^{-1}$)'); a.set_ylabel('drop in chi squared (median spectrum)'); a.legend(loc='upper left', fontsize=11, borderaxespad=0, handlelength=1.6); a.axhline(0, color='#bbbbbb', lw=.8, zorder=0)
    B = L['score']; a.text(1.045, 225, 'measured constant\nB = %.4f $\\pm$ %.4f cm$^{-1}$\nCO2 in the laboratory\nB = 0.3902 cm$^{-1}$' % (B['B'], B['B_err']), fontsize=11.5, linespacing=1.4, va='center')
    r = np.random.Generator(np.random.PCG64(2)); rows = [('ESPRESSO', e, 'ESPRESSO', True), ('HARPS', h, 'HARPS', True), ('ESPaDOnS', c, 'ESPaDOnS', True), ('ESPaDOnS,\nnew spectra', n, 'ESPaDOnS', False), ('mirrors', m, None, True)]
    for i, (nme, q, k, full) in enumerate(rows):
        y = -i; col = COL.get(k, MIR); j = r.uniform(-.11, .11, len(q)); q_ = q
        b.scatter([v['even'] for v in q_], y + .17 + j, s=26, color=col, edgecolor='white', lw=.6, zorder=3); b.scatter([v['odd'] for v in q_], y - .20 + j, s=24, facecolor='white', edgecolor=col, lw=1.2, zorder=3)
    b.axvline(0, color='#bbbbbb', lw=.8, zorder=0); b.set_yticks([-i for i in range(5)]); b.set_yticklabels([v[0] for v in rows], fontsize=11.5, color=INK); b.tick_params(axis='y', length=0); b.set_xlim(-1.1, 4.1); b.set_ylim(-4.55, .62); b.set_xlabel('strength (percent of the light)')
    b.scatter([], [], s=30, color=SOFT, label='even J (allowed)'); b.scatter([], [], s=28, facecolor='white', edgecolor=SOFT, lw=1.2, label='odd J (forbidden)'); b.legend(loc='lower right', fontsize=11, handletextpad=.2, borderaxespad=.1); save(f, 'fig2_spacing_and_parity.png')


def fig3():
    L = J('lines.json'); F = J('fresh.json'); M = J('model_curve.json'); f, a = plt.subplots(figsize=(11, 7)); f.subplots_adjust(left=.075, right=.97, top=.80, bottom=.10)
    head(f, 'The strength of the lines agrees with a cloud model within about 40 percent', 'Each point is one spectrum of Venus. No number in the model was fitted to these data; its cloud profile is from Haus et al. (2016).\nThe 40 percent refer to the average of each campaign. Grey band: eight variants of clouds, brightness, sulfur absorption and line width.', x=.055)
    p = [r['phase'] for r in M['nominal']]; V = ['cloud_top_74km', 'albedo_low', 'albedo_high', 'clouds_thin', 'clouds_thick', 'no_sulfur', 'sulfur_x2', 'line_width_half']; q = np.array([[r['even'] for r in M[v]] for v in V + ['nominal']])
    a.fill_between(p, q.min(0), q.max(0), color='#ececec', lw=0, zorder=0); a.plot(p, [r['even'] for r in M['nominal']], color=INK, lw=2, zorder=2); a.plot(p, [r['even'] for r in M['layered_1983']], color=MIR, lw=1.6, ls=(0, (5, 3)), zorder=1)
    a.text(100, 4.38, 'first cloud layout (top near 66 km):\nrejected after comparison', fontsize=10.5, color=SOFT, linespacing=1.25); a.annotate('model, clouds with top at 70.4 km', (61, 3.31), (52.3, 4.62), fontsize=11.5, arrowprops=dict(arrowstyle='-', color=SOFT, lw=.8), va='center')
    dil = lambda r: r['even'] / (1 - max(r.get('sky', 0), 0) / 100); g = lambda q: ([r['phase'] for r in q], [dil(r) for r in q]); rr = np.random.Generator(np.random.PCG64(4))
    e = [r for k, r in L['espresso'].items() if '58363.9812' not in k]; h = list(L['harps'].values()); c = [r for r in L['espadons'].values() if r['sky'] < 25 and r['snr'] >= 150]; n = [r for r in F['venus'].values() if r['usable']]
    for q, k, lab in ((h, 'HARPS', 'HARPS, 53 spectra'), (e, 'ESPRESSO', 'ESPRESSO, 32 spectra'), (c, 'ESPaDOnS', 'ESPaDOnS, 33 spectra')):
        X, Y = g(q); a.scatter(np.array(X) + rr.uniform(-.7, .7, len(X)), Y, s=34, color=COL[k], edgecolor='white', lw=.6, zorder=3, label=lab)
    X, Y = g(n); a.scatter(np.array(X) + rr.uniform(-.7, .7, len(X)), Y, s=46, facecolor='white', edgecolor=COL['ESPaDOnS'], lw=1.8, zorder=4, label='ESPaDOnS, 22 new spectra (rule frozen first)')
    a.set_xlim(45, 135); a.set_ylim(0, 5.6); a.set_xlabel('Sun-Venus-Earth angle (degrees):   small = nearly full disk,   large = thin crescent'); a.set_ylabel('strength of the CO2 lines (percent of the light)'); a.legend(loc='lower left', fontsize=11, borderaxespad=.4, handletextpad=.3); save(f, 'fig3_strength_and_phase.png')


def fig4():
    X = J('budget.json'); S = X.pop('score'); M = J('model_curve.json'); N = list(X); lab = [n.replace(' 58363 ', ', 2 Sep 2018, fibre ').replace(' 58364 ', ', 3 Sep 2018, fibre ').replace(' 54984 ', ', 2 Jun 2009, fibre ').replace(' 55599 ', ', 7 Feb 2011, fibre ') for n in N]; f, (a, b) = plt.subplots(1, 2, figsize=(13, 6.6)); f.subplots_adjust(left=.215, right=.965, top=.78, bottom=.185, wspace=.42); y = -np.arange(len(N))
    head(f, 'Light from below the clouds can explain half or more of the remaining filling, but it is not proven', 'Left: total filling of the solar lines, measured and predicted by a model that was not fitted. Right: does the shape of the spectra ask for light from\nbelow 47.5 km when a glow of any colour is allowed? Real spectra fall between tests with a known answer.', x=.03)
    P = np.array([r['phase'] for r in M['nominal']]); ip = lambda c, ph: np.interp(ph, P, [r['fill'] for r in M[c]])
    for i, n in enumerate(N):
        o = X[n]; col = COL[n.split()[0]]; t, m, k = o['flat only']['flat'], ip('nominal', o['phase']), ip('black_below_clouds', o['phase']); a.plot([k, t], [y[i]] * 2, color='#d9d9d9', lw=2, zorder=1); a.scatter(t, y[i], s=80, color=col, zorder=3, edgecolor='white'); a.scatter(m, y[i], s=64, marker='D', color=INK, zorder=3, edgecolor='white'); a.scatter(k, y[i], s=64, marker='D', facecolor='white', edgecolor=INK, lw=1.4, zorder=3)
    a.set_yticks(y); a.set_yticklabels(lab, color=INK, fontsize=11.5); a.tick_params(axis='y', length=0); a.set_xlim(0, 9.4); a.set_ylim(-6.6, .6); a.set_xlabel('filling of the solar lines (percent)')
    r = np.random.Generator(np.random.PCG64(5)); C = S['controls']; g = lambda t: [c['chi_gain_window'] for c in C if c['truth'] == t]; w, v = g('black_below_clouds'), g('nominal'); b.axvline(0, color='#bbbbbb', lw=.8, zorder=0)
    b.scatter(w, r.uniform(-.16, .16, len(w)), s=40, color=MIR, edgecolor='white', lw=.6, zorder=3); b.scatter(v, -2 + r.uniform(-.16, .16, len(v)), s=40, color=MIR, edgecolor='white', lw=.6, zorder=3)
    for n in ('ESPRESSO', 'HARPS'):
        q = [X[k]['glow']['window']['chi_gain'] for k in N if k.startswith(n)]; b.scatter(q, -1 + r.uniform(-.16, .16, len(q)), s=70, color=COL[n], edgecolor='white', lw=.8, zorder=3, label=n)
    b.set_yticks([0, -1, -2]); b.set_yticklabels(['test spectra:\nnothing below (%d)' % len(w), 'Venus (%d)' % len(N), 'test spectra:\nlight from below (%d)' % len(v)], color=INK, fontsize=11.5); b.tick_params(axis='y', length=0); b.set_ylim(-2.5, .5); b.set_xlim(-160, 160); b.set_xlabel('drop in chi squared due to light from below')
    h = [plt.Line2D([], [], marker='o', ls='', ms=9, color=COL['ESPRESSO'], label='measured, ESPRESSO'), plt.Line2D([], [], marker='o', ls='', ms=9, color=COL['HARPS'], label='measured, HARPS'), plt.Line2D([], [], marker='D', ls='', ms=7.5, color=INK, label='model'), plt.Line2D([], [], marker='D', ls='', ms=7.5, mfc='white', mec=INK, mew=1.4, label='model, nothing below the clouds')]; f.legend(handles=h, loc='lower left', bbox_to_anchor=(.205, .015), ncol=4, fontsize=11.5, handletextpad=.3, columnspacing=1.8); save(f, 'fig4_light_from_below.png')


def fig5():
    T = J('temperature.json'); T.pop('score'); Dy = J('dyad.json'); f, (a, b) = plt.subplots(1, 2, figsize=(13, 6.2), gridspec_kw=dict(width_ratios=[1.1, 1])); f.subplots_adjust(left=.20, right=.97, top=.78, bottom=.12, wspace=.16)
    head(f, 'Two limits of these data: a rough thermometer and no vibrational lines yet', 'Left: temperature of the CO2 from the pattern of its lines. Grey ticks: the same spectra under other fair choices in the analysis.\nRight: strength of the two vibrational ghosts of CO2 (1285 and 1388 cm$^{-1}$) against the same fit at 108 wrong shifts.', x=.03)
    I = ['ESPRESSO 58363', 'ESPRESSO 58364', 'HARPS 54984 L', 'HARPS 54984 R', 'HARPS 55599 L']; lab = ['ESPRESSO, 2 Sep 2018', 'ESPRESSO, 3 Sep 2018', 'HARPS, 2 Jun 2009, fibre L', 'HARPS, 2 Jun 2009, fibre R', 'HARPS, 7 Feb 2011, fibre L']
    a.axvspan(215, 243, color='#ececec', lw=0, zorder=0); a.text(229, .78, 'gas at 65 to 75 km', ha='center', va='bottom', fontsize=10.5, color=SOFT); a.axvline(274, color=INK, lw=1.4, ls=(0, (4, 3)), zorder=1); a.text(279, .78, 'what the model gives', ha='left', va='bottom', fontsize=10.5, color=SOFT)
    for i, n in enumerate(I):
        k0 = n + ' | 4000-6200 | window 300 | order 4 | blur 2'; r = T[k0]; o = [v['T'] for k, v in T.items() if k.startswith(n) and k != k0]; a.scatter(o, [-i - .24] * len(o), marker='|', s=90, color=MIR, lw=1.6, zorder=2); a.plot([r['lo'], min(r['hi'], 420)], [-i] * 2, color=COL[n.split()[0]], lw=2.4, zorder=3, solid_capstyle='round'); a.scatter(r['T'], -i, s=80, color=COL[n.split()[0]], edgecolor='white', zorder=4)
    a.set_yticks([-i for i in range(5)]); a.set_yticklabels(lab, color=INK, fontsize=11.5); a.tick_params(axis='y', length=0); a.set_xlim(95, 428); a.set_ylim(-4.6, 1.15); a.set_xlabel('rotational temperature (K); the search ends at 420 K')
    r = Dy['fits']['all32 both blur0']; v = np.array(r['null_values']) - r['null_mean']; c, e = np.histogram(v, np.arange(-.09, .0901, .01)); b.bar(e[:-1] + .005, c, width=.0088, color='#d5d5d5', zorder=1); top = c.max() * 1.55
    for x, t, col, h, al, dx in ((r['share'] - r['null_mean'], 'measured\n%.3f' % (r['share'] - r['null_mean']), COL['ESPRESSO'], .90, 'right', -.002), (Dy['expected_percent'], 'expected\n%.3f' % Dy['expected_percent'], INK, .985, 'right', -.002), (r['upper95'], '95 percent limit\n%.3f' % r['upper95'], '#ec4647', .985, 'left', .002)):
        b.plot([x, x], [0, top * h], color=col, lw=2, zorder=3); b.text(x + dx, top * h, t, ha=al, va='top', fontsize=11, linespacing=1.25)
    b.set_xlim(-.092, .092); b.set_ylim(0, top); b.set_xlabel('share of the light in both ghosts (percent)'); b.set_ylabel('number of wrong shifts'); save(f, 'fig5_temperature_and_vibration.png')


if __name__ == '__main__':
    fig1(); fig2(); fig3(); fig4(); fig5(); print('figures written')
