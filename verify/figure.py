"""Exact classification map of Theorem 1 (two steps): which scalar witness puts the last iterate above the benchmark.
Pure formula evaluation, no optimisation. Output: regions.pdf."""
import sys
import numpy as np
import matplotlib
matplotlib.use('pdf')
matplotlib.rcParams.update({'pdf.fonttype': 42, 'font.size': 9, 'svg.hashsalt': 'fixed'})
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

def classify(a, b, metric):
    H1 = (lambda t: 1/(1+2*t)) if metric == 'A' else (lambda t: 1/(1+t)**2)
    H = H1(a+b); Q = (a-1)**2*(b-1)**2; M = (b-1)**2/(1+a)**2; m = (a-1)**2*H1(b)
    K = np.stack([Q, M, m]); top = np.argmax(K, axis=0)
    return np.where(K.max(axis=0) > H, top+1, 0)

n = 900
ax_ = np.linspace(0.005, 3.5, n)
A, B_ = np.meshgrid(ax_, ax_)
cmap = ListedColormap(['#f2f2f2', '#9ecae1', '#fdae6b', '#a1d99b'])
fig, axes = plt.subplots(1, 2, figsize=(6.6, 3.3), sharey=True)
for ax, metric, cut, name in zip(axes, 'AG', (1.5, np.sqrt(2)), ('objective gap', 'gradient norm')):
    ax.pcolormesh(A, B_, classify(A, B_, metric), cmap=cmap, vmin=-0.5, vmax=3.5, shading='auto', rasterized=True)
    for x in (1, 2):
        ax.axvline(x, color='0.35', lw=0.6, ls=':')
    ax.axhline(cut, color='0.35', lw=0.6, ls='--')
    ax.plot([1.8], [1.2], 'k^', ms=5)
    ax.plot([1.8], [cut], 'ko', ms=5, mfc='white')
    ax.set_title(name)
    ax.set_xlabel('first step $a=h_0$')
    ax.set_xlim(0, 3.5); ax.set_ylim(0, 3.5); ax.set_aspect('equal')
    ax.text(3.45, cut+0.05, '$b=B$', ha='right', va='bottom', fontsize=8)
axes[0].set_ylabel('second step $b=h_1$')
handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in cmap.colors]
labels = ['last iterate optimal', 'averaging helps: $Q$ largest', 'averaging helps: $M$ largest', 'averaging helps: $m$ largest']
fig.legend(handles, labels, loc='lower center', ncol=2, frameon=False, fontsize=8)
fig.subplots_adjust(bottom=0.27, top=0.92, wspace=0.08, left=0.08, right=0.98)
fig.savefig(sys.argv[1] if len(sys.argv) > 1 else 'regions.pdf', metadata={'CreationDate': None, 'ModDate': None, 'Creator': None, 'Producer': None})
