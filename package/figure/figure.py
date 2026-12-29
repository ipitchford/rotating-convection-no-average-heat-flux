"""Illustration only: the three amplitudes of the leading-order equations and
the running mean of the convective heat current computed from them.
Floating-point arithmetic. Not used in any proof."""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

b, c = 0.7302016637, 2.0843320080
d = np.array([.955, 1.045, 1.045])          # visit order

def field(t, y):
    s = np.exp(2*y[:3])
    return np.append(d-s-b*np.roll(s, 1)-c*np.roll(s, -1), s.sum())
    # the convective heat current is proportional to the sum of the squares

end = 6e4
sol = solve_ivp(field, (0, end), [-.1, -3., -8., 0.], method='LSODA',
                rtol=1e-9, atol=1e-9, dense_output=True, max_step=1.)
t = np.geomspace(10, end, 6000)
y = sol.sol(t)
mean = y[3]/t
fig, ax = plt.subplots(2, 1, figsize=(6.2, 4.3), sharex=True)
for i, (name, style) in enumerate(zip('ACB', ['-', '--', ':'])):
    ax[0].semilogx(t, np.exp(2*y[i]), style, lw=1.2, color='k' if i == 0 else ('C0' if i == 1 else 'C3'),
                   label='rolls '+name)
ax[0].set_ylabel('squared amplitude')
ax[0].legend(loc='upper center', ncol=3, frameon=False, fontsize=8)
ax[0].set_ylim(-.05, 1.5)
ax[1].semilogx(t, mean, 'k', lw=1.2)
for v in (0.978577324244, 1.041501454957):
    ax[1].axhline(v, color='0.6', lw=.8, ls='--')
ax[1].set_ylabel('running mean')
ax[1].set_xlabel('time (slow units, logarithmic scale)')
ax[1].set_ylim(np.floor(50*mean.min())/50-.01, np.ceil(50*mean.max())/50+.01)
ax[1].set_xlim(10, end)
fig.tight_layout()
target = Path(__file__).resolve().parent/'figure.pdf'
fig.savefig(target, metadata={'Creator': None, 'Producer': None, 'CreationDate': None})
print(mean.min(), mean.max(), mean[t > 1e3].min(), mean[t > 1e3].max())
