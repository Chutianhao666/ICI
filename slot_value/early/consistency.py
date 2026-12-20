"""Pre-decision test for PRACH / PUSCH reflection Doppler mismatch.

Pass the shared-path fit from guarded.guarded and only the received prefix.
No transmitted bits, true channels or future observations enter the statistic.
"""
import numpy as np
from model import T, K, N0, DF, F, ph


def inner(a, b):
    return np.sum((a.conj() * b).real, axis=(1, 2))


def gain_score(z, direct, echo, t, f, variance=N0):
    """Local improvement allowing an independent reflection frequency.

    The posterior of each unit-energy QPSK symbol is frozen at the shared
    channel. The common CFO increment is restricted to the receiver grid
    interval, the alternative differential increment is locally unconstrained.
    """
    h = direct + echo
    w = z * h.conj() * (np.sqrt(2) / variance)
    mean = (np.tanh(w.real) + 1j * np.tanh(w.imag)) / np.sqrt(2)
    r = z * mean.conj() - h
    a = (2j * np.pi * t) * h
    b = (2j * np.pi * t) * echo
    aa, ab, bb = inner(a, a), inner(a, b), inner(b, b)
    ar, br = inner(a, r), inner(b, r)
    lo, hi = F.min() - f, F.max() - f

    def best_cfo(q, p):
        # Solve the concave scalar quadratic even for a flat direction.
        x = np.clip(p / np.maximum(q, 1e-25), lo, hi)
        return x * (2 * p - q * x)

    base = best_cfo(aa, ar)
    inv = 1 / np.maximum(bb, 1e-25)
    alt = br**2 * inv + best_cfo(np.maximum(aa - ab**2 * inv, 0),
                                 ar - ab * br * inv)
    return np.where(bb > 1e-25, np.maximum(alt - base, 0) / variance, 0)


def prefix_scores(y, fit, only=None):
    """Return the old predictive loss and the direction-specific statistic."""
    if not 3 <= y.shape[1] <= 11:
        raise ValueError('Use a prefix after the first pilot and before the second')
    ix = [i for i in range(y.shape[1]) if i != 2]
    t = T[ix, None]
    z = y[:, ix, :]
    direct = fit.a[:, :, None] * ph(fit.f[:, :, None] * t)
    echo = fit.b[:, :, None] * ph((fit.f + fit.v)[:, :, None] * t
                                   - fit.d[:, :, None] * 1e-9 * DF * K)
    if only == 'direction':
        return gain_score(z, direct, echo, t, fit.f[:, 0])
    h = direct + echo
    w = z * h.conj() * (np.sqrt(2) / N0)
    loss = ((np.abs(z)**2 + np.abs(h)**2) / N0
            - np.logaddexp(w.real, -w.real)
            - np.logaddexp(w.imag, -w.imag)).mean((1, 2))
    if only == 'loss':
        return loss
    if only is not None:
        raise ValueError("unknown method")
    return loss, gain_score(z, direct, echo, t, fit.f[:, 0])


def normalized_gain(score, fit, end, tolerance_hz=100.):
    """Scale by the noise plus echo energy for a local frequency displacement.

    For unit-amplitude QPSK, ||j 2 pi t H_echo||^2 is 72 |b|^2 times
    the time factor. No true path gain, jump size or class label is used.
    """
    if not 3 <= end <= 11:
        raise ValueError('end must be between 3 and 11')
    scale = len(K) * np.sum((2*np.pi*tolerance_hz*T[:end])**2) / N0
    return score / (1 + scale * np.abs(fit.b[:,0])**2)
