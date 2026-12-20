"""Independent numerical and causality checks. Run with python -m unittest."""
import unittest
import numpy as np
from model import simulate, N0, T, F
from receiver import prepare
from guarded import guarded, surprise
from consistency import gain_score, prefix_scores, normalized_gain
from sweep import bank, calibrate, trial, ENDS, METHODS


class ConsistencyTests(unittest.TestCase):
    def test_jump_and_unchanged_default(self):
        a, t = simulate('base', 36, 803)
        b, u = simulate('base', 36, 803, jump_hz=0)
        np.testing.assert_allclose(a.r, b.r, atol=1e-11)
        np.testing.assert_allclose(a.y, b.y, atol=1e-11)
        for d in (50, 200, 600, 1200):
            o, t = simulate('base', 100, 803, jump_hz=d)
            np.testing.assert_allclose(abs(t.v-t.vr), d)
        with self.assertRaises(ValueError):
            simulate('base', 10, 101, jump_hz=1500)

    def test_no_future_symbols(self):
        o, _ = simulate('base', 16, 473)
        r = prepare(bank('R'),o)
        u, *_ = guarded(bank('1'), o, 3, r)
        loss, score = prefix_scores(o.y[:, :3],u)
        # Legacy surprise subtracts an extra log(4), the same for every trial.
        np.testing.assert_allclose(loss, surprise(o,u) + np.log(4.), atol=1e-10)
        saved = prefix_scores(o.y[:, :5],u)
        for key,score in zip(METHODS,saved):
            np.testing.assert_allclose(prefix_scores(o.y[:,:5],u,only=key),score)
        o.y[:,5:] = np.nan
        v, *_ = guarded(bank('1'),o,3,r)
        np.testing.assert_allclose(prefix_scores(o.y[:,:5],v), saved)
        with self.assertRaises(ValueError):
            prefix_scores(o.y[:,:12],v)

    def test_energy_normalization(self):
        o,_ = simulate('weak',12,97)
        u, *_ = guarded(bank('1'),o,3,prepare(bank('R'),o))
        ix = [0,1,3,4]
        weight = (2j*np.pi*100*T[ix,None]) * u.b[:,:,None] * np.ones(72)
        expected = np.ones(12) / (1 + (abs(weight)**2).sum((1,2))/N0)
        np.testing.assert_allclose(normalized_gain(np.ones(12),u,5),expected)

    def test_independent_least_squares(self):
        # Check the constrained quadratic using real stacked least squares.
        rng = np.random.default_rng(2293)
        def sample():
            return rng.normal(size=(100, 4, 7)) + 1j*rng.normal(size=(100, 4, 7))
        direct, echo, z = sample(), sample(), sample()
        echo[0] = 0
        f = rng.choice(F, len(z))
        t = T[[0, 1, 3, 4], None]
        scores = gain_score(z,direct,echo,t,f)
        for i, got in enumerate(scores):
            h = direct[i] + echo[i]
            # Explicit four-symbol posterior instead of tanh
            q = (1+1j) * 1j**np.arange(4)/np.sqrt(2)
            logp = -abs(z[i,...,None]-q*h[...,None])**2/N0
            w = np.exp(logp-logp.max(-1,keepdims=True))
            residual = z[i]*np.conj((w@q)/w.sum(-1))-h
            def real(x):
                return np.r_[x.real.ravel(),x.imag.ravel()]
            y = real(residual)
            a = real(2j*np.pi*t*h)
            b = real(2j*np.pi*t*echo[i])
            lo,hi = F.min()-f[i],F.max()-f[i]
            def best(cols):
                x = np.linalg.lstsq(cols,y,rcond=None)[0]
                def error(d):
                    e = y-d*a
                    if cols.shape[1]==2:
                        e -= b*np.linalg.lstsq(b[:,None],e,rcond=None)[0][0]
                    return e@e
                return min(error(lo),error(hi),error(np.clip(x[0],lo,hi)))
            ref = (best(a[:,None])-best(np.column_stack((a,b))))/N0
            self.assertAlmostEqual(got,ref,places=8)

    def test_matched_calibration(self):
        raw = trial('base', None, 128, 981310, False)
        q = calibrate(raw)
        for e in ENDS:
            for m in METHODS:
                accepted = raw['gate'] & (raw[f'{m}{e}']<=q[m,e])
                self.assertEqual(accepted.sum(),123)


if __name__ == '__main__':
    unittest.main()
