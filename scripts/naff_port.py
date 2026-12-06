"""NumPy port of SuperFreq's NAFF (Price-Whelan, github.com/adrn/SuperFreq, superfreq/naff.py + _naff.pyx, commit 1fdcd70),
which implements the Numerical Analysis of Fundamental Frequencies of Laskar (1990) as used by Valluri & Merritt (1998, Eq. 12)
and Valluri et al. (2010, 2016). Written 2026-12-06 because SuperFreq's Cython kernels do not build in astro312; the algorithm is
copied, not re-designed:
  - window chi(t) = 2^p p!^2/(2p)! (1 + cos(pi t_z / T))^p, p = 1 (Hanning), t_z = t - mean(t), T = half the baseline;
  - frequency(f): omega0 = the largest |FFT| bin over ALL (positive and negative) frequencies, then maximise
    |phi(w)| = |int chi f exp(-i w t_z) dt| / (2T) (Simpson) over w in omega0 +- 4 pi / T (bounded Brent);
  - frecoder(f, n): iteratively take the strongest line, Gram-Schmidt-orthonormalise exp(i w t) against the previous lines,
    subtract its projection, repeat;
  - fundamental(fs): all lines of all components sorted by amplitude; the first fundamental frequency is the strongest
    non-zero line, the second the strongest line of a different component whose |frequency| differs, etc.
Frequencies are ANGULAR (rad per time unit) and signed, as in SuperFreq.
Usage: python naff_port.py   (self-test on synthetic quasi-periodic signals)
"""
from math import factorial

import numpy as np
from scipy.integrate import simpson
from scipy.optimize import minimize_scalar


def check_for_primes(n, max_prime=41):
    m, f = n, 2
    while f ** 2 <= m:
        if m % f == 0:
            m //= f
        else:
            f += 1
    if m >= max_prime and n >= max_prime:
        return check_for_primes(n - 1, max_prime)
    return n


class NAFF:
    def __init__(self, t, p=1):
        self.n = check_for_primes(len(t))
        self.t = np.asarray(t[:self.n], dtype=float)
        self.tz = self.t - 0.5 * (self.t[-1] + self.t[0])
        self.dt = abs(self.tz[1] - self.tz[0])
        self.T = 0.5 * (self.t[-1] - self.t[0])
        fac = 2.0 ** p * factorial(p) ** 2 / factorial(2 * p)
        self.chi = fac * (1.0 + np.cos(np.pi * self.tz / self.T)) ** p

    def _phi(self, w, f):
        z = self.chi * f * np.exp(-1j * w * self.tz)
        return -abs(simpson(z.real, dx=self.dt) + 1j * simpson(z.imag, dx=self.dt)) / (2 * self.T)

    def frequency(self, f):
        f = np.asarray(f[:self.n])
        fff = np.fft.fft(f)
        om = 2 * np.pi * np.fft.fftfreq(self.n, self.dt)
        a = np.abs(fff)
        if np.allclose(a.max(), 0):
            return 0.0
        w0 = om[np.argmax(a)]
        lo, hi = w0 - 4 * np.pi / self.T, w0 + 4 * np.pi / self.T
        r = minimize_scalar(self._phi, bounds=(lo, hi), args=(f,), method="bounded", options=dict(xatol=1e-10 * max(1.0, abs(w0))))
        if min(r.x - lo, hi - r.x) < 1e-3 * (hi - lo):
            raise RuntimeError("frequency optimiser hit the bound")
        return float(r.x)

    def hanning_product(self, u1, u2):
        z = u1 * np.conj(u2) * self.chi
        return (simpson(z.real, dx=self.dt) + 1j * simpson(z.imag, dx=self.dt)) / (2 * self.T)

    def gso(self, ecap, omega, k):
        u = np.exp(1j * omega * self.t)
        c = np.array([self.hanning_product(u, ecap[j]) for j in range(k)])
        e = u - (c[:, None] * ecap[:k]).sum(0) if k else u
        prod = self.hanning_product(e, e)
        return e / np.sqrt(prod) if prod != 0 else e * 0

    def frecoder(self, f, nintvec=12, break_condition=1e-7):
        ecap = np.zeros((nintvec, self.n), dtype=complex)
        omega, A, phi = np.zeros(nintvec), np.zeros(nintvec), np.zeros(nintvec)
        fk = np.array(f[:self.n], dtype=complex)
        for k in range(nintvec):
            try:
                omega[k] = self.frequency(fk)
            except RuntimeError:
                return omega[:k], A[:k], phi[:k]
            ecap[k] = np.exp(1j * omega[k] * self.t) if k == 0 else self.gso(ecap, omega[k], k)
            ab = self.hanning_product(fk, ecap[k])
            A[k], phi[k] = abs(ab), np.arctan2(ab.imag, ab.real)
            fk = fk - ab * ecap[k]
            if break_condition is not None and A[k] < break_condition:
                return omega[:k], A[:k], phi[:k]
        return omega, A, phi

    def fundamental(self, fs, nintvec=12, min_freq=1e-6, min_freq_diff=1e-6):
        """SuperFreq.find_fundamental_frequencies: one fundamental frequency per component of fs (e.g. x, y, z + i v)."""
        rows = []
        for i, f in enumerate(fs):
            om, A, _ = self.frecoder(f, nintvec=nintvec)
            rows += [(o, a, i) for o, a in zip(om, A)]
        rows.sort(key=lambda r: -r[1])
        out, used, freqs = np.full(len(fs), np.nan), [], []
        for o, a, i in rows:
            if abs(o) <= min_freq or i in used or any(abs(abs(o) - abs(q)) <= min_freq_diff for q in freqs):
                continue
            out[i] = o
            used.append(i)
            freqs.append(o)
            if len(used) == len(fs):
                break
        return out


if __name__ == "__main__":
    # self-test: two close lines + a harmonic, 10 and 100 periods of the slowest line
    for n_per in (10, 100):
        t = np.linspace(0, n_per * 2 * np.pi / 1.0, 20001)
        w = (1.0, 1.13, 3.0)
        f = 1.0 * np.exp(1j * w[0] * t) + 0.4 * np.exp(-1j * w[1] * t + 0.3j) + 0.1 * np.exp(1j * w[2] * t)
        nf = NAFF(t)
        om, A, _ = nf.frecoder(f, nintvec=3)
        print(f"{n_per} periods: true (1.0, -1.13, 3.0) amps (1, 0.4, 0.1) -> NAFF lines {np.round(om, 6)} amps {np.round(A, 4)}")
