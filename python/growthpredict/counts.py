"""Count observation support and negative-binomial arithmetic shared by the likelihoods."""

import numpy as np
from scipy.special import gammaln

from .errors import GrowthPredictError


def validate_count_observations(y, method, condition_on_first=False):
    """Reject non-count rows in the likelihood. Row indices are one-based."""
    if method not in (1, 3, 4, 5):
        return
    first = int(bool(condition_on_first))
    values = np.asarray(y).ravel()[first:]
    bad = (~np.isfinite(values) | (np.imag(values) != 0)
           | (values.real < 0) | (values.real != np.floor(values.real)))
    if np.any(bad):
        i = int(np.argmax(bad))
        raise GrowthPredictError(
            "GrowthPredict:InvalidCount",
            f"Count likelihoods require finite nonnegative integers. "
            f"Found {values[i]} at row {first+i+1}. Check for corrections after differencing.",
        )


def _log1p_ratio(v):
    """log(1+v)/v extended continuously to v=0."""
    return np.divide(np.log1p(v), v, out=np.ones_like(v), where=v != 0)


def negbin_nll(mu, y, alpha, power):
    """NLL without log(y!), for positive means and variance mu + alpha * mu**power.

    Write v = alpha * mu**(power-1), m = mu/v. Avoid subtracting large
    log-gammas at large shape m and preserve log(m) at very small shapes.
    The work per row is independent of the observed count.
    """
    log_mu = np.log(mu)
    log_v = np.log(alpha) + (power - 1) * log_mu
    log_m = log_mu - log_v
    large = log_m >= np.log(256.0)
    terms = np.empty_like(mu)

    if np.any(large):
        # Stirling expansion of log Gamma(m+y) - log Gamma(m) - y*log(m).
        # At m >= 256 the first omitted term is <= 1/(1260*256**5).
        # Work in inverse shape so even m beyond float range is safe.
        k = y[large]
        inv = np.exp(-log_m[large])
        x = k * inv
        inv_next = inv / (1 + x)
        correction = (k * (_log1p_ratio(x) - 1) + (k - .5) * np.log1p(x)
                      + (inv_next - inv) / 12 - (inv_next**3 - inv**3) / 360)
        v = np.exp(log_v[large])
        terms[large] = (correction + k * (log_mu[large] - np.log1p(v))
                        - mu[large] * _log1p_ratio(v))

    if np.any(~large):
        # Gamma(m) = Gamma(1+m)/m avoids overflow for very small m.
        # At k=0 the rising factorial is exactly one, even if m underflows.
        lm = log_m[~large]
        m = np.exp(lm)
        k = y[~large]
        rising = np.zeros_like(m)
        pos = k > 0
        rising[pos] = gammaln(m[pos]+k[pos]) - gammaln(1+m[pos]) + lm[pos]
        x = log_v[~large]
        terms[~large] = rising - k * np.logaddexp(0, -x) - m * np.logaddexp(0, x)

    return -np.sum(terms)
