# SPDX-License-Identifier: MIT
"""Native univariate sampling through explicit caller-owned RNG streams."""


from ._sampling_nd import SamplingNDMethods


class Sampling(SamplingNDMethods):
    """Batch sampling for 109 continuous and 21 discrete families.

    Vector methods take a library-owned state and a nonnegative sample count.
    The corresponding *_nd methods accept tuple sizes and broadcast parameters.
    Both return float64 samples, including for discrete families. Numerical NaNs
    follow the native sampler; call-level extent/state errors raise ValueError.
    """
    def __init__(self, api):
        self._bridge = api.sampling_bridge
        self._nd_bridge = getattr(api, "sampling_nd", None)

    def _draw(self, family, state, size, parameters, out):
        result = getattr(self._bridge, family)(
            state, n_samples=size, out=None if out is None else {'samples': out}, **parameters)
        if result.status:
            raise ValueError(f'Sampling adapter failed: status {result.status}')
        return result.outputs['samples']

    def normal(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw normal variates; advance only the supplied native stream."""
        return self._draw('normal', state, size,
            {'loc': loc, 'scale': scale}, out)

    def uniform(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw uniform variates; advance only the supplied native stream."""
        return self._draw('uniform', state, size,
            {'loc': loc, 'scale': scale}, out)

    def exponential(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw exponential variates; advance only the supplied native stream."""
        return self._draw('exponential', state, size,
            {'loc': loc, 'scale': scale}, out)

    def laplace(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw laplace variates; advance only the supplied native stream."""
        return self._draw('laplace', state, size,
            {'loc': loc, 'scale': scale}, out)

    def logistic(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw logistic variates; advance only the supplied native stream."""
        return self._draw('logistic', state, size,
            {'loc': loc, 'scale': scale}, out)

    def cauchy(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw cauchy variates; advance only the supplied native stream."""
        return self._draw('cauchy', state, size,
            {'loc': loc, 'scale': scale}, out)

    def rayleigh(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw rayleigh variates; advance only the supplied native stream."""
        return self._draw('rayleigh', state, size,
            {'loc': loc, 'scale': scale}, out)

    def gamma(self, state, size, *, a, loc=0.0, scale=1.0, out=None):
        """Draw gamma variates; advance only the supplied native stream."""
        return self._draw('gamma', state, size,
            {'a': a, 'loc': loc, 'scale': scale}, out)

    def chi2(self, state, size, *, df, loc=0.0, scale=1.0, out=None):
        """Draw chi2 variates; advance only the supplied native stream."""
        return self._draw('chi2', state, size,
            {'df': df, 'loc': loc, 'scale': scale}, out)

    def t(self, state, size, *, df, loc=0.0, scale=1.0, out=None):
        """Draw t variates; advance only the supplied native stream."""
        return self._draw('t', state, size,
            {'df': df, 'loc': loc, 'scale': scale}, out)

    def lognormal(self, state, size, *, s, loc=0.0, scale=1.0, out=None):
        """Draw lognormal variates; advance only the supplied native stream."""
        return self._draw('lognormal', state, size,
            {'s': s, 'loc': loc, 'scale': scale}, out)

    def weibull(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw weibull variates; advance only the supplied native stream."""
        return self._draw('weibull', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def pareto(self, state, size, *, b, loc=0.0, scale=1.0, out=None):
        """Draw pareto variates; advance only the supplied native stream."""
        return self._draw('pareto', state, size,
            {'b': b, 'loc': loc, 'scale': scale}, out)

    def beta(self, state, size, *, a, b, loc=0.0, scale=1.0, out=None):
        """Draw beta variates; advance only the supplied native stream."""
        return self._draw('beta', state, size,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale}, out)

    def f(self, state, size, *, dfn, dfd, loc=0.0, scale=1.0, out=None):
        """Draw f variates; advance only the supplied native stream."""
        return self._draw('f', state, size,
            {'dfn': dfn, 'dfd': dfd, 'loc': loc, 'scale': scale}, out)

    def gumbel_r(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw gumbel_r variates; advance only the supplied native stream."""
        return self._draw('gumbel_r', state, size,
            {'loc': loc, 'scale': scale}, out)

    def gumbel_l(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw gumbel_l variates; advance only the supplied native stream."""
        return self._draw('gumbel_l', state, size,
            {'loc': loc, 'scale': scale}, out)

    def powerlaw(self, state, size, *, a, loc=0.0, scale=1.0, out=None):
        """Draw powerlaw variates; advance only the supplied native stream."""
        return self._draw('powerlaw', state, size,
            {'a': a, 'loc': loc, 'scale': scale}, out)

    def triang(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw triang variates; advance only the supplied native stream."""
        return self._draw('triang', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def genpareto(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw genpareto variates; advance only the supplied native stream."""
        return self._draw('genpareto', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def arcsine(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw arcsine variates; advance only the supplied native stream."""
        return self._draw('arcsine', state, size,
            {'loc': loc, 'scale': scale}, out)

    def halfnorm(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw halfnorm variates; advance only the supplied native stream."""
        return self._draw('halfnorm', state, size,
            {'loc': loc, 'scale': scale}, out)

    def halfcauchy(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw halfcauchy variates; advance only the supplied native stream."""
        return self._draw('halfcauchy', state, size,
            {'loc': loc, 'scale': scale}, out)

    def lomax(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw lomax variates; advance only the supplied native stream."""
        return self._draw('lomax', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def chi(self, state, size, *, df, loc=0.0, scale=1.0, out=None):
        """Draw chi variates; advance only the supplied native stream."""
        return self._draw('chi', state, size,
            {'df': df, 'loc': loc, 'scale': scale}, out)

    def maxwell(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw maxwell variates; advance only the supplied native stream."""
        return self._draw('maxwell', state, size,
            {'loc': loc, 'scale': scale}, out)

    def cosine(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw cosine variates; advance only the supplied native stream."""
        return self._draw('cosine', state, size,
            {'loc': loc, 'scale': scale}, out)

    def semicircular(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw semicircular variates; advance only the supplied native stream."""
        return self._draw('semicircular', state, size,
            {'loc': loc, 'scale': scale}, out)

    def anglit(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw anglit variates; advance only the supplied native stream."""
        return self._draw('anglit', state, size,
            {'loc': loc, 'scale': scale}, out)

    def moyal(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw moyal variates; advance only the supplied native stream."""
        return self._draw('moyal', state, size,
            {'loc': loc, 'scale': scale}, out)

    def bernoulli(self, state, size, *, p, loc=0.0, out=None):
        """Draw bernoulli variates; advance only the supplied native stream."""
        return self._draw('bernoulli', state, size,
            {'p': p, 'loc': loc}, out)

    def poisson(self, state, size, *, mu, loc=0.0, out=None):
        """Draw poisson variates; advance only the supplied native stream."""
        return self._draw('poisson', state, size,
            {'mu': mu, 'loc': loc}, out)

    def geometric(self, state, size, *, p, loc=0.0, out=None):
        """Draw geometric variates; advance only the supplied native stream."""
        return self._draw('geometric', state, size,
            {'p': p, 'loc': loc}, out)

    def binomial(self, state, size, *, n, p, loc=0.0, out=None):
        """Draw binomial variates; advance only the supplied native stream."""
        return self._draw('binomial', state, size,
            {'n': n, 'p': p, 'loc': loc}, out)

    def negative_binomial(self, state, size, *, n, p, loc=0.0, out=None):
        """Draw negative_binomial variates; advance only the supplied native stream."""
        return self._draw('negative_binomial', state, size,
            {'n': n, 'p': p, 'loc': loc}, out)

    def hypsecant(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw hypsecant variates; advance only the supplied native stream."""
        return self._draw('hypsecant', state, size,
            {'loc': loc, 'scale': scale}, out)

    def halflogistic(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw halflogistic variates; advance only the supplied native stream."""
        return self._draw('halflogistic', state, size,
            {'loc': loc, 'scale': scale}, out)

    def invgamma(self, state, size, *, a, loc=0.0, scale=1.0, out=None):
        """Draw invgamma variates; advance only the supplied native stream."""
        return self._draw('invgamma', state, size,
            {'a': a, 'loc': loc, 'scale': scale}, out)

    def invgauss(self, state, size, *, mu, loc=0.0, scale=1.0, out=None):
        """Draw invgauss variates; advance only the supplied native stream."""
        return self._draw('invgauss', state, size,
            {'mu_shape': mu, 'loc': loc, 'scale': scale}, out)

    def levy(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw levy variates; advance only the supplied native stream."""
        return self._draw('levy', state, size,
            {'loc': loc, 'scale': scale}, out)

    def loglaplace(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw loglaplace variates; advance only the supplied native stream."""
        return self._draw('loglaplace', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def bradford(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw bradford variates; advance only the supplied native stream."""
        return self._draw('bradford', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def truncexpon(self, state, size, *, b, loc=0.0, scale=1.0, out=None):
        """Draw truncexpon variates; advance only the supplied native stream."""
        return self._draw('truncexpon', state, size,
            {'b': b, 'loc': loc, 'scale': scale}, out)

    def fisk(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw fisk variates; advance only the supplied native stream."""
        return self._draw('fisk', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def dweibull(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw dweibull variates; advance only the supplied native stream."""
        return self._draw('dweibull', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def alpha(self, state, size, *, a, loc=0.0, scale=1.0, out=None):
        """Draw alpha variates; advance only the supplied native stream."""
        return self._draw('alpha', state, size,
            {'a': a, 'loc': loc, 'scale': scale}, out)

    def fatiguelife(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw fatiguelife variates; advance only the supplied native stream."""
        return self._draw('fatiguelife', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def genlogistic(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw genlogistic variates; advance only the supplied native stream."""
        return self._draw('genlogistic', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def gennorm(self, state, size, *, beta, loc=0.0, scale=1.0, out=None):
        """Draw gennorm variates; advance only the supplied native stream."""
        return self._draw('gennorm', state, size,
            {'beta': beta, 'loc': loc, 'scale': scale}, out)

    def nakagami(self, state, size, *, nu, loc=0.0, scale=1.0, out=None):
        """Draw nakagami variates; advance only the supplied native stream."""
        return self._draw('nakagami', state, size,
            {'nu': nu, 'loc': loc, 'scale': scale}, out)

    def powernorm(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw powernorm variates; advance only the supplied native stream."""
        return self._draw('powernorm', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def loggamma(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw loggamma variates; advance only the supplied native stream."""
        return self._draw('loggamma', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def wald(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw wald variates; advance only the supplied native stream."""
        return self._draw('wald', state, size,
            {'loc': loc, 'scale': scale}, out)

    def gompertz(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw gompertz variates; advance only the supplied native stream."""
        return self._draw('gompertz', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def invweibull(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw invweibull variates; advance only the supplied native stream."""
        return self._draw('invweibull', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def betaprime(self, state, size, *, a, b, loc=0.0, scale=1.0, out=None):
        """Draw betaprime variates; advance only the supplied native stream."""
        return self._draw('betaprime', state, size,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale}, out)

    def burr12(self, state, size, *, c, d, loc=0.0, scale=1.0, out=None):
        """Draw burr12 variates; advance only the supplied native stream."""
        return self._draw('burr12', state, size,
            {'c': c, 'd': d, 'loc': loc, 'scale': scale}, out)

    def genhalflogistic(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw genhalflogistic variates; advance only the supplied native stream."""
        return self._draw('genhalflogistic', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def exponpow(self, state, size, *, b, loc=0.0, scale=1.0, out=None):
        """Draw exponpow variates; advance only the supplied native stream."""
        return self._draw('exponpow', state, size,
            {'b': b, 'loc': loc, 'scale': scale}, out)

    def exponweib(self, state, size, *, a, c, loc=0.0, scale=1.0, out=None):
        """Draw exponweib variates; advance only the supplied native stream."""
        return self._draw('exponweib', state, size,
            {'a': a, 'c': c, 'loc': loc, 'scale': scale}, out)

    def powerlognorm(self, state, size, *, c, s, loc=0.0, scale=1.0, out=None):
        """Draw powerlognorm variates; advance only the supplied native stream."""
        return self._draw('powerlognorm', state, size,
            {'c': c, 's': s, 'loc': loc, 'scale': scale}, out)

    def levy_l(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw levy_l variates; advance only the supplied native stream."""
        return self._draw('levy_l', state, size,
            {'loc': loc, 'scale': scale}, out)

    def weibull_max(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw weibull_max variates; advance only the supplied native stream."""
        return self._draw('weibull_max', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def rdist(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw rdist variates; advance only the supplied native stream."""
        return self._draw('rdist', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def skewcauchy(self, state, size, *, a, loc=0.0, scale=1.0, out=None):
        """Draw skewcauchy variates; advance only the supplied native stream."""
        return self._draw('skewcauchy', state, size,
            {'a': a, 'loc': loc, 'scale': scale}, out)

    def dgamma(self, state, size, *, a, loc=0.0, scale=1.0, out=None):
        """Draw dgamma variates; advance only the supplied native stream."""
        return self._draw('dgamma', state, size,
            {'a': a, 'loc': loc, 'scale': scale}, out)

    def laplace_asymmetric(self, state, size, *, kappa, loc=0.0, scale=1.0, out=None):
        """Draw laplace_asymmetric variates; advance only the supplied native stream."""
        return self._draw('laplace_asymmetric', state, size,
            {'kappa': kappa, 'loc': loc, 'scale': scale}, out)

    def truncnorm(self, state, size, *, a, b, loc=0.0, scale=1.0, out=None):
        """Draw truncnorm variates; advance only the supplied native stream."""
        return self._draw('truncnorm', state, size,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale}, out)

    def loguniform(self, state, size, *, a, b, loc=0.0, scale=1.0, out=None):
        """Draw loguniform variates; advance only the supplied native stream."""
        return self._draw('loguniform', state, size,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale}, out)

    def foldnorm(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw foldnorm variates; advance only the supplied native stream."""
        return self._draw('foldnorm', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def foldcauchy(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw foldcauchy variates; advance only the supplied native stream."""
        return self._draw('foldcauchy', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def recipinvgauss(self, state, size, *, mu, loc=0.0, scale=1.0, out=None):
        """Draw recipinvgauss variates; advance only the supplied native stream."""
        return self._draw('recipinvgauss', state, size,
            {'mu_shape': mu, 'loc': loc, 'scale': scale}, out)

    def truncpareto(self, state, size, *, b, c, loc=0.0, scale=1.0, out=None):
        """Draw truncpareto variates; advance only the supplied native stream."""
        return self._draw('truncpareto', state, size,
            {'b': b, 'c': c, 'loc': loc, 'scale': scale}, out)

    def exponnorm(self, state, size, *, K, loc=0.0, scale=1.0, out=None):
        """Draw exponnorm variates; advance only the supplied native stream."""
        return self._draw('exponnorm', state, size,
            {'k': K, 'loc': loc, 'scale': scale}, out)

    def johnsonsb(self, state, size, *, a, b, loc=0.0, scale=1.0, out=None):
        """Draw johnsonsb variates; advance only the supplied native stream."""
        return self._draw('johnsonsb', state, size,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale}, out)

    def johnsonsu(self, state, size, *, a, b, loc=0.0, scale=1.0, out=None):
        """Draw johnsonsu variates; advance only the supplied native stream."""
        return self._draw('johnsonsu', state, size,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale}, out)

    def trapezoid(self, state, size, *, c, d, loc=0.0, scale=1.0, out=None):
        """Draw trapezoid variates; advance only the supplied native stream."""
        return self._draw('trapezoid', state, size,
            {'c': c, 'd': d, 'loc': loc, 'scale': scale}, out)

    def burr(self, state, size, *, c, d, loc=0.0, scale=1.0, out=None):
        """Draw burr variates; advance only the supplied native stream."""
        return self._draw('burr', state, size,
            {'c': c, 'd': d, 'loc': loc, 'scale': scale}, out)

    def mielke(self, state, size, *, k, s, loc=0.0, scale=1.0, out=None):
        """Draw mielke variates; advance only the supplied native stream."""
        return self._draw('mielke', state, size,
            {'k': k, 's': s, 'loc': loc, 'scale': scale}, out)

    def gibrat(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw gibrat variates; advance only the supplied native stream."""
        return self._draw('gibrat', state, size,
            {'loc': loc, 'scale': scale}, out)

    def wrapcauchy(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw wrapcauchy variates; advance only the supplied native stream."""
        return self._draw('wrapcauchy', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def genextreme(self, state, size, *, c, loc=0.0, scale=1.0, out=None):
        """Draw genextreme variates; advance only the supplied native stream."""
        return self._draw('genextreme', state, size,
            {'c': c, 'loc': loc, 'scale': scale}, out)

    def kappa3(self, state, size, *, a, loc=0.0, scale=1.0, out=None):
        """Draw kappa3 variates; advance only the supplied native stream."""
        return self._draw('kappa3', state, size,
            {'a': a, 'loc': loc, 'scale': scale}, out)

    def kappa4(self, state, size, *, h, k, loc=0.0, scale=1.0, out=None):
        """Draw kappa4 variates; advance only the supplied native stream."""
        return self._draw('kappa4', state, size,
            {'h': h, 'k': k, 'loc': loc, 'scale': scale}, out)

    def truncweibull_min(self, state, size, *, c, a, b, loc=0.0, scale=1.0, out=None):
        """Draw truncweibull_min variates; advance only the supplied native stream."""
        return self._draw('truncweibull_min', state, size,
            {'c': c, 'a': a, 'b': b, 'loc': loc, 'scale': scale}, out)

    def gengamma(self, state, size, *, a, c, loc=0.0, scale=1.0, out=None):
        """Draw gengamma variates; advance only the supplied native stream."""
        return self._draw('gengamma', state, size,
            {'a': a, 'c': c, 'loc': loc, 'scale': scale}, out)

    def halfgennorm(self, state, size, *, beta, loc=0.0, scale=1.0, out=None):
        """Draw halfgennorm variates; advance only the supplied native stream."""
        return self._draw('halfgennorm', state, size,
            {'beta': beta, 'loc': loc, 'scale': scale}, out)

    def argus(self, state, size, *, chi, loc=0.0, scale=1.0, out=None):
        """Draw argus variates; advance only the supplied native stream."""
        return self._draw('argus', state, size,
            {'chi': chi, 'loc': loc, 'scale': scale}, out)

    def erlang(self, state, size, *, a, loc=0.0, scale=1.0, out=None):
        """Draw erlang variates; advance only the supplied native stream."""
        return self._draw('erlang', state, size,
            {'a': a, 'loc': loc, 'scale': scale}, out)

    def crystalball(self, state, size, *, beta, m, loc=0.0, scale=1.0, out=None):
        """Draw crystalball variates; advance only the supplied native stream."""
        return self._draw('crystalball', state, size,
            {'beta': beta, 'm': m, 'loc': loc, 'scale': scale}, out)

    def jf_skew_t(self, state, size, *, a, b, loc=0.0, scale=1.0, out=None):
        """Draw jf_skew_t variates; advance only the supplied native stream."""
        return self._draw('jf_skew_t', state, size,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale}, out)

    def pearson3(self, state, size, *, skew, loc=0.0, scale=1.0, out=None):
        """Draw pearson3 variates; advance only the supplied native stream."""
        return self._draw('pearson3', state, size,
            {'skew': skew, 'loc': loc, 'scale': scale}, out)

    def rel_breitwigner(self, state, size, *, rho, loc=0.0, scale=1.0, out=None):
        """Draw rel_breitwigner variates; advance only the supplied native stream."""
        return self._draw('rel_breitwigner', state, size,
            {'rho': rho, 'loc': loc, 'scale': scale}, out)

    def genexpon(self, state, size, *, a, b, c, loc=0.0, scale=1.0, out=None):
        """Draw genexpon variates; advance only the supplied native stream."""
        return self._draw('genexpon', state, size,
            {'a': a, 'b': b, 'c': c, 'loc': loc, 'scale': scale}, out)

    def skewnorm(self, state, size, *, a, loc=0.0, scale=1.0, out=None):
        """Draw skewnorm variates; advance only the supplied native stream."""
        return self._draw('skewnorm', state, size,
            {'a': a, 'loc': loc, 'scale': scale}, out)

    def tukeylambda(self, state, size, *, lam, loc=0.0, scale=1.0, out=None):
        """Draw tukeylambda variates; advance only the supplied native stream."""
        return self._draw('tukeylambda', state, size,
            {'lam': lam, 'loc': loc, 'scale': scale}, out)

    def rice(self, state, size, *, b, loc=0.0, scale=1.0, out=None):
        """Draw rice variates; advance only the supplied native stream."""
        return self._draw('rice', state, size,
            {'b': b, 'loc': loc, 'scale': scale}, out)

    def dpareto_lognorm(self, state, size, *, u, s, a, b, loc=0.0, scale=1.0, out=None):
        """Draw dpareto_lognorm variates; advance only the supplied native stream."""
        return self._draw('dpareto_lognorm', state, size,
            {'u': u, 's': s, 'a': a, 'b': b, 'loc': loc, 'scale': scale}, out)

    def vonmises(self, state, size, *, kappa, loc=0.0, scale=1.0, out=None):
        """Draw vonmises variates; advance only the supplied native stream."""
        return self._draw('vonmises', state, size,
            {'kappa': kappa, 'loc': loc, 'scale': scale}, out)

    def vonmises_line(self, state, size, *, kappa, loc=0.0, scale=1.0, out=None):
        """Draw vonmises_line variates; advance only the supplied native stream."""
        return self._draw('vonmises_line', state, size,
            {'kappa': kappa, 'loc': loc, 'scale': scale}, out)

    def kstwobign(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw kstwobign variates; advance only the supplied native stream."""
        return self._draw('kstwobign', state, size,
            {'loc': loc, 'scale': scale}, out)

    def irwinhall(self, state, size, *, n, loc=0.0, scale=1.0, out=None):
        """Draw irwinhall variates; advance only the supplied native stream."""
        return self._draw('irwinhall', state, size,
            {'n': n, 'loc': loc, 'scale': scale}, out)

    def ksone(self, state, size, *, n, loc=0.0, scale=1.0, out=None):
        """Draw ksone variates; advance only the supplied native stream."""
        return self._draw('ksone', state, size,
            {'n': n, 'loc': loc, 'scale': scale}, out)

    def kstwo(self, state, size, *, n, loc=0.0, scale=1.0, out=None):
        """Draw kstwo variates; advance only the supplied native stream."""
        return self._draw('kstwo', state, size,
            {'n': n, 'loc': loc, 'scale': scale}, out)

    def ncx2(self, state, size, *, df, nc, loc=0.0, scale=1.0, out=None):
        """Draw ncx2 variates; advance only the supplied native stream."""
        return self._draw('ncx2', state, size,
            {'df': df, 'nc': nc, 'loc': loc, 'scale': scale}, out)

    def ncf(self, state, size, *, dfn, dfd, nc, loc=0.0, scale=1.0, out=None):
        """Draw ncf variates; advance only the supplied native stream."""
        return self._draw('ncf', state, size,
            {'dfn': dfn, 'dfd': dfd, 'nc': nc, 'loc': loc, 'scale': scale}, out)

    def randint(self, state, size, *, low, high, loc=0.0, out=None):
        """Draw randint variates; advance only the supplied native stream."""
        return self._draw('randint', state, size,
            {'low': low, 'high': high, 'loc': loc}, out)

    def planck(self, state, size, *, lambda_, loc=0.0, out=None):
        """Draw planck variates; advance only the supplied native stream."""
        return self._draw('planck', state, size,
            {'lambda_': lambda_, 'loc': loc}, out)

    def dlaplace(self, state, size, *, a, loc=0.0, out=None):
        """Draw dlaplace variates; advance only the supplied native stream."""
        return self._draw('dlaplace', state, size,
            {'a': a, 'loc': loc}, out)

    def logser(self, state, size, *, p, loc=0.0, out=None):
        """Draw logser variates; advance only the supplied native stream."""
        return self._draw('logser', state, size,
            {'p': p, 'loc': loc}, out)

    def betabinom(self, state, size, *, n, a, b, loc=0.0, out=None):
        """Draw betabinom variates; advance only the supplied native stream."""
        return self._draw('betabinom', state, size,
            {'n': n, 'a': a, 'b': b, 'loc': loc}, out)

    def hypergeom(self, state, size, *, M, n, N, loc=0.0, out=None):
        """Draw hypergeom variates; advance only the supplied native stream."""
        return self._draw('hypergeom', state, size,
            {'m': M, 'n': n, 'draws': N, 'loc': loc}, out)

    def nhypergeom(self, state, size, *, M, n, r, loc=0.0, out=None):
        """Draw nhypergeom variates; advance only the supplied native stream."""
        return self._draw('nhypergeom', state, size,
            {'m': M, 'n': n, 'r': r, 'loc': loc}, out)

    def boltzmann(self, state, size, *, lambda_, N, loc=0.0, out=None):
        """Draw boltzmann variates; advance only the supplied native stream."""
        return self._draw('boltzmann', state, size,
            {'lambda_': lambda_, 'n': N, 'loc': loc}, out)

    def betanbinom(self, state, size, *, n, a, b, loc=0.0, out=None):
        """Draw betanbinom variates; advance only the supplied native stream."""
        return self._draw('betanbinom', state, size,
            {'n': n, 'a': a, 'b': b, 'loc': loc}, out)

    def yulesimon(self, state, size, *, alpha, loc=0.0, out=None):
        """Draw yulesimon variates; advance only the supplied native stream."""
        return self._draw('yulesimon', state, size,
            {'alpha': alpha, 'loc': loc}, out)

    def zipf(self, state, size, *, a, loc=0.0, out=None):
        """Draw zipf variates; advance only the supplied native stream."""
        return self._draw('zipf', state, size,
            {'a': a, 'loc': loc}, out)

    def zipfian(self, state, size, *, a, n, loc=0.0, out=None):
        """Draw zipfian variates; advance only the supplied native stream."""
        return self._draw('zipfian', state, size,
            {'a': a, 'n': n, 'loc': loc}, out)

    def geninvgauss(self, state, size, *, p, b, loc=0.0, scale=1.0, out=None):
        """Draw geninvgauss variates; advance only the supplied native stream."""
        return self._draw('geninvgauss', state, size,
            {'p': p, 'b': b, 'loc': loc, 'scale': scale}, out)

    def norminvgauss(self, state, size, *, a, b, loc=0.0, scale=1.0, out=None):
        """Draw norminvgauss variates; advance only the supplied native stream."""
        return self._draw('norminvgauss', state, size,
            {'a': a, 'b': b, 'loc': loc, 'scale': scale}, out)

    def skellam(self, state, size, *, mu1, mu2, loc=0.0, out=None):
        """Draw skellam variates; advance only the supplied native stream."""
        return self._draw('skellam', state, size,
            {'mu1': mu1, 'mu2': mu2, 'loc': loc}, out)

    def genhyperbolic(self, state, size, *, p, a, b, loc=0.0, scale=1.0, out=None):
        """Draw genhyperbolic variates; advance only the supplied native stream."""
        return self._draw('genhyperbolic', state, size,
            {'p': p, 'a': a, 'b': b, 'loc': loc, 'scale': scale}, out)

    def nchypergeom_fisher(self, state, size, *, M, n, N, odds, loc=0.0, out=None):
        """Draw nchypergeom_fisher variates; advance only the supplied native stream."""
        return self._draw('nchypergeom_fisher', state, size,
            {'m': M, 'n': n, 'draws': N, 'odds': odds, 'loc': loc}, out)

    def nct(self, state, size, *, df, nc, loc=0.0, scale=1.0, out=None):
        """Draw nct variates; advance only the supplied native stream."""
        return self._draw('nct', state, size,
            {'df': df, 'nc': nc, 'loc': loc, 'scale': scale}, out)

    def gausshyper(self, state, size, *, a, b, c, z, loc=0.0, scale=1.0, out=None):
        """Draw gausshyper variates; advance only the supplied native stream."""
        return self._draw('gausshyper', state, size,
            {'a': a, 'b': b, 'c': c, 'z': z, 'loc': loc, 'scale': scale}, out)

    def landau(self, state, size, *, loc=0.0, scale=1.0, out=None):
        """Draw landau variates; advance only the supplied native stream."""
        return self._draw('landau', state, size,
            {'loc': loc, 'scale': scale}, out)

    def nchypergeom_wallenius(self, state, size, *, M, n, N, odds, loc=0.0, out=None):
        """Draw nchypergeom_wallenius variates; advance only the supplied native stream."""
        return self._draw('nchypergeom_wallenius', state, size,
            {'m': M, 'n': n, 'draws': N, 'odds': odds, 'loc': loc}, out)

    def poisson_binom(self, state, size, *, p, loc=0.0, out=None):
        """Draw poisson_binom variates; advance only the supplied native stream."""
        return self._draw('poisson_binom', state, size,
            {'p': p, 'loc': loc}, out)

    def levy_stable(self, state, size, *, alpha, beta, loc=0.0, scale=1.0, out=None):
        """Draw levy_stable variates; advance only the supplied native stream."""
        return self._draw('levy_stable', state, size,
            {'alpha': alpha, 'beta': beta, 'loc': loc, 'scale': scale}, out)

    def studentized_range(self, state, size, *, k, df, loc=0.0, scale=1.0, out=None):
        """Draw studentized_range variates; advance only the supplied native stream."""
        return self._draw('studentized_range', state, size,
            {'k': k, 'df': df, 'loc': loc, 'scale': scale}, out)
