import numpy as np

from catplot.multiples import (
    PARAMETERS,
    _summarise_property,
    bounded_kde,
    jensen_shannon_divergence,
    split_pages,
)


def test_reflected_kde_integrates_to_one_on_bounded_support():
    rng = np.random.default_rng(1)
    samples = rng.uniform(0, 1, 5000)
    grid = np.linspace(0, 1, 501)
    density = bounded_kde(samples, grid, bounds=(0, 1))
    assert abs(np.trapz(density, grid) - 1) < 0.02
    # No depletion at the edges of a flat distribution
    assert density[0] > 0.8 and density[-1] > 0.8


def test_kde_has_no_support_outside_bounds():
    rng = np.random.default_rng(2)
    samples = np.abs(rng.normal(size=3000))
    grid = np.linspace(-1, 4, 200)
    density = bounded_kde(samples, grid, bounds=(0, None))
    assert np.all(density[grid < 0] == 0)


def test_jsd_limits():
    x = np.linspace(-10, 10, 2000)
    p = np.exp(-0.5 * (x + 6) ** 2)
    q = np.exp(-0.5 * (x - 6) ** 2)
    assert jensen_shannon_divergence(p, p) == 0
    assert abs(jensen_shannon_divergence(p, q) - 1) < 1e-6
    assert jensen_shannon_divergence(p, q) == jensen_shannon_divergence(q, p)


def test_split_pages_is_balanced():
    pages = split_pages(list(range(28)), 14)
    assert [len(p) for p in pages] == [14, 14]
    pages = split_pages(list(range(29)), 14)
    assert sorted(len(p) for p in pages) == [9, 10, 10]
    assert split_pages(list(range(5)), 0) == [list(range(5))]


def _mass_ratio_prior(rng, n, lowest):
    """Samples of q for a prior uniform in the component masses, by inverting its CDF."""
    q = np.linspace(lowest, 1, 20001)
    cdf = np.cumsum((1 + q) ** 0.4 * q**-1.2)
    return np.interp(rng.random(n), cdf / cdf[-1], q)


def test_mass_ratio_prior_keeps_its_lower_edge():
    rng = np.random.default_rng(3)
    prior = _mass_ratio_prior(rng, 5000, 0.05)
    grid, _, density, _, _ = _summarise_property(
        rng.beta(5, 2, 5000) * 0.95 + 0.05, prior, PARAMETERS["mass_ratio"]
    )
    step = grid[1] - grid[0]
    area = step * (density.sum() - 0.5 * (density[0] + density[-1]))
    # Without the bound a tenth of the prior leaks below 0.05 and the curve dips there
    assert abs(area - 1) < 0.01
    assert density[0] > 0.95 * density.max()


def test_bound_is_dropped_if_the_samples_cross_it():
    rng = np.random.default_rng(4)
    prior = _mass_ratio_prior(rng, 5000, 0.01)
    unbounded = {**PARAMETERS["mass_ratio"], "bounds": (None, 1)}
    got = _summarise_property(prior, prior, PARAMETERS["mass_ratio"])[2]
    assert np.allclose(got, _summarise_property(prior, prior, unbounded)[2])
