import unittest

class TestPlotting(unittest.TestCase):
    def test_plot_2d_posterior(self):
        from catplot.plotting import Posterior2D
        import matplotlib.pyplot as plt

        metafile = "/data/www.astro/daniel/asimov/o3-bns/S190531n/bilby-roq-cosmo-2/pesummary/samples/posterior_samples.h5"

        fig, ax = plt.subplots()
        Posterior2D.plot(metafile=metafile, ax=ax)

        # Here you would add assertions to check if the plot was created correctly.
        # For example, checking if certain elements exist in the ax object.
        self.assertIsNotNone(ax)