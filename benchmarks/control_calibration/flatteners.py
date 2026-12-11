"""Apply the same window settings to observed and injected photometry."""

from quicklook.notch_locor import notch_flatten
from wotan import flatten


def reduce_window(time, flux, method):
    t = time - time[0]
    if method == "notch":
        return notch_flatten(t, flux, window_length=0.5)
    return flatten(
        t,
        flux,
        method=method,
        window_length=0.5,
        kernel="matern",
        kernel_size=0.5,
        return_trend=True,
    )
