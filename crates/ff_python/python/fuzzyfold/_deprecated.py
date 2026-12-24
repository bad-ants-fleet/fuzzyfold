"""Interfaces of fuzzyfold 0.5 that changed in 0.6, kept with a
DeprecationWarning for the Bio-protocol (Hartung et al. 2027). To be
removed after its proofs."""

import warnings
from pathlib import Path

# Plot style options of 0.5 and the field of plotting.Style they set.
_STYLE = {"fig_w": "fig_w", "title_size": "title", "label_size": "labels",
          "legend_size": "legend", "tick_size": "ticks"}


class Plotter:
    """Deprecated: use fuzzyfold.plotting.plot_timecourse."""

    @staticmethod
    def plot_timecourse(data, output=None, title=None, t_sep=None, show=True, **kwargs):
        """Plot macrostate occupancies (data: a Timecourse, or a .tln or
        .nxy file); returns the file written. Without an extension, output
        is a .pdf file. Other options as for plotting.plot_timecourse."""
        warnings.warn("fuzzyfold.Plotter is deprecated: use fuzzyfold.plotting.plot_timecourse",
                      DeprecationWarning, stacklevel=2)
        from . import plotting
        if output is None and not show:
            raise ValueError("Nothing to do: give an `output` file and/or set show=True")
        path = None if output is None else str(Path(output) if Path(output).suffix
                                                 else Path(output).with_suffix(".pdf"))
        style = {_STYLE[k]: kwargs.pop(k) for k in list(kwargs) if k in _STYLE}
        if style:
            kwargs["style"] = plotting.Style(**style)
        fig = plotting.plot_timecourse(data, path, title=title or "", t_sep=t_sep, **kwargs)
        if show:
            plotting.plt.show()
        else:
            plotting.plt.close(fig)
        return path
