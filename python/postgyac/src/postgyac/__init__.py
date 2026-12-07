"""postgyac: postgkyl for GYACOMO.

Everything of postgkyl, plus:
  load      postgkyl's load, with the metadata of GYACOMO files in the context
  GData     postgkyl's GData with the verbs below as methods
  ifft      Fourier (kx, ky) coefficients to the real field on (x, y)
  part      re, im, abs, abs2 or phase of a complex frame, per component
  torus     the tube on the torus through postgkyl's map_to_torus

    import postgyac as pgy
    pgy.load('outputs/gyacomo-field_12.h5').ifft().select(z2=0.).plot()
    pgy.load('outputs/gyacomo-field_*.h5').ifft().collect()

The command line is ``pgyac`` (``pgyac -h``). postgkyl must be installed in the
environment; postgyac does not install it.
"""
from ._compat import pg  # noqa: F401  (checks postgkyl)
from postgkyl import *  # noqa: F401,F403
from postgkyl import __all__ as _pg_all

from .data import GData, load
from .ops import ifft, part, torus

__version__ = '0.1.0'
__all__ = [n for n in _pg_all if n not in ('load', 'GData', '__version__')] + \
          ['load', 'GData', 'ifft', 'part', 'torus', '__version__']
