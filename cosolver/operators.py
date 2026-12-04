"""Assembly of the collision matrices of a species pair at a given k_perp."""
import numpy as np

from . import dk, dougherty
from .landau import LandauPair
from .lorentz import LorentzPair
from .sugama import ImprovedSugamaPair, SugamaPair
from .species import mass_ratio, temperature_ratio

MODELS = ("SG", "IS", "LD", "LR", "DG")


class PairOperator:
    """Test and field matrices of species a colliding on species b.

    The matrices act on the Hermite-Laguerre moments of the non-adiabatic part
    of the distribution functions (test: of a, field: of b) and are per unit
    nu_ab. The k_perp independent pieces are computed once.
    """

    def __init__(self, model, pmax, jmax, a, b):
        if model not in MODELS:
            raise ValueError(f"unknown model {model!r}, expected one of {MODELS}")
        self.model, self.pmax, self.jmax, self.a, self.b = model, pmax, jmax, a, b
        self.mu, self.tau = mass_ratio(a, b), temperature_ratio(a, b)
        self._dk = None
        self._gk = None

    def drift_kinetic(self):
        """Matrices at k_perp = 0."""
        if self._dk is None:
            if self.model not in dk.DK_MODELS:
                raise NotImplementedError(f"drift-kinetic {self.model}")
            self._dk = dk.pair_matrices(self.pmax, self.jmax, self.mu, self.tau, self.model)
        return self._dk

    def matrices(self, kperp):
        """(test, field) at k_perp (rho_s units)."""
        if self.model == "DG":
            return self._dougherty(kperp)
        if self.model in GK_BUILDERS:
            if self._gk is None:
                self._gk = GK_BUILDERS[self.model](self.pmax, self.jmax, self.a, self.b)
            return self._gk.matrices(kperp)
        if kperp == 0.0:
            return self.drift_kinetic()
        raise NotImplementedError(f"finite k_perp for model {self.model}")

    def _dougherty(self, kperp):
        """Like-species operator only, as GYACOMO's built-in Dougherty."""
        if self.a is self.b or self.a == self.b:
            return dougherty.analytic(self.pmax, self.jmax, float(self.a.larmor(kperp)))
        size = (self.pmax + 1) * (self.jmax + 1)
        return np.zeros((size, size)), np.zeros((size, size))


GK_BUILDERS = {"SG": SugamaPair, "IS": ImprovedSugamaPair, "LR": LorentzPair,
               "LD": LandauPair}


class FileOperators:
    """The six matrices GYACOMO reads for an (electrons, ions) plasma."""

    def __init__(self, model, pmax, jmax, electrons, ions, legacy_ee=False):
        """legacy_ee: store for the electrons the like-species matrix evaluated at
        the ion Larmor radius. Not physical; the Coulomb and Lorentz results of
        Hoffmann, Frei & Ricci (2023) are reproduced only with it."""
        ee = electrons.with_larmor_of(ions) if legacy_ee else electrons
        self.pairs = {
            "ee": PairOperator(model, pmax, jmax, ee, ee),
            "ii": PairOperator(model, pmax, jmax, ions, ions),
            "ei": PairOperator(model, pmax, jmax, electrons, ions),
            "ie": PairOperator(model, pmax, jmax, ions, electrons),
        }

    def blocks(self, kperp):
        out = {}
        for key in ("ee", "ii"):
            test, field = self.pairs[key].matrices(kperp)
            out[key] = test + field
        for key in ("ei", "ie"):
            out[key + "T"], out[key + "F"] = self.pairs[key].matrices(kperp)
        return out
