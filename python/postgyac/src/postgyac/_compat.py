"""postgkyl is expected in the environment: check it once, with a clear message."""
import warnings

try:
    import postgkyl as pg
except ImportError as err:  # pragma: no cover
    raise ImportError(
        "postgyac is a thin layer on postgkyl, which is not importable in this "
        "environment: install postgkyl first (e.g. pip install -e /path/to/postgkyl), "
        "then postgyac (pip install -e python/postgyac --no-deps)") from err

#: postgkyl versions postgyac is written against (it uses postgkyl's command
#: compiler and group, which are importable but not a documented extension API)
SUPPORTED = ("2.0",)

if not str(getattr(pg, "__version__", "")).startswith(SUPPORTED):
    warnings.warn(f"postgyac was written for postgkyl {', '.join(SUPPORTED)}.x, "
                  f"found {getattr(pg, '__version__', '?')}: run postgyac's tests",
                  stacklevel=2)
