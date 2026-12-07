# postgyac

postgkyl for GYACOMO. The `pgyac` command is the `pgkyl` command:
- every pgkyl verb, with the same chaining, tags, `activate`, `plot`, `collect`;
- plus a few GYACOMO commands;
- and a `load` that reads the metadata GYACOMO writes in its files (description, units, components, contents, ...), which `info` then shows.
- `plot`, `animate`, `plotly` and `pyvista` use a diverging colormap centred on zero by default (`--diverging`, since GYACOMO fields are fluctuations of either sign); `--diverging false` gives pgkyl's colormap.

The Python package re-exports postgkyl, with the same additions.

postgyac is a thin layer:
- the commands are ordinary postgkyl verbs, compiled by postgkyl's own command compiler;
- the data are postgkyl datasets;
- plotting, selection, FFT, collect and map-to-torus are postgkyl's.

## Install

postgkyl must already be installed in the environment; postgyac does not install it and adds no other dependency.

```
pip install -e python/postgyac --no-deps
pgyac -h        # the pgyac commands, then pgkyl -h
```

Without installing: `PYTHONPATH=python/postgyac/src python -m postgyac -h`.

## Commands

| Command | Does |
|---|---|
| `load` | postgkyl's `load`, with the GYACOMO metadata of the file in the dataset context. A bare file name, as in `pgyac file.h5 ...`, uses it too. `info` then shows it as a few lines: `description`, `units`, `layout` (axes, species and components), `run` (jobnum, cstep, dt), `code` (GYACOMO version and build date) and `commit` (full hash, whether the build had uncommitted changes, branch); `info --all` adds the `definition` of the quantity (how it is computed, e.g. the formula of a gk moment) and the file's `contents`. |
| `ifft` | Turns the Fourier (kx, ky ≥ 0) coefficients of a frame into the real field on the (x, y) grid of the modes: Nx = Nkx, Ny = 2(Nky - 1), x and y in rho_s. The z axis is unchanged. Gives one component per complex component (one for a field or a moment, several for a moment set such as `BiMaxwellianMoments`). |
| `part` | Real part, imaginary part, modulus (`abs`), modulus squared (`abs2`) or phase of a complex frame, per component (`--comp`: one of the moment set, e.g. `Tperp/m`). |
| `torus` | Maps a configuration-space frame (after `ifft`) onto the torus with postgkyl's `map_to_torus_rz`, `_3d` or `_phitheta` (`--view rz\|3d\|phitheta`), using `<sim>-geometry.h5`. Works for s-alpha and Miller. Pass `--rho_star` unless the run had `&UNITS`. |

```
pgyac outputs/gyacomo-field_12.h5 info
pgyac outputs/gyacomo-field_12.h5 ifft select --z2 0. plot          # phi(x, y) at z = 0
pgyac "outputs/gyacomo-field_*.h5" ifft select --z1 0. --z2 0. collect plot
pgyac outputs/gyacomo-elc_BiMaxwellianMoments_12.h5 part --comp Tperp/m --part abs plot
pgyac outputs/gyacomo-field_12.h5 ifft torus --rho_star 3e-3 plot   # R-Z cross-section
pgyac outputs/gyacomo-hflux_x.h5 plot
```

```python
import postgyac as pgy
pgy.load('outputs/gyacomo-field_12.h5').ifft().select(z2=0.).plot()
pgy.load('outputs/gyacomo-field_*.h5').ifft().collect()     # groups broadcast the verbs
```

## How it builds on postgkyl

- **The command line.** postgkyl has no plugin API, but its CLI is plain Click. `pgyac` reuses pgkyl's group class (aliases, prefix completion, bare-file loading) and all its commands. It compiles postgyac's verbs with postgkyl's compiler (`postgkyl.cli.compiler`). These pieces are importable but are not a documented extension API, so postgyac is written for postgkyl 2.0.x and warns on any other version. Run the tests after a postgkyl update.
- **Python datasets.** `postgyac.GData` is postgkyl's `GData` with the verbs as methods. Results keep this class, and postgkyl's groups broadcast the verbs.
- **Reading files.** GYACOMO files are read by postgkyl's own HDF5 reader. postgyac only reads their root attributes, with PyTables, and passes them as the initial context.

## Tests

```
cd python/postgyac
PYTHONPATH=src python -m pytest tests                     # synthetic files
GYACOMO_OUTPUT=/path/to/outputs PYTHONPATH=src python -m pytest tests   # + a real run
```
