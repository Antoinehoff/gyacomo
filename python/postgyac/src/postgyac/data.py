"""postgyac's dataset class and load: postgkyl's, with the GYACOMO metadata."""
from glob import glob, has_magic
from typing import Annotated, Literal

import postgkyl as pg
from postgkyl import operations
from postgkyl.cli_spec import CommandSpec, Execution, KeyValue, Section, command

from . import meta, ops


class GData(pg.GData):
    """postgkyl's GData, plus the GYACOMO verbs (results keep this class)."""
    ifft = ops.ifft
    part = ops.part
    torus = ops.torus

    def info(self, index: int = 0, no_header: bool = False, *, all: bool = False) -> str:
        """postgkyl's info, with the GYACOMO metadata as a few readable lines
        (description, units, layout, run; the file's contents with all)."""
        saved = self.ctx
        self.ctx = meta.display(saved, all=all)
        try:
            return pg.GData.info(self, index, no_header, all=all)
        finally:
            self.ctx = saved


@command(CommandSpec(Section.UTILITY, Execution.LOAD))
def load(
    file_name: str,
    *,
    tag: str = "default",
    label: str = "",
    ctx: Annotated[dict[str, str] | None, KeyValue()] = None,
    value_form: Literal["modal", "nodal", "quad"] | None = None,
    basis_type: str | None = None,
    poly_order: int | None = None,
    z0: str | None = None,
    z1: str | None = None,
    z2: str | None = None,
    z3: str | None = None,
    z4: str | None = None,
    z5: str | None = None,
    component: str | None = None,
    options: Annotated[dict[str, str] | None, KeyValue()] = None,
):
    """postgkyl's load, plus the metadata of GYACOMO files (shown by info).

    Same as ``pgkyl load`` (a filename or a glob pattern; a pattern gives a
    group); for a GYACOMO output file, its root attributes (description,
    units, components, axes, contents, jobnum, cstep, changeset, ...) become
    the initial context of the dataset. Other files load exactly as in pgkyl.

    Args:
      file_name: Literal filename or shell-style glob pattern to load.
      tag: Tag assigned to every loaded dataset.
      label: Optional display label assigned to every loaded dataset; defaults
        to each source filename without its directory.
      ctx: Initial metadata as repeated key/value entries (over the file's).
      value_form: Stored representation of the loaded values.
      basis_type: DG basis name overriding file metadata.
      poly_order: Polynomial order overriding file metadata.
      z0: Partial-load selector for coordinate direction 0.
      z1: Partial-load selector for coordinate direction 1.
      z2: Partial-load selector for coordinate direction 2.
      z3: Partial-load selector for coordinate direction 3.
      z4: Partial-load selector for coordinate direction 4.
      z5: Partial-load selector for coordinate direction 5.
      component: Partial-load component selector.
      options: Reader-specific options as repeated key/value entries.
    """
    file_name = str(file_name)
    read_kwargs = dict(options or {})
    axes = (z0, z1, z2, z3, z4, z5)
    if any(value is not None for value in axes):
        read_kwargs["axes"] = axes
    if component is not None:
        read_kwargs["comp"] = component

    def one(path):
        context = meta.context(path)
        context.update(ctx or {})
        return GData(path, tag=tag, label=label, ctx=context, value_form=value_form,
                     basis_type=basis_type, poly_order=poly_order, **read_kwargs)

    if has_magic(file_name):
        matches = glob(file_name)
        if not matches:
            raise FileNotFoundError(f"No files match pattern: '{file_name}'")
        return pg.GDataGroup(operations.sort([one(m) for m in matches]))
    return one(file_name)
