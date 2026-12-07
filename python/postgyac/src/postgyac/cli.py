"""The pgyac command: pgkyl's command group, plus the GYACOMO commands.

Every pgkyl command is reused as it is (same verbs, chaining, tags, activate,
plot); load is replaced by postgyac's (pgkyl's plus the GYACOMO metadata), and
ifft, part and torus are added. The commands are compiled by postgkyl's own
compiler. ``pgyac -h`` lists the pgyac commands, then prints ``pgkyl -h``.

Some pgkyl defaults are changed for GYACOMO data (DEFAULTS): plot, animate,
plotly and pyvista use a diverging colormap, centred on zero, since GYACOMO
fields are fluctuations of either sign (``--diverging false`` for pgkyl's).
"""
import copy

import click

from . import _compat  # noqa: F401  (postgkyl check)
from postgkyl.cli import app as pg_app
from postgkyl.cli.compiler import build_click_command, compile_callable

from . import data, ops

#: the commands pgyac adds or changes, in help order
GYACOMO_COMMANDS = tuple(build_click_command(compile_callable(f))
                         for f in (data.load, ops.ifft, ops.part, ops.torus))

INTRO = ("postgkyl for GYACOMO. Every pgkyl command works in pgyac and chains the "
         "same way; pgyac adds the commands below and reads the GYACOMO metadata "
         "(description, units, components, ...) of the files it loads, which info "
         "then shows. Example: pgyac outputs/gyacomo-field_12.h5 ifft select --z2 0. plot")


#: (command, option) -> the pgyac default, where it differs from pgkyl's
DEFAULTS = {(name, 'diverging'): True for name in ('plot', 'animate', 'plotly', 'pyvista')}


def with_defaults(command):
    """A copy of a pgkyl command with the pgyac defaults (pgkyl's own is untouched)."""
    changes = {opt: v for (name, opt), v in DEFAULTS.items() if name == command.name}
    if not changes:
        return command
    command = copy.copy(command)
    command.params = [copy.copy(p) for p in command.params]
    for p in command.params:
        if p.name in changes:
            p.default = changes[p.name]
    return command


class PgyacGroup(pg_app.PgkylGroup):
    """pgkyl's group (aliases, prefixes, bare-file loading), with pgyac's help."""

    def format_help(self, ctx, formatter):
        self.format_usage(ctx, formatter)
        formatter.write_paragraph()
        formatter.write_text(INTRO)
        rows = [(c.name, c.get_short_help_str(limit=formatter.width - 6)) for c in GYACOMO_COMMANDS]
        with formatter.section('pgyac commands'):
            formatter.write_dl(rows)
        formatter.write_paragraph()
        formatter.write_text('All the pgkyl commands are available too (pgkyl -h follows; '
                             '"pgyac COMMAND -h" for the help of a command):')
        formatter.write_paragraph()
        pg_app.cli.format_help(ctx, formatter)


pgyac = PgyacGroup(name='pgyac',
                   callback=pg_app.cli.callback,
                   params=list(pg_app.cli.params),
                   chain=True,
                   context_settings=dict(pg_app.cli.context_settings),
                   help=INTRO)
for _command in pg_app.COMMANDS:
    pgyac.add_command(with_defaults(_command))
for _command in GYACOMO_COMMANDS:            # load replaces pgkyl's by name
    pgyac.add_command(_command)


def main():
    """Entry point of the pgyac command."""
    pgyac()


if __name__ == '__main__':
    main()
