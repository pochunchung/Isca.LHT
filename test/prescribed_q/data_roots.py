"""data_roots.py — resolve experiment output dirs across multiple roots.

Model output was split across filesystems (2026-05-22, /home filling up):
  - new runs   -> $GFDL_DATA        (/data/users/nfeldl/Isca_out)
  - older runs -> $GFDL_DATA_EXTRA  (/home/nfeldl/Isca_out)

These helpers let the analysis scripts find an experiment wherever it lives,
searching newest root first, without the caller juggling GFDL_DATA. A
colon-separated GFDL_DATA_EXTRA may list several fallback roots.

    roots = data_roots(args.data_root)        # CLI > GFDL_DATA > GFDL_DATA_EXTRA
    path  = find_exp('baseline_clim_ice', roots)
"""

import os

# Last-resort default for local (Mac SSHFS mount) runs when no env is set.
_MOUNT_DEFAULT = '/Users/nfeldl/mnt/isca-server/Isca_out'


def data_roots(cli_roots=None):
    """Ordered, de-duplicated list of output roots to search.

    Priority: --data-root (cli_roots) > $GFDL_DATA > $GFDL_DATA_EXTRA (which
    may be os.pathsep-separated). Falls back to the mount default if nothing
    is set, so the scripts still run locally."""
    roots = list(cli_roots or [])
    env = os.environ.get('GFDL_DATA')
    if env:
        roots.append(env)
    roots += [r for r in os.environ.get('GFDL_DATA_EXTRA', '').split(os.pathsep) if r]
    if not roots:
        roots.append(_MOUNT_DEFAULT)

    out, seen = [], set()
    for r in roots:
        r = os.path.abspath(os.path.expanduser(r))
        if r not in seen:
            seen.add(r)
            out.append(r)
    return out


def find_exp(name, roots, require=None):
    """Path to experiment `name` in the first root that contains it.

    With `require` (a path relative to the experiment dir, e.g.
    'run0480/q_advection_daily.nc'), a root only counts if that file/dir exists.
    This avoids matching a *hollow* directory — e.g. one created on the new root
    just to hold a symlinked restart, which has the right name but none of the
    run output. If found in no root, returns the path under the first
    (preferred) root so downstream error messages point somewhere sensible."""
    for r in roots:
        p = os.path.join(r, name)
        ok = os.path.exists(os.path.join(p, require)) if require else os.path.isdir(p)
        if ok:
            return p
    return os.path.join(roots[0], name)


def add_data_root_arg(parser):
    """Add a repeatable --data-root option to an argparse parser."""
    parser.add_argument(
        '--data-root', action='append', default=None, metavar='DIR',
        help='experiment output root to search first (repeatable). '
             'Defaults to $GFDL_DATA then $GFDL_DATA_EXTRA.')
