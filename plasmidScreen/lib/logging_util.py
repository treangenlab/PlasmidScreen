"""Logging setup shared by the CLI (and optional library callers)."""
from __future__ import annotations

import logging

from rich.logging import RichHandler

_CONFIGURED = False
_HANDLER_ATTR = "_plasmid_screen_handler"


def _is_ours(handler: logging.Handler) -> bool:
    return bool(getattr(handler, _HANDLER_ATTR, False))


def configure_logging(
        *,
        quiet: bool = False,
        verbose: bool = False,
        force: bool = False,
) -> None:
    """
    Configure PlasmidScreen logging for CLI / standalone use.

    Default: INFO milestones only (screen/map/viz complete, stage starts).
    ``verbose=True``: DEBUG (commands, timings, per-file writes).
    ``quiet=True``: ERROR and above (warnings hidden; progress bars suppressed
    separately via ``quiet_mode``).

    If both ``quiet`` and ``verbose`` are True, quiet wins.

    Only replaces handlers previously installed by this function. Host /
    application handlers on the root logger are left alone (library API must
    not call this with ``force=True`` in-process).
    """
    global _CONFIGURED
    if _CONFIGURED and not force:
        return

    if quiet:
        level = logging.ERROR
    elif verbose:
        level = logging.DEBUG
    else:
        level = logging.INFO
    root = logging.getLogger()
    # Drop only our prior RichHandler(s); never wipe the host app's handlers.
    for handler in list(root.handlers):
        if _is_ours(handler):
            root.removeHandler(handler)
            try:
                handler.close()
            except (OSError, ValueError):
                pass

    handler = RichHandler(rich_tracebacks=False, show_path=False)
    setattr(handler, _HANDLER_ATTR, True)
    handler.setLevel(level)
    handler.setFormatter(logging.Formatter("%(message)s"))
    root.addHandler(handler)
    root.setLevel(level)
    # Keep noisy third-party loggers down (even under --verbose).
    for name in ("numba", "matplotlib", "PIL", "fontTools"):
        logging.getLogger(name).setLevel(logging.WARNING)
    _CONFIGURED = True
