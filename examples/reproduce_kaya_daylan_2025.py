#!/usr/bin/env python3
"""Generate the tables and figures of Kaya & Daylan (2025), arXiv:2506.04604.

Equivalent to ``aegis reproduce``; run with ``--help`` for the options.
"""

import sys

from aegis.cli import main

if __name__ == "__main__":
    raise SystemExit(main(["reproduce", *sys.argv[1:]]))
