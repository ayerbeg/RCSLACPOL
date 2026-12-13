"""Entry point: ``python -m rcslacpol --help``."""
import sys

from .program import command_line

sys.exit(command_line())
