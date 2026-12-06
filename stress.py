"""Compatibility entry point for tests/stress.py."""
from tests.stress import *  # Re-export the legacy module API.
from tests.stress import main


if __name__ == "__main__":
    main()
