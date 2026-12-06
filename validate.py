"""Compatibility entry point for tests/validate.py."""
from tests.validate import *  # Re-export the legacy module API.
from tests.validate import main


if __name__ == "__main__":
    main()
