"""Compatibility entry point for scripts/diagnose.py."""
from scripts.diagnose import *  # Re-export the legacy module API.
from scripts.diagnose import main


if __name__ == "__main__":
    main()
