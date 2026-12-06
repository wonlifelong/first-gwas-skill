"""Compatibility entry point for scripts/audit.py."""
from scripts.audit import *  # Re-export the legacy module API.
from scripts.audit import main


if __name__ == "__main__":
    main()
