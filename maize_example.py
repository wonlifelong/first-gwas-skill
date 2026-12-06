"""Compatibility entry point for examples/maize_example.py."""
from examples.maize_example import *  # Re-export the legacy module API.
from examples.maize_example import main


if __name__ == "__main__":
    main()
