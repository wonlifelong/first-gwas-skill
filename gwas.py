"""Compatibility entry point for scripts/gwas.py."""
from scripts.gwas import *  # Re-export the legacy module API.
from scripts.gwas import cli


if __name__ == "__main__":
    cli()
