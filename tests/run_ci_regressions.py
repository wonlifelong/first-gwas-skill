"""Run the CI regression suite and reject unexpected skips."""
import os
import unittest

# Each of these tests must pass without skips in its own real-backend CI job.
BACKEND_TESTS = {
    "test_microbe_abundance.AbundanceTests.test_real_maaslin",
    "test_microbe_isolate.IsolateTests.test_real_pyseer",
    "test_polyploid.PolyploidTests.test_real_backend",
}


def main():
    suite = unittest.defaultTestLoader.discover("tests")
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    allowed = BACKEND_TESTS.copy()
    if os.name == "nt":
        allowed.update({
            "test_boundary_bugs.BoundaryBugTests.test_slurm_runtime_rejects_symlink_alias_before_creating_output",
            "test_extensions.ExtensionTests.test_slurm_bash_syntax",
        })
    unexpected = [(test.id(), reason) for test, reason in result.skipped
                  if test.id() not in allowed]
    if unexpected:
        for name, reason in unexpected:
            print(f"Unexpected regression skip: {name}: {reason}")
    if not result.wasSuccessful() or unexpected:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
